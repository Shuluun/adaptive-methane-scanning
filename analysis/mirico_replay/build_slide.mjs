import fs from "node:fs/promises";
import path from "node:path";
import { createRequire } from "node:module";
import { fileURLToPath, pathToFileURL } from "node:url";

const root = fileURLToPath(new URL("../../", import.meta.url));
const dependencies = process.argv[2];
if (!dependencies) throw new Error("Pass the bundled Node.js module directory.");
const require = createRequire(path.join(dependencies, "..", "artifact-loader.cjs"));
const JSZip = require("jszip");
const { Presentation, PresentationFile } = await import(pathToFileURL(require.resolve("@oai/artifact-tool")).href);
const run = path.join(root, "outputs", "mirico_replay_20261206_001");
const stage = path.join(run, "slide_qa");
const output = path.join(root, "outputs", "sprint2_review_slides_20261206_001", "extra");
const reference = path.join(root, "outputs", "adaptive_vs_fixed_slides_20261202_001", "Shulun_Gao_Adaptive_vs_Fixed_20261202.pptx");
const stem = "s4_mirico_replay";

const budgets = [2, 3, 5];
const policies = [
  { id: "RR", label: "RR", color: "#777777", marker: "none", style: "dashed", width: 1.2 },
  { id: "RND", label: "RND", color: "#777777", marker: "square", style: "dotted", width: 1.6 },
  { id: "PLAST", label: "P-last", color: "#32788B", marker: "triangle", style: "dashed", width: 1.6 },
  { id: "SV", label: "SV", color: "#32788B", marker: "circle", style: "solid", width: 2.1 },
  { id: "MIX", label: "MIX", color: "#B29409", marker: "diamond", style: "solid", width: 2.4 },
];

function unpackCsv(text) {
  const rows = text.replace(/^\uFEFF/, "").trim().split(/\r?\n/).map(line =>
    line.split(/,(?=(?:[^"]*"[^"]*")*[^"]*$)/).map(field => field.replace(/^"|"$/g, "").replace(/""/g, '"')),
  );
  const [headers, ...data] = rows;
  return data.map(row => {
    if (row.length !== headers.length) throw new Error(`CSV row length mismatch: ${row}`);
    return Object.fromEntries(headers.map((header, i) => [header, row[i]]));
  });
}

const readCsv = async name => unpackCsv(await fs.readFile(path.join(run, name), "utf8"));
function number(row, key) {
  if (!(key in row) || row[key] === "" || !Number.isFinite(Number(row[key]))) {
    throw new Error(`Missing or invalid ${key} in ${JSON.stringify(row)}`);
  }
  return Number(row[key]);
}

const getReplayRow = (rows, strategy, k) => {
  const selection = rows.filter(row => row.estimator === "E0" && row.strategy === strategy && Number(row.k) === k);
  if (selection.length !== 1) throw new Error(`Expected one E0 ${strategy} k=${k} row, got ${selection.length}.`);
  const row = selection[0];
  const result = { value: number(row, "delta_vs_rr_pct"), lo: number(row, "ci95_low_pct"), hi: number(row, "ci95_high_pct") };
  if (result.lo > result.value || result.hi < result.value) throw new Error(`The interval must bracket the estimate for the native error bars: ${strategy} ${k}.`);
  return result;
};

const allRows = await readCsv("results_val.csv");
const primary = await readCsv("primary_val.csv");
const plotted = policies.map(policy => ({ ...policy, data: budgets.map(k => getReplayRow(allRows, policy.id, k)) }));
const mix = getReplayRow(primary, "MIX", 3);
const sv = getReplayRow(primary, "SV", 3);
const validationM1 = strategy => number(allRows.find(row => row.estimator === "E0" && row.strategy === strategy && Number(row.k) === 3), "m1_ppm2");
const greedyM1 = validationM1("GREEDY");
const rrM1 = validationM1("RR");
const greedyRatio = (greedyM1 / rrM1).toFixed(1);
for (const [id, row] of [["MIX", mix], ["SV", sv]]) {
  if (JSON.stringify(row) !== JSON.stringify(getReplayRow(allRows, id, 3))) throw new Error(`Main table and chart disagree for ${id}.`);
}
const wind = await readCsv("wind_top1.csv");
const windRow = (site, method) => {
  const found = wind.filter(row => row.site === site && row.method === method);
  if (found.length !== 1) throw new Error(`Expected one wind ${site}, ${method} row.`);
  return found[0];
};
const miricoWind = windRow("MIRICO", "wind_lookup");
const miricoPersist = windRow("MIRICO", "persistence");
const windAccuracy = (site, method) => `${number(windRow(site, method), "top1_pct").toFixed(1)}%`;
const windPct = windAccuracy("MIRICO", "wind_lookup");
const persistencePct = windAccuracy("MIRICO", "persistence");
const chiltonWindPct = windAccuracy("Chilbolton", "wind_lookup");
const chiltonPersistencePct = windAccuracy("Chilbolton", "persistence");
const nWind = number(miricoWind, "n_val");
if (nWind !== number(miricoPersist, "n_val")) throw new Error("Wind and persistence must share the same comparison frames.");

const signed = v => `${v < 0 ? "−" : v > 0 ? "+" : ""}${Math.abs(v).toFixed(1)}%`;
const interval = ({ lo, hi }) => `[${signed(lo)}, ${signed(hi)}]`;
const result = row => `${signed(row.value)} ${interval(row)}`;
const directions = [
  ["A", "Replay benchmark for beam selection"],
  ["B", "Common-mode and differential detection"],
  ["C", "Wind-direction fingerprints without geometry"],
  ["D", "Conformal prediction by wind regime"],
  ["E", "Scorecard for simulation realism"],
];

const title1 = "Real-facility replay: picking beams vs fixed rotation";
const title2 = "Next: what MIRICO can support";
const english1 = `The 2021 archive lets us score each policy on the same 121.6-second clock. At three beams per frame, the MSE changes versus fixed rotation were ${result(mix)} for MIX and ${result(sv)} for SV, while selecting only the highest recent enhancements yielded ${greedyRatio} times the fixed-rotation MSE. Wind lookup hit ${windPct} of the strong-signal frames and persistence hit ${persistencePct}, and these estimates are exploratory because the validation dates overlap a prior smoke test.`;
const chinese1 = `2021 年档案让我们能在同一套 121.6 秒时钟下评估各策略。每帧测三条，相对固定轮巡，MIX 的整帧均方误差变化为 ${result(mix)}，SV 为 ${result(sv)}，只追最近增强最高的策略误差达到固定轮巡的 ${greedyRatio} 倍。强信号帧里，风向查表命中 ${windPct}，持续性命中 ${persistencePct}，由于验证日期和此前的冒烟测试重叠，这些结果属于探索性估计。`;
const english2 = "The archive can benchmark beam selection and support tests of detection, wind fingerprints, predictive intervals, and simulator realism. Physical inversion depends on getting beam coordinates and the reflector-ID mapping from the authors.";
const chinese2 = "这个档案可用于对比光路选择策略，也可以用于检测、风向指纹、预测区间和仿真真实性的检验。物理反演需要向作者取得光路坐标和反射器编号映射。";

const EMU = 12_700;
const pixels = pt => pt * (4 / 3);
const box = (left, top, width, height) => ({ left: pixels(left), top: pixels(top), width: pixels(width), height: pixels(height) });
const colors = { body: "#666666", dark: "#333333", rule: "#595959", gold: "#B29409", grid: "#E0E2E3" };
const noLine = { style: "solid", fill: "none", width: 0 };
const ppt = Presentation.create({ slideSize: { width: pixels(720), height: pixels(405) } });
const template = await JSZip.loadAsync(await fs.readFile(reference));
const embeddedImage = async entry => (await template.file(entry).async("uint8array")).slice().buffer;
const rail = await embeddedImage("ppt/media/image1.png");
const logo = await embeddedImage("ppt/media/image2.png");

function text(slide, name, value, bounds, options = {}) {
  const shape = slide.shapes.add({ geometry: "textbox", name, position: box(...bounds), fill: "none", line: noLine });
  shape.text = value;
  shape.text.style = {
    typeface: options.typeface ?? "Calibri", fontSize: `${options.size ?? 15}pt`,
    bold: options.bold ?? false, color: options.color ?? colors.body,
    insets: 0, wrap: options.wrap ?? "none", autoFit: "none", verticalAlignment: "top",
  };
  return shape;
}

function rect(slide, name, bounds, color) {
  return slide.shapes.add({ geometry: "rect", name, position: box(...bounds), fill: color, line: noLine });
}

function brandedSlide(title, titleHeight, ruleY) {
  const slide = ppt.slides.add();
  slide.background.fill = "#FFFFFF";
  slide.images.add({ blob: rail, contentType: "image/png", alt: "Gold lab rail", position: box(0, 0, 1_498_600 / EMU, 405) });
  slide.images.add({ blob: logo, contentType: "image/png", alt: "Hexagonal lab mark", position: box(663, 348, 53, 47) });
  text(slide, "Title", title, [123, 24, 577, titleHeight], { typeface: "Comfortaa", size: 28 });
  rect(slide, "Team title rule", [127, ruleY, 365, 0.6], colors.rule);
  const source = [
    "Weidmann, STFC MIRICO, DOI 10.5286/edata/919, CC BY 4.0. 2021 UTC dev Jun 14–Jul 31, val Aug 1–20, sealed Aug 21–Sep 11.",
    "Dec 6 untuned Aug–Sep smoke (k=3, E0 vs RR): MIX ≈−36%, SV ≈−16%, highest only ≈+89%.",
    "exploratory; validation segment previously inspected",
  ];
  source.forEach((line, index) => text(slide, `Source line ${index + 1}`, line, [119, 365 + 11 * index, 537, 11], { size: 9.5 }));
  return slide;
}

const s1 = brandedSlide("Real-facility replay:\npicking beams vs fixed rotation", 68, 94);
s1.speakerNotes.text = [english1, "", "Sources", "STFC MIRICO, DOI 10.5286/edata/919, CC BY 4.0. Validation E0 replay, primary paired day-block intervals, and wind top-1 comparison.", "Chilbolton historical 10 s leave-one-release-out result, STFC DOI 10.5286/edata/738."];
text(s1, "Chart heading", "Validation M1 change vs fixed rotation (%, E0)", [119, 109, 374, 17], { size: 14, bold: true });
const endpoints = plotted.flatMap(series => series.data.flatMap(({ lo, hi }) => [lo, hi]));
const range = Math.max(...endpoints) - Math.min(...endpoints);
const sizeGuess = range / 5;
const order = 10 ** Math.floor(Math.log10(Math.max(sizeGuess, 1)));
const tick = [1, 2, 2.5, 5, 10].map(k => k * order).find(k => k >= sizeGuess) ?? order * 10;
const axisFont = { typeface: "Calibri", fontSize: "10pt", fill: colors.body };
s1.charts.add("line", {
  position: box(116, 127, 357, 201), categories: budgets.map(String),
  series: plotted.map(({ label, color, marker, style, width, data }) => ({
    name: label, values: data.map(row => row.value), valuesFormatCode: '0.0"%"',
    fill: color, line: { style, fill: color, width }, smooth: false,
    marker: { symbol: marker, fill: color, ...(marker === "none" ? {} : { size: 5 }) },
  })),
  hasLegend: true, legend: { position: "top", overlay: false, textStyle: axisFont },
  yAxis: {
    position: "left", min: Math.floor(Math.min(...endpoints) / tick) * tick,
    max: Math.ceil(Math.max(...endpoints) / tick) * tick, majorUnit: tick,
    numberFormatCode: '0"%"', textStyle: axisFont, majorGridlines: { style: "solid", fill: colors.grid, width: 0.7 },
  },
  xAxis: { position: "bottom", tickLabelPosition: "low", textStyle: axisFont },
  chartFill: "#FFFFFF", plotAreaFill: "#FFFFFF", chartLine: noLine, plotAreaLine: noLine,
});
text(s1, "Chart caption", "Beams measured per frame (k). Bars show 95% paired day-block intervals.", [119, 333, 357, 15], { size: 10.5 });

function callout(slide, heading, lines, y, lineHeight = 17) {
  text(slide, `${heading} heading`, heading, [490, y, 208, 19], { size: 14, bold: true });
  lines.forEach((line, i) => text(slide, `${heading} line ${i + 1}`, line, [490, y + 20 + i * lineHeight, 210, lineHeight], { size: 13 }));
}

callout(s1, "Three beams per frame", [`MIX  ${result(mix)}`, `SV     ${result(sv)}`], 110);
callout(s1, "Chasing recent maxima only", [`${greedyRatio}× fixed-rotation MSE at k = 3`, `${greedyM1.toFixed(3)} vs ${rrM1.toFixed(4)} ppm² (E0)`], 178);
callout(s1, "Wind lookup vs persistence", [
  `MIRICO  ${windPct} vs ${persistencePct}`,
  `${nWind.toLocaleString("en-US")} frames, peak excess >0.3 ppm`,
  `Chilbolton (10 s)  ${chiltonWindPct} vs ${chiltonPersistencePct}`,
], 246);

const s2 = brandedSlide(title2, 43, 74);
s2.speakerNotes.text = [english2, "", "Sources", "STFC MIRICO, DOI 10.5286/edata/919. Project Directions A–E and the public-data audit."];
directions.forEach(([letter, label], index) => {
  const y = 106 + 39 * index;
  text(s2, `${letter} label`, letter, [124, y, 28, 25], { size: 16, bold: true, color: colors.gold });
  text(s2, `${letter} direction`, label, [163, y, 476, 25], { size: 17 });
});
text(s2, "Geometry dependency", "The public archive omits beam coordinates.", [124, 309, 510, 19], { size: 14, bold: true });
text(s2, "Geometry request", "Physical inversion needs coordinates and the reflector-ID map from the authors.", [124, 331, 525, 18], { size: 13 });

const xmlNs = "http://schemas.openxmlformats.org/officeDocument/2006/relationships";
const relNs = "http://schemas.openxmlformats.org/package/2006/relationships";
const mainNs = "http://schemas.openxmlformats.org/spreadsheetml/2006/main";
const typesNs = "http://schemas.openxmlformats.org/package/2006/content-types";
const xmlEscape = value => String(value).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&apos;" })[c]);
const stringCell = (ref, value) => `<c r="${ref}" t="inlineStr"><is><t>${xmlEscape(value)}</t></is></c>`;
const numberCell = (ref, value) => `<c r="${ref}"><v>${value}</v></c>`;
const chartColumn = (series, part) => String.fromCharCode(66 + 3 * series + part);
const chartValue = (row, part) => [row.value, row.hi - row.value, row.value - row.lo][part];

async function workbook() {
  const file = new JSZip();
  file.file("[Content_Types].xml", `<Types xmlns="${typesNs}"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/><Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/></Types>`);
  file.file("_rels/.rels", `<Relationships xmlns="${relNs}"><Relationship Id="rId1" Type="${xmlNs}/officeDocument" Target="xl/workbook.xml"/></Relationships>`);
  file.file("xl/workbook.xml", `<workbook xmlns="${mainNs}" xmlns:r="${xmlNs}"><sheets><sheet name="MIRICO" sheetId="1" r:id="rId1"/></sheets></workbook>`);
  file.file("xl/_rels/workbook.xml.rels", `<Relationships xmlns="${relNs}"><Relationship Id="rId1" Type="${xmlNs}/worksheet" Target="worksheets/sheet1.xml"/></Relationships>`);
  const heading = `<row r="1">${stringCell("A1", "Beams (k)")}${plotted.map(({ label }, index) => [label, `${label} upper distance (pp)`, `${label} lower distance (pp)`].map((str, part) => stringCell(`${chartColumn(index, part)}1`, str)).join("")).join("")}</row>`;
  const body = budgets.map((k, i) => {
    const rowId = i + 2;
    return `<row r="${rowId}">${numberCell(`A${rowId}`, k)}${plotted.map((series, j) => [0, 1, 2].map(part => numberCell(`${chartColumn(j, part)}${rowId}`, chartValue(series.data[i], part))).join("")).join("")}</row>`;
  }).join("");
  const sourceNote = "Source: STFC MIRICO (10.5286/edata/919), validation E0 results. The plotted values are changes vs RR in percent. Interval endpoints are obtained by adding upper or subtracting lower distances.";
  file.file("xl/worksheets/sheet1.xml", `<worksheet xmlns="${mainNs}"><cols><col min="1" max="16" width="24" customWidth="1"/></cols><sheetData>${heading}${body}<row r="6">${stringCell("A6", sourceNote)}</row></sheetData></worksheet>`);
  return file.generateAsync({ type: "nodebuffer", compression: "DEFLATE" });
}

function numRef(col, values) {
  const cache = values.map((value, i) => `<c:pt idx="${i}"><c:v>${value}</c:v></c:pt>`).join("");
  return `<c:numRef><c:f>MIRICO!$${col}$2:$${col}$4</c:f><c:numCache><c:formatCode>General</c:formatCode><c:ptCount val="${values.length}"/>${cache}</c:numCache></c:numRef>`;
}

function intervalXml(series, index) {
  if (series.id === "RR") return "";
  const plus = numRef(chartColumn(index, 1), series.data.map(row => chartValue(row, 1)));
  const minus = numRef(chartColumn(index, 2), series.data.map(row => chartValue(row, 2)));
  return `<c:errBars><c:errDir val="y"/><c:errBarType val="both"/><c:errValType val="cust"/><c:noEndCap val="0"/><c:plus>${plus}</c:plus><c:minus>${minus}</c:minus><c:spPr><a:ln w="10000" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:solidFill><a:srgbClr val="${series.color.slice(1)}"><a:alpha val="66000"/></a:srgbClr></a:solidFill></a:ln></c:spPr></c:errBars>`;
}

async function addNativeIntervals(zip) {
  const chartPart = Object.keys(zip.files).find(name => /^ppt\/(?:slides\/)?charts\/chart\d+\.xml$/.test(name));
  if (!chartPart) throw new Error("Editable chart could not be located in the exported package.");
  let chart = await zip.file(chartPart).async("string");
  let index = 0;
  chart = chart.replace(/<c:ser(?:\s[^>]*)?>[\s\S]+?<\/c:ser>/g, xml => {
    const i = index++;
    const series = plotted[i];
    if (!series || !xml.includes("<c:cat") || !xml.includes("<c:val")) throw new Error("Unexpected chart series structure.");
    const column = chartColumn(i, 0);
    const nameCache = `<c:strRef><c:f>MIRICO!$${column}$1</c:f><c:strCache><c:ptCount val="1"/><c:pt idx="0"><c:v>${series.label}</c:v></c:pt></c:strCache></c:strRef>`;
    const markerStroke = `<a:ln w="9500" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:solidFill><a:srgbClr val="${series.color.slice(1)}"/></a:solidFill></a:ln>`;
    return xml.replace(/<c:tx>[\s\S]*?<\/c:tx>/, `<c:tx>${nameCache}</c:tx>`)
      .replace(/(<c:marker>[\s\S]*?<c:spPr>[\s\S]*?)(<\/c:spPr><\/c:marker>)/, `$1${markerStroke}$2`)
      .replace(/<c:cat>[\s\S]*?<\/c:cat>/, `${intervalXml(series, i)}<c:cat>${numRef("A", budgets)}</c:cat>`)
      .replace(/<c:val>[\s\S]*?<\/c:val>/, `<c:val>${numRef(column, series.data.map(row => row.value))}</c:val>`);
  });
  if (index !== plotted.length || (chart.match(/<c:errBars>/g) ?? []).length !== plotted.length - 1) throw new Error("Incomplete chart interval export.");
  const externalData = `<c:externalData xmlns:r="${xmlNs}" r:id="rIdMiricoWorkbook"><c:autoUpdate val="0"/></c:externalData>`;
  chart = chart.replace(/<c:externalData\b[^>]*>[\s\S]*?<\/c:externalData>|<c:externalData\b[^>]*\/>/g, "");
  chart = chart.replace(/(?=<c:printSettings\b|<c:userShapes\b|<c:extLst\b|<\/c:chartSpace>)(?![\s\S]*<\/c:chart>)/, externalData);
  chart = chart.replace(/<c:numFmt formatCode="0&quot;%&quot;"\s*\/>/, '<c:numFmt formatCode="0&quot;%&quot;" sourceLinked="0"/>');
  if (!chart.includes("rIdMiricoWorkbook")) throw new Error("The chart workbook reference could not be inserted.");
  zip.file(chartPart, chart);
  const chartDir = path.posix.dirname(chartPart);
  const relPart = `${chartDir}/_rels/${path.posix.basename(chartPart)}.rels`;
  const workbookPart = "ppt/embeddings/mirico_replay.xlsx";
  const target = path.posix.relative(chartDir, workbookPart);
  const rel = zip.file(relPart) ? await zip.file(relPart).async("string") : `<Relationships xmlns="${relNs}"></Relationships>`;
  zip.file(relPart, rel.replace("</Relationships>", `<Relationship Id="rIdMiricoWorkbook" Type="${xmlNs}/package" Target="${target}"/></Relationships>`));
  zip.file(workbookPart, await workbook());
}

async function embedComfortaa(zip) {
  const relPart = "ppt/_rels/presentation.xml.rels";
  const presentationPart = "ppt/presentation.xml";
  const sourceFont = "ppt/fonts/font1.fntdata";
  zip.file("ppt/fonts/mirico_comfortaa.fntdata", await template.file(sourceFont).async("nodebuffer"));
  const xml = await zip.file(presentationPart).async("string");
  const fontTag = `<p:embeddedFontLst><p:embeddedFont><p:font typeface="Comfortaa" pitchFamily="2" charset="0"/><p:regular xmlns:r="${xmlNs}" r:id="rIdMiricoComfortaa"/></p:embeddedFont></p:embeddedFontLst>`;
  const fontIndex = xml.search(/<p:(?:custShowLst|photoAlbum|custDataLst|defaultTextStyle|modifyVerifier|extLst)\b|<\/p:presentation>/);
  if (fontIndex < 0) throw new Error("Embedded font slot could not be located.");
  const withFont = xml.slice(0, fontIndex) + fontTag + xml.slice(fontIndex);
  const tagged = /<p:presentation\b[^>]*\bembedTrueTypeFonts=/.test(withFont)
    ? withFont.replace(/(<p:presentation\b[^>]*\bembedTrueTypeFonts=)"[^"]*"/, '$1"1"')
    : withFont.replace(/<p:presentation(?=[\s>])/, '<p:presentation embedTrueTypeFonts="1"');
  zip.file(presentationPart, tagged);
  const rels = await zip.file(relPart).async("string");
  zip.file(relPart, rels.replace("</Relationships>", `<Relationship Id="rIdMiricoComfortaa" Type="${xmlNs}/font" Target="fonts/mirico_comfortaa.fntdata"/></Relationships>`));
  let types = await zip.file("[Content_Types].xml").async("string");
  for (const [extension, contentType] of [
    ["xlsx", "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"],
    ["fntdata", "application/x-fontdata"],
  ]) {
    if (!types.includes(`Extension="${extension}"`)) {
      types = types.replace("</Types>", `<Default Extension="${extension}" ContentType="${contentType}"/></Types>`);
    }
  }
  zip.file("[Content_Types].xml", types);
}

await fs.mkdir(stage, { recursive: true });
await fs.mkdir(output, { recursive: true });
const artifactPath = path.join(stage, "artifact_draft.pptx");
await (await PresentationFile.exportPptx(ppt)).save(artifactPath);
const zip = await JSZip.loadAsync(await fs.readFile(artifactPath));
await addNativeIntervals(zip);
await embedComfortaa(zip);
const corePart = "docProps/core.xml";
const core = await zip.file(corePart).async("string");
zip.file(corePart, core.replace(">Presentation</dc:title>", ">MIRICO replay benchmark</dc:title>").replace(">Walnut Exporter</dc:creator>", ">Alice / Chesley research workspace</dc:creator>"));
const pptxPath = path.join(output, `${stem}.pptx`);
await fs.writeFile(pptxPath, await zip.generateAsync({ type: "nodebuffer", compression: "DEFLATE" }));
const script = `# MIRICO 备用页讲稿\n\n## 1. ${title1}\n\n**English**\n\n${english1}\n\n**中文**\n\n${chinese1}\n\n## 2. ${title2}\n\n**English**\n\n${english2}\n\n**中文**\n\n${chinese2}\n`;
await fs.writeFile(path.join(output, "s4_script.md"), script, "utf8");
console.log(`Built ${pptxPath} with ${plotted.length} native series, ${plotted.length - 1} custom intervals, and 2 slides.`);

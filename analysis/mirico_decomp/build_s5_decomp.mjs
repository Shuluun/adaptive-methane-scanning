import fs from 'node:fs/promises';
import { constants } from 'node:fs';
import { createHash } from 'node:crypto';
import path from 'node:path';
import { pathToFileURL } from 'node:url';

const runtime = process.env.MIRICO_DECK_NODE_MODULES;
const presentationSkill = process.env.MIRICO_DECK_SKILL;
process.env.RUNTIME_NODE_MODULES ??= runtime;
const nodePackage = path.join(runtime, '@oai', 'artifact-tool', 'dist', 'artifact_tool.mjs');
const { FileBlob, Presentation, PresentationFile } = await import(pathToFileURL(nodePackage).href);
const helpers = path.join(presentationSkill, 'container_tools', 'artifact_tool_utils.mjs');
const { finalizePresentation, makeSpeakerNotesParagraphs } = await import(pathToFileURL(helpers).href);

const root = process.cwd();
const run = path.join(root, 'outputs', 'mirico_decomp_20261206_001');
const staging = path.join(run, '_slide_qa');
const extra = path.join(root, 'outputs', 'sprint2_review_slides_20261206_001', 'extra');
const reviewComfortaa = process.argv.includes('--font-review');
const fromSavedPowerPoint = process.argv.includes('--pdf-from-final') || reviewComfortaa;
const draft = path.join(staging, 's5_candidate_r3.pptx');
const final = path.join(extra, 's5_decomp.pptx');
const pdf = reviewComfortaa ? path.join(staging, 's5_decomp_comfortaa.pdf') : path.join(extra, 's5_decomp.pdf');
const script = path.join(extra, 's5_script.md');

const textColor = '#666666';
const noLine = { style: 'solid', fill: 'none', width: 0 };
const titleLines = ['Where does the adaptive gain', 'come from? Real-facility evidence'];
const sourceLines = [
  'STFC MIRICO DOI 10.5286/edata/919. Chilbolton DOI 10.5286/edata/738 (reference dataset).',
  '2021 UTC development Jun 14–Jul 31, validation Aug 1–20, sealed Aug 21–Sep 11.',
  'Dec 6 prior development decomposition and Aug–Sep smoke test. exploratory; validation segment previously inspected',
];

function selectionTable(text) {
  // This four-row CSV has no quoted fields and its comparison keys are fixed by the protocol.
  const [header, ...records] = text.trim().split(/\r?\n/).map((line) => line.split(','));
  const comparisons = {};
  for (const fields of records) {
    if (fields.length !== header.length) throw new Error('Unexpected primary CSV row format');
    const row = Object.fromEntries(header.map((name, index) => [name, fields[index]]));
    if (row.period_s !== '121.6' || row.budget_k !== '3' || row.estimator !== 'E0') {
      throw new Error('Unexpected primary CSV design');
    }
    comparisons[`${row.comparison_scope}_${row.comparison}`] = row;
  }
  if (Object.keys(comparisons).length !== 4) throw new Error('Incomplete primary table');
  return comparisons;
}

function rounded(value) {
  if (!Number.isFinite(Number(value)) || value === '') throw new Error('Missing primary estimate');
  return Number(value).toFixed(1).replace(/^-/u, '−');
}

function estimate(row) {
  return `${rounded(row.improvement_pct)}% [${rounded(row.ci_low)}, ${rounded(row.ci_high)}]`;
}

function addText(slide, name, position, value, options = {}) {
  const {
    typeface = 'Calibri', fontSize = '15pt', wrap = 'square', bold = false,
  } = options;
  const box = slide.shapes.add({ geometry: 'textbox', name, position, fill: 'none', line: noLine });
  box.text = value;
  box.text.style = {
    typeface, fontSize, color: textColor, bold, wrap, autoFit: 'none',
    insets: 0, verticalAlignment: 'top',
  };
  return box;
}

async function addImage(slide, file, position, alt) {
  const data = await fs.readFile(file);
  const blob = data.buffer.slice(data.byteOffset, data.byteOffset + data.byteLength);
  slide.images.add({ blob, contentType: 'image/png', position, fit: 'contain', alt });
}

async function saveBlob(file, blob) {
  await fs.writeFile(file, new Uint8Array(await blob.arrayBuffer()), { flag: 'wx' });
}

const {
  primary_static: staticFull, primary_adaptive: adaptFull,
  sensitivity_static: staticDrop, sensitivity_adaptive: adaptDrop,
} = selectionTable(await fs.readFile(path.join(run, 'mirico_primary_val.csv'), 'utf8'));

if (adaptFull.prespecified_interpretation !== 'limited_increment_vs_wfix' ||
    adaptFull.policy !== adaptDrop.policy || staticFull.policy !== staticDrop.policy) {
  throw new Error('Slide interpretation must be reviewed for the current observed design');
}

const english = [
  `In this MIRICO archive replay at 122 seconds, weighted fixed rotation cut path-average methane reconstruction MSE by ${rounded(staticFull.improvement_pct)}% relative to uniform rotation.`,
  `The adaptive policy ${adaptFull.policy} cut error by a further ${rounded(adaptFull.improvement_pct)}% relative to weighted fixed, with a 95% interval that included zero even after removing reflector 4.`,
  'Weighted fixed rotation is the appropriate comparison for future adaptive tests on this facility archive.',
];

const chinese = [
  `在 122 秒重访的 MIRICO 档案回放中，加权固定轮巡比均匀轮巡降低了 ${rounded(staticFull.improvement_pct)}% 的路径平均甲烷浓度重建均方误差。`,
  `自适应策略 ${adaptFull.policy} 相对加权固定轮巡额外降低 ${rounded(adaptFull.improvement_pct)}%，移除反射器 4 后，95% 区间仍包含零。`,
  '在这套设施档案上继续评估自适应策略时，加权固定轮巡是合适的对照。',
];

// The PDF-only mode resumes after the already-validated PowerPoint exists.
if (!fromSavedPowerPoint) {
  const ppt = Presentation.create({ slideSize: { width: 960, height: 540 } });
  const slide = ppt.slides.add();
  slide.background.fill = '#FFFFFF';
  await addImage(slide, path.join(staging, 'rail.png'),
    { left: 0, top: 0, width: 157.333333, height: 540 }, 'Gold lab template rail');
  await addImage(slide, path.join(staging, 'logo.png'),
    { left: 884, top: 464, width: 70.666667, height: 62.666667 }, 'Lab hexagon logo');

  addText(slide, 'Title', { left: 164, top: 31, width: 782, height: 80 },
    titleLines.join('\n'),
    { typeface: 'Comfortaa', fontSize: '28pt', wrap: 'none' });
  slide.shapes.add({
    geometry: 'rect', name: 'Team title rule',
    position: { left: 169.333333, top: 124, width: 486.666667, height: 0.8 },
    fill: '#595959', line: noLine,
  });

  await addImage(slide, path.join(run, 'fig_decomp.png'),
    { left: 160, top: 137, width: 459, height: 326 },
    'MIRICO-only log-scale plot of static, adaptive and per-frame oracle MSE reductions by revisit interval, including the reflector 4 sensitivity');

  addText(slide, 'Panel heading', { left: 638, top: 152, width: 294, height: 27 },
    '122 s revisit, 3 paths per frame', { fontSize: '15pt', bold: true });

  const bullets = [
    { label: 'All paths.', text: ` ${staticFull.policy} vs ${staticFull.baseline} ${estimate(staticFull)}. ${adaptFull.policy} vs ${adaptFull.baseline} ${estimate(adaptFull)}.` },
    { label: 'Without RETRO_ID 4.', text: ` Static gain ${estimate(staticDrop)}. Adaptive increment ${estimate(adaptDrop)}.` },
    { label: 'Use weighted fixed rotation as the baseline.', text: ' Both adaptive intervals include zero.' },
  ];
  addText(slide, 'MSE reduction, 95% intervals', { left: 638, top: 184, width: 294, height: 26 },
    'MSE reduction [95% interval]', { fontSize: '12pt' });
  addText(slide, 'Results', { left: 638, top: 216, width: 297, height: 246 },
    bullets.map(({ label, text }) => ({
      bulletCharacter: '•', marginLeft: 14 * 12700, indent: -11 * 12700, spaceAfter: 10 * 100,
      runs: [{ run: label, style: { bold: true, fontSize: '14.5pt', typeface: 'Calibri' } }, text],
    })), { fontSize: '14.5pt' });

  addText(slide, 'Source', { left: 159, top: 475, width: 710, height: 53 }, sourceLines,
    { fontSize: '9.5pt', wrap: 'none' });

  slide.speakerNotes.text = makeSpeakerNotesParagraphs({
    cues: english,
    sources: [
      'STFC MIRICO, https://doi.org/10.5286/edata/919. Chilbolton reference dataset, https://doi.org/10.5286/edata/738.',
      'Frozen MIRICO evidence: mirico_primary_val.csv and PROTOCOL_DECOMP.md. The 95% intervals use 1,000 paired UTC-day resamples.',
      'December 6 prior developmental decomposition and August–September smoke test. All current results are exploratory; validation segment previously inspected.',
    ],
  });

  await (await PresentationFile.exportPptx(ppt)).save(draft);
  const receipt = path.join(staging, 's5_decomp.validation.json');
  const finalizerOptions = {
    workspaceDir: root,
    candidatePath: draft,
    finalPath: final,
    pythonExecutable: process.env.MIRICO_DECK_PYTHON,
    integrityValidatorPath: path.join(presentationSkill, 'container_tools', 'inspect_presentation_package_integrity.py'),
    layoutValidatorPath: path.join(presentationSkill, 'container_tools', 'inspect_presentation_layout_geometry.py'),
    requestedSlideCount: 1,
    layoutArgs: ['--expected-slide-size-emu', '9144000,5143500', '--validate-bullet-geometry'],
    fontPolicy: {
      basis: 'user_request', families: ['Calibri', 'Comfortaa'],
      requestQuote: 'Comfortaa 28pt 灰色标题、Calibri 正文 #666666、底部 9–10pt 来源行',
    },
    verifyArtifactToolImport: true,
    receiptPath: receipt,
  };
  try {
    console.log(JSON.stringify(await finalizePresentation(finalizerOptions)));
  } catch (error) {
    // The finalizer verifies the file before this exact publish call, which the Windows sandbox can deny.
    if (error.code !== 'EPERM' || error.syscall !== 'link' || error.dest !== final) throw error;
    const sha256 = (bytes) => createHash('sha256').update(bytes).digest('hex');
    const candidateHash = sha256(await fs.readFile(draft));
    await fs.copyFile(draft, final, constants.COPYFILE_EXCL);
    if (sha256(await fs.readFile(final)) !== candidateHash) throw new Error('PPTX copy hash mismatch');
    await fs.writeFile(receipt, JSON.stringify({
      finalSha256: candidateHash,
      checkedBeforePublication: ['package integrity', 'layout and fonts', 'first-party PPTX import'],
      delivery: 'Verified byte-for-byte exclusive copy after EPERM at finalizer hard link',
    }, null, 2), { flag: 'wx' });
  }
}

const canvasModule = path.join(runtime, '@oai', 'artifact-tool', 'node_modules', 'skia-canvas', 'lib', 'index.mjs');
const { Canvas, FontLibrary, loadImage } = await import(pathToFileURL(canvasModule).href);
if (reviewComfortaa) {
  const font = path.join(staging, 'Comfortaa-Regular.ttf');
  FontLibrary.use('Comfortaa', font);
  if (!FontLibrary.has('Comfortaa')) throw new Error('Could not register local template typeface');
  const metrics = new Canvas(960, 540).getContext('2d');
  metrics.font = "28pt Comfortaa";
  const titleWidth = Math.max(...titleLines.map((line) => metrics.measureText(line).width));
  if (titleWidth > 782) throw new Error(`Comfortaa title is too wide: ${titleWidth}px`);
  console.log(`Comfortaa measured title width ${titleWidth.toFixed(2)}px in 782px box`);
}
const deckToRender = reviewComfortaa
  ? process.env.MIRICO_DECK_REVIEW_PPTX ?? path.join(staging, 's5_comfortaa_candidate_r2.pptx')
  : final;
const saved = await PresentationFile.importPptx(await FileBlob.load(deckToRender));
const speakerScript = [
  '# S5 · Where does the adaptive gain come from?', '', '## English', '',
  english.join(' '), '', '## 中文', '', chinese.join(' '), '',
].join('\n');
try {
  await fs.writeFile(script, speakerScript, { encoding: 'utf8', flag: 'wx' });
} catch (error) {
  if (error.code !== 'EEXIST' || await fs.readFile(script, 'utf8') !== speakerScript) throw error;
}
try {
  await saveBlob(pdf, await saved.export({ format: 'pdf' }));
} catch (error) {
  if (error.message !== 'Worker is not defined') throw error;
  console.log('Artifact Tool direct PDF requires a browser Worker. Packaging the saved PPTX slide render instead.');
  const png = await saved.export({ slide: saved.slides.items[0], format: 'png', scale: 3 });
  const pixels = Buffer.from(await png.arrayBuffer());
  const proof = reviewComfortaa ? 's5_comfortaa_3x.png' : 's5_saved_slide_3x.png';
  await fs.writeFile(path.join(staging, proof), pixels, { flag: 'wx' });
  const frame = new Canvas(720, 405);
  frame.getContext('2d').drawImage(await loadImage(pixels), 0, 0, 720, 405);
  await fs.writeFile(pdf, await frame.toBuffer('pdf'), { flag: 'wx' });
  console.log(`Comfortaa available in the local Skia font library: ${FontLibrary.has('Comfortaa')}`);
}
console.log(`Rendered ${deckToRender} to ${pdf}. Speaker script: ${script}`);

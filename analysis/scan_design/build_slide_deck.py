"""Build the local two-slide Scan Design backup deck from the S2 template."""

import argparse
from copy import deepcopy
import json
from pathlib import Path

from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE_TYPE
from pptx.enum.text import MSO_ANCHOR, MSO_AUTO_SIZE
from pptx.opc.constants import RELATIONSHIP_TYPE as RT
from pptx.oxml.ns import qn
from pptx.oxml.xmlchemy import OxmlElement
from pptx.util import Inches, Pt


ROOT = Path(__file__).resolve().parents[2]
EXTRA = ROOT / "outputs" / "sprint2_review_slides_20261206_001" / "extra"
TEMPLATE = EXTRA / "s2_timescales.pptx"
TEMPLATE_NAMES = {"Title", "Team title rule", "Subtitle", "Source", "Limitation"}
GRAY = RGBColor.from_string("666666")
GOLD = RGBColor.from_string("F2EED5")
WHITE = RGBColor(255, 255, 255)


def get_template_shell(presentation):
    """Reuse the original slide geometry, artwork, theme, fonts and footers."""
    first = presentation.slides[0]
    slide_ids = presentation.slides._sldIdLst
    for slide_id in list(slide_ids)[1:]:
        presentation.part.drop_rel(slide_id.rId)
        slide_ids.remove(slide_id)
    for shape in list(first.shapes):
        if shape.shape_type != MSO_SHAPE_TYPE.PICTURE and shape.name not in TEMPLATE_NAMES:
            shape.element.getparent().remove(shape.element)

    second = presentation.slides.add_slide(first.slide_layout)
    for shape in list(second.shapes):
        shape.element.getparent().remove(shape.element)
    for shape in first.shapes:
        element = deepcopy(shape.element)
        for image in element.xpath(".//a:blip"):
            original_id = image.get(qn("r:embed"))
            if original_id is None:
                raise ValueError("The template contains an externally linked picture")
            new_id = second.part.relate_to(first.part.related_part(original_id), RT.IMAGE)
            image.set(qn("r:embed"), new_id)
        second.shapes._spTree.insert_element_before(element, "p:extLst")
    return first, second


def fill_template_text(slide, name, text):
    shape, = [shape for shape in slide.shapes if shape.name == name]
    shape.text_frame.word_wrap = True
    shape.text_frame.auto_size = MSO_AUTO_SIZE.NONE
    paragraphs = shape.text_frame.paragraphs
    if len(paragraphs) != 1 or len(paragraphs[0].runs) != 1:
        raise ValueError(f"Expected a single template run for {name}")
    paragraphs[0].runs[0].text = text
    return shape


def add_design_figure(slide, figure_path):
    left, top, width, height = [Inches(inches) for inches in (1.653, 1.78, 7.95, 3.24)]
    picture = slide.shapes.add_picture(str(figure_path), left, top, width=width)
    if picture.height > height:
        ratio = height / picture.height
        picture.width = round(picture.width * ratio)
        picture.height = height
    picture.left = left + (width - picture.width) // 2
    picture.top = top + (height - picture.height) // 2
    picture.name = "Scan design figure"
    picture.element.nvPicPr.cNvPr.set("descr", "Predicted relative error by dwell time and ROI area, with break-even and five-percent contours.")


def add_comparison_table(slide, rows):
    column_widths = [1.41, 2.28, 2.66, 1.48]
    row_heights = [0.40, 0.94, 0.94, 0.94]
    members = [("Evidence", "Model expectation", "Observed result", "Verdict"), *rows]
    if len(rows) != 3 or any(len(row) != 4 for row in rows):
        raise ValueError("Expected three four-cell comparisons")
    frame = slide.shapes.add_table(
        len(members), len(column_widths), Inches(1.653), Inches(1.76),
        Inches(sum(column_widths)), Inches(sum(row_heights)),
    )
    frame.name = "Consistency checks table"
    table = frame.table
    table.first_row = False
    table.horz_banding = False
    for column, width in zip(table.columns, column_widths):
        column.width = Inches(width)
    for row, height in zip(table.rows, row_heights):
        row.height = Inches(height)
    for row_index, values in enumerate(members):
        for column_index, value in enumerate(values):
            cell = table.cell(row_index, column_index)
            cell.fill.solid()
            cell.fill.fore_color.rgb = GOLD if row_index == 0 else WHITE
            cell.margin_left, cell.margin_right = Inches(0.09), Inches(0.09)
            cell.margin_top, cell.margin_bottom = Inches(0.05), Inches(0.05)
            cell.vertical_anchor = MSO_ANCHOR.MIDDLE
            text_frame = cell.text_frame
            text_frame.word_wrap = True
            text_frame.auto_size = MSO_AUTO_SIZE.NONE
            paragraph = text_frame.paragraphs[0]
            for index, line in enumerate(value.split("\n")):
                if index:
                    paragraph.add_line_break()
                run = paragraph.add_run()
                run.text = line
                run.font.name = "Calibri"
                run.font.size = Pt(12.5)
                run.font.color.rgb = GRAY
                run.font.bold = row_index == 0 or column_index in (0, 3)


def add_speaker_notes(slide, spec):
    text = slide.notes_slide.notes_text_frame
    text.clear()
    groups = [
        ("Notes", spec["english"]),
        ("中文对照", spec["chinese"]),
        ("Sources", spec["sources"]),
    ]
    for index, (heading, entries) in enumerate(groups):
        if index:
            text.add_paragraph()
            text.add_paragraph()
        paragraph = text.paragraphs[0] if index == 0 else text.add_paragraph()
        run = paragraph.add_run()
        run.text, run.font.bold = heading, True
        for entry in entries:
            paragraph = text.add_paragraph()
            paragraph.text = entry
            paragraph_properties = paragraph._p.get_or_add_pPr()
            paragraph_properties.set("marL", str(int(Inches(0.18))))
            paragraph_properties.set("indent", str(-int(Inches(0.12))))
            bullet = OxmlElement("a:buChar")
            bullet.set("char", "•")
            paragraph_properties.append(bullet)


def write_bilingual_script(spec, target):
    lines = ["# Scan design | 双语讲稿", ""]
    for index, slide in enumerate(spec["slides"], 1):
        lines.extend([f"## Slide {index} · {slide['title']}", "", "### English", ""])
        for text in slide["english"]:
            lines.extend([text, ""])
        lines.extend(["### 中文对照", ""])
        for text in slide["chinese"]:
            lines.extend([text, ""])
        lines.extend(["### Sources", "", *[f"- {entry}" for entry in slide["sources"]], ""])
    target.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def build(spec, output_directory):
    output_directory = output_directory.resolve()
    presentation = Presentation(TEMPLATE)
    presentation.core_properties.title = "Scan ROI design and consistency checks"
    presentation.core_properties.subject = "Sprint 2 Review backup slides"
    presentation.core_properties.comments = ""
    first, second = get_template_shell(presentation)
    for slide, content in zip((first, second), spec["slides"], strict=True):
        for name in ("Title", "Subtitle", "Source", "Limitation"):
            fill_template_text(slide, name, content[name.lower()])
        add_speaker_notes(slide, content)
    add_design_figure(first, ROOT / spec["figure"])
    add_comparison_table(second, spec["comparisons"])
    deck = output_directory / "c_scan_design.pptx"
    presentation.save(deck)
    write_bilingual_script(spec, output_directory / "c_scan_design_SCRIPT.md")

    saved = Presentation(deck)
    assert len(saved.slides) == 2
    assert (saved.slide_width, saved.slide_height) == (Inches(10), Inches(5.625))
    assert len([shape for shape in saved.slides[1].shapes if shape.has_table]) == 1
    for slide, content in zip(saved.slides, spec["slides"], strict=True):
        notes = slide.notes_slide.notes_text_frame.text
        assert all(entry in notes for entry in content["english"] + content["chinese"])
        for shape in slide.shapes:
            assert 0 <= shape.left <= shape.left + shape.width <= saved.slide_width, shape.name
            assert 0 <= shape.top <= shape.top + shape.height <= saved.slide_height, shape.name
    print(deck)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("spec", type=Path, help="Source JSON for wording, references and figure path")
    parser.add_argument("--output-dir", type=Path, default=EXTRA)
    arguments = parser.parse_args()
    build(json.loads(arguments.spec.read_text(encoding="utf-8")), arguments.output_dir)

"""Transfer the template's embedded Comfortaa font into the local results deck."""

import argparse
import hashlib
from pathlib import Path
from xml.dom import minidom
from zipfile import ZIP_DEFLATED, ZipFile


P = 'http://schemas.openxmlformats.org/presentationml/2006/main'
A = 'http://schemas.openxmlformats.org/drawingml/2006/main'
R = 'http://schemas.openxmlformats.org/officeDocument/2006/relationships'
PKG = 'http://schemas.openxmlformats.org/package/2006/relationships'
CT = 'http://schemas.openxmlformats.org/package/2006/content-types'
XMLNS = 'http://www.w3.org/2000/xmlns/'
PRESENTATION = 'ppt/presentation.xml'
RELS = 'ppt/_rels/presentation.xml.rels'
TYPES = '[Content_Types].xml'
SLIDE = 'ppt/slides/slide1.xml'
FONT_REL_ID = 'rIdEmbeddedComfortaa'
FONT_TARGET = 'fonts/comfortaa-regular.fntdata'
FONT_PART = f'ppt/{FONT_TARGET}'


def font_from_template(template):
    with ZipFile(template) as reference:
        presentation = minidom.parseString(reference.read(PRESENTATION))
        fonts = (node for node in presentation.getElementsByTagNameNS(P, 'embeddedFont')
                 if node.getElementsByTagNameNS(P, 'font')[0].getAttribute('typeface') == 'Comfortaa')
        font = next(fonts)
        regular = font.getElementsByTagNameNS(P, 'regular')[0]
        rel_id = regular.getAttributeNS(R, 'id')
        relationships = minidom.parseString(reference.read(RELS))
        target = next(row.getAttribute('Target') for row in relationships.getElementsByTagNameNS(PKG, 'Relationship')
                      if row.getAttribute('Id') == rel_id and row.getAttribute('Type') == f'{R}/font')
        if target != 'fonts/font1.fntdata':
            raise ValueError(f'Unexpected Comfortaa source path: {target}')
        data = reference.read(f'ppt/{target}')
        if data[32:36] != b'\x00\x00\x4c\x50':
            raise ValueError('Expected an embeddable EOT font from the template')
        return data


def patch_presentation(raw):
    doc = minidom.parseString(raw)
    root = doc.documentElement
    if doc.getElementsByTagNameNS(P, 'embeddedFontLst'):
        raise ValueError('Destination already has an embedded font list')
    root.setAttribute('embedTrueTypeFonts', '1')
    root.setAttributeNS(XMLNS, 'xmlns:r', R)
    listing = doc.createElementNS(P, 'p:embeddedFontLst')
    entry = doc.createElementNS(P, 'p:embeddedFont')
    face = doc.createElementNS(P, 'p:font')
    face.setAttribute('typeface', 'Comfortaa')
    face.setAttribute('pitchFamily', '2')
    face.setAttribute('charset', '0')
    regular = doc.createElementNS(P, 'p:regular')
    regular.setAttributeNS(R, 'r:id', FONT_REL_ID)
    entry.appendChild(face)
    entry.appendChild(regular)
    listing.appendChild(entry)
    later = {'custShowLst', 'photoAlbum', 'custDataLst', 'kinsoku', 'defaultTextStyle', 'modifyVerifier', 'extLst'}
    insert_before = next((child for child in root.childNodes if child.localName in later), None)
    root.insertBefore(listing, insert_before)
    return doc.toxml(encoding='utf-8')


def patch_relationships(raw):
    doc = minidom.parseString(raw)
    if any(row.getAttribute('Id') == FONT_REL_ID for row in doc.getElementsByTagNameNS(PKG, 'Relationship')):
        raise ValueError('Font relationship ID is already present')
    relation = doc.createElementNS(PKG, 'Relationship')
    relation.setAttribute('Id', FONT_REL_ID)
    relation.setAttribute('Type', f'{R}/font')
    relation.setAttribute('Target', FONT_TARGET)
    doc.documentElement.appendChild(relation)
    return doc.toxml(encoding='utf-8')


def patch_types(raw):
    doc = minidom.parseString(raw)
    if any(row.getAttribute('Extension') == 'fntdata' for row in doc.getElementsByTagNameNS(CT, 'Default')):
        raise ValueError('Font extension is already registered')
    element = doc.createElementNS(CT, 'Default')
    element.setAttribute('Extension', 'fntdata')
    element.setAttribute('ContentType', 'application/x-fontdata')
    doc.documentElement.insertBefore(element, doc.getElementsByTagNameNS(CT, 'Override')[0])
    return doc.toxml(encoding='utf-8')


def reflow_title(raw):
    doc = minidom.parseString(raw)
    title = next(shape for shape in doc.getElementsByTagNameNS(P, 'sp')
                 if shape.getElementsByTagNameNS(P, 'cNvPr')[0].getAttribute('name') == 'Title')
    lines = title.getElementsByTagNameNS(A, 't')
    old_text = ' '.join(node.firstChild.nodeValue for node in lines)
    new_lines = ('Where does the adaptive gain', 'come from? Real-facility evidence')
    if len(lines) != 2 or old_text != ' '.join(new_lines):
        raise ValueError('Unexpected title in the slide to reflow')
    for node, line in zip(lines, new_lines):
        node.firstChild.nodeValue = line
    return doc.toxml(encoding='utf-8')


def build(template, source, destination):
    data = font_from_template(template)
    patch = {PRESENTATION: patch_presentation, RELS: patch_relationships, TYPES: patch_types,
             SLIDE: reflow_title}
    with ZipFile(source) as deck, ZipFile(destination, 'x', ZIP_DEFLATED) as updated:
        if FONT_PART in deck.namelist():
            raise ValueError('Destination font part is already present')
        for entry in deck.infolist():
            raw = deck.read(entry)
            updated.writestr(entry, patch[entry.filename](raw) if entry.filename in patch else raw)
        updated.writestr(FONT_PART, data)
    with ZipFile(source) as deck, ZipFile(destination) as updated:
        if updated.testzip() is not None or updated.read(FONT_PART) != data:
            raise ValueError('Failed font or archive byte verification')
        if any(updated.read(name) != deck.read(name) for name in deck.namelist() if name not in patch):
            raise ValueError('Unexpected change to an unrelated PowerPoint part')
    print(f'Comfortaa EOT SHA-256 {hashlib.sha256(data).hexdigest()} ({len(data)} bytes)')
    print(f'Updated PPTX SHA-256 {hashlib.sha256(destination.read_bytes()).hexdigest()}')
    print('Verified unchanged speaker notes and visual assets byte-for-byte; slide content patch reflows only the title.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('template', type=Path)
    parser.add_argument('source', type=Path)
    parser.add_argument('destination', type=Path)
    args = parser.parse_args()
    build(args.template, args.source, args.destination)

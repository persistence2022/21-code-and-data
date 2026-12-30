"""Format the editable workbook headers and keep only article metadata."""
import io
import zipfile
from lxml import etree as ET

S = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'


def unpack(source):
    with zipfile.ZipFile(source) as z:
        return {k: z.read(k) for k in z.namelist()}


def package(parts):
    b = io.BytesIO()
    with zipfile.ZipFile(b, 'w', zipfile.ZIP_DEFLATED) as target:
        for path, item in parts.items():
            target.writestr(path, item)
    return b.getvalue()


def write(element):
    return ET.tostring(element, encoding='UTF-8', xml_declaration=True, standalone=True)


def metadata(parts):
    core = 'docProps/core.xml'
    root = ET.fromstring(parts[core])
    for e in list(root):
        if ET.QName(e).localname not in ('title', 'subject') or not e.text:
            root.remove(e)
    parts[core] = write(root)
    application = 'docProps/app.xml'
    root = ET.fromstring(parts[application])
    for e in list(root):
        if ET.QName(e).localname in {'Company', 'Manager', 'TotalTime', 'AppVersion',
                                   'Template', 'HeadingPairs', 'TitlesOfParts'}:
            root.remove(e)
    parts[application] = write(root)


def cell_text(code, value):
    cell = ET.Element(S+'c', r=code, t='inlineStr')
    ET.SubElement(ET.SubElement(cell, S+'is'), S+'t').text = value
    return cell


def workbook(source, inputs):
    z = unpack(io.BytesIO(source))
    metadata(z)
    styles = ET.fromstring(z['xl/styles.xml'])
    for row in styles.find(S+'fonts'):
        row.find(S+'name').set('val', 'Times New Roman')
        for sch in row.findall(S+'scheme'):
            row.remove(sch)
    z['xl/styles.xml'] = write(styles)
    path = 'xl/worksheets/sheet1.xml'
    sheet = ET.fromstring(z[path])
    data = sheet.find(S+'sheetData')
    sets = len(data) == 3
    data[0].insert(0, cell_text('A1', 'Reference' if sets else 'Span from root (m)'))
    if sets:
        sheet.find(S+'dimension').set('ref', 'A1:E3')
        for row in data:
            row.set('spans', '1:5')
        for letter, field, label in [('C', 'low', 'Lower bound (%)'),
                                     ('D', 'high', 'Upper bound (%)'),
                                     ('E', 'target', 'Allowed excess (%)')]:
            data[0].append(cell_text(letter+'1', label))
            for k, obs in enumerate(inputs['comparison']):
                ref = letter+str(k+2)
                ET.SubElement(ET.SubElement(data[k+1], S+'c', r=ref), S+'v').text = str(obs[field])
    for old in sheet.findall(S+'cols'):
        sheet.remove(old)
    widths = [25, 40, 24, 24, 24] if sets else [25, 62]
    cols = ET.Element(S+'cols')
    sheet.insert(sheet.index(data), cols)
    for n, width in enumerate(widths, 1):
        ET.SubElement(cols, S+'col', min=str(n), max=str(n), width=str(width), customWidth='1')
    z[path] = write(sheet)
    return package(z)


def finish(source, inputs):
    parts = unpack(source)
    metadata(parts)
    for name, blob in list(parts.items()):
        if name.endswith('.xlsx'):
            parts[name] = workbook(blob, inputs)
    pending = source.with_suffix('.tmp')
    pending.write_bytes(package(parts))
    pending.replace(source)


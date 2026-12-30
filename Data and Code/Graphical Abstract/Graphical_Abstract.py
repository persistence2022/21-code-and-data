"""Create the editable graphical abstract and its PDF with desktop Microsoft PowerPoint."""
from pathlib import Path
from importlib.util import spec_from_file_location, module_from_spec
import sys
sys.dont_write_bytecode = True
import argparse
import hashlib
import gc
from properties import finish
import zipfile
import time
import pythoncom
import win32com.client as com
import psutil
from lxml import etree as ET
from objects import build_objects, NS
from evidence import read_inputs, require, DATA
from layout import draw_scene


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def state(deck):
    shapes = deck.Slides.Item(1).Shapes
    return dict(windows=deck.Windows.Count, slides=deck.Slides.Count,
                points=[deck.PageSetup.SlideWidth, deck.PageSetup.SlideHeight],
                shapes=shapes.Count, charts=sum(bool(f.HasChart) for f in shapes),
                groups=sum(f.Type == 6 for f in shapes), read_only=bool(deck.ReadOnly))


def inspect(file):
    with zipfile.ZipFile(file) as z:
        require(z.testzip() is None, 'Package CRC')
        xml = ET.fromstring(z.read('ppt/slides/slide1.xml'))
        for k in z.namelist():
            if k.endswith('.rels'):
                require(all(r.get('TargetMode') != 'External' for r in ET.fromstring(z.read(k))),
                        'External resource in ' + k)
        totals = {k: len(xml.xpath('//' + k, namespaces=dict(NS, p=
                   'http://schemas.openxmlformats.org/presentationml/2006/main')))
                  for k in ['p:sp', 'p:pic', 'p:grpSp', 'p:cxnSp', 'c:chart', 'm:oMath']}
        require(totals['m:oMath'] == 1 and totals['c:chart'] == 2, 'Editable objects')
        return totals


def office_support():
    source = DATA / 'plots' / 'office.py'
    spec = spec_from_file_location('powerpoint_tools', source)
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def create(folder, review=None):
    folder = Path(folder).resolve()
    require(not folder.is_relative_to(DATA.parent.parent), 'Choose an output directory outside the article')
    folder.mkdir(parents=True, exist_ok=False)
    source = folder / 'Graphical_Abstract.pptx'
    pdf = source.with_suffix('.pdf')
    inputs = read_inputs()
    build_objects(inputs, source)
    info = dict(seed=sha(source))
    start = time.time()
    tools = office_support()
    pythoncom.CoInitialize()
    deck = app = None
    try:
        app, _ = tools.connect_office(com, source)
        existing = [tools.norm(k.FullName) for k in app.Presentations]
        require(tools.norm(source) not in existing, 'The output is already open')
        deck = app.Presentations.Open(str(source), 0, 0, 0)
        require(not deck.ReadOnly and tools.norm(deck.FullName) == tools.norm(source), 'Work copy')
        require(deck.Windows.Count == 0 and deck.Slides.Count == 1, 'Slide window')
        info.update(engine=app.Name, build=app.Build, release=app.Version, executable=app.Path,
                    existing=len(existing), visible=bool(app.Visible), before=state(deck),
                    pids=[k.pid for k in psutil.process_iter(['name'])
                          if (k.info['name'] or '').lower() == 'powerpnt.exe'])
        slide = deck.Slides.Item(1)
        draw = draw_scene(slide, inputs)
        info.update(illustrations=draw.groups, text=draw.boxes, after=state(deck))
        require(not deck.Windows.Count and deck.Slides.Item(1).Shapes.Count > 9, 'Native artwork')
        deck.Save()
        require(deck.Saved, 'PowerPoint save')
        info['saved'] = sha(source)
        del slide, draw
        deck.Close()
        deck = None
        if review:
            (review / 'Saved by PowerPoint.pptx').write_bytes(source.read_bytes())
        finish(source, inputs)
        info['drawing'] = inspect(source)
        info['pptx'] = sha(source)
        app = None
        gc.collect()
        app, _, _, deck = tools.open_hidden_copy(com, tools.norm(source), True)
        require(not deck.Windows.Count and deck.ReadOnly, 'Readback')
        info.update(reopened=state(deck))
        require(info['after']['shapes'] == info['reopened']['shapes'] and
                info['reopened']['charts'] == 2 and info['reopened']['groups'] == len(info['illustrations']),
                'Reopened shapes')
        require(info['saved'] != info['seed'], 'No drawing saved')
        deck.ExportAsFixedFormat(str(pdf), 2, 2, 0, 1, 1, 0, deck.PrintOptions.Ranges.Add(1, 1),
                                 4, '', False, True, True, False, False)
        if review:
            deck.Slides.Item(1).Export(str(review / 'PowerPoint.png'), 'PNG', 2520, 1008)
        require(info['pptx'] == sha(source), 'Read-only source')
        import pymupdf as fitz
        with fitz.open(pdf) as proof:
            page = proof[0]
            require(len(proof) == 1 and abs(page.rect.width/page.rect.height-2.5) < .0001, 'Canvas')
            require(not page.get_image_info(), 'Bitmap on the PDF page')
            require(all(obs['text'] in page.get_text() for obs in inputs['comparison']),
                    'Printed tuning results')
            for font in page.get_fonts():
                require('TimesNewRoman' in font[3] or 'CambriaMath' in font[3], font[3])
                require(len(proof.extract_font(font[0])[3]) > 0, 'Embedded typeface')
        info.update(pdf=sha(pdf), elapsed=time.time()-start)
    finally:
        if deck is not None:
            deck.Saved = -1
            deck.Close()
        deck = app = None
        gc.collect()
        pythoncom.CoUninitialize()
    return info


def main():
    task = argparse.ArgumentParser(description='PowerPoint artwork for the cable path comparison')
    task.add_argument('output', type=Path, help='New folder outside the article')
    args = task.parse_args()
    create(args.output)


if __name__ == '__main__':
    main()


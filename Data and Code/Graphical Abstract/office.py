"""Use a windowless desktop PowerPoint presentation and the final saved native file."""
from base import *
from science import existing
import time,gc,pythoncom
import win32com.client as com
office=existing(N/'plots/office.py')
def record(p):
    shapes=p.Slides.Item(1).Shapes
    return dict(slides=p.Slides.Count,presentation_windows=p.Windows.Count,readonly=bool(p.ReadOnly),
      width_pt=p.PageSetup.SlideWidth,height_pt=p.PageSetup.SlideHeight,
      top_level=shapes.Count,groups=sum(s.Type==6 for s in shapes),charts=sum(bool(s.HasChart) for s in shapes))
def ppt(src,kind,callback):
    pythoncom.CoInitialize()
    app=doc=None
    try:
        app,pids,prev,doc=office.open_hidden_copy(com,office.norm(src),kind=='read')
        assert doc.Windows.Count==0 and doc.Slides.Count==1
        r=callback(app,doc)
        assert doc.Windows.Count==0
        return r
    finally:
        if doc is not None:
            doc.Saved=-1;doc.Close()
        doc=app=None
        gc.collect();pythoncom.CoUninitialize()
def export(src,pdf,preview=None):
    key=sha(src)
    def build(app,pr):
        data=record(pr)
        slide=pr.Slides.Item(1)
        data['series']={}
        for sh in slide.Shapes:
            if sh.HasChart:
                cc=sh.Chart.SeriesCollection(1)
                vals=cc.Values
                data['series'][sh.Name]={'length':len(vals),'min':min(v for v in vals if v is not None),'max':max(v for v in vals if v is not None)}
                del cc
        assert sorted(p['length'] for p in data['series'].values())==[5,1079]
        note=slide.NotesPage.Shapes.Placeholders(2).TextFrame.TextRange.Text
        data['notes_characters']=len(note)
        assert all(s in note for s in ['Fig. 7','Fig. 9','Fig. 16','Fig. 17','Table 2','Eq. (28)','S14'])
        del sh,slide
        pr.ExportAsFixedFormat(str(pdf),2,2,0,1,1,0,pr.PrintOptions.Ranges.Add(1,1),4,'',False,True,True,False,False)
        if preview:
            pr.Slides.Item(1).Export(str(preview),'PNG',2520,round(data['height_pt']*2520/data['width_pt']))
        return data
    info=ppt(src,'read',build)
    assert sha(src)==key
    with ft.open(pdf) as doc:
        page=doc[0]
        info['images']=len(page.get_image_info())
        info['vectors']=len(page.get_drawings())
        info['fonts']=[v[3] for v in page.get_fonts()]
        info['pdf_bytes']=pdf.stat().st_size
    return info
def label_color(s):
    return int.from_bytes(bytes.fromhex(s),'little')

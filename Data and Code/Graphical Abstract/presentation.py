from office import export,ppt,label_color,com,office,record
from science import material
from native import *
from assembly import plane,blades
from paths import path_panel
import gc,pythoncom
def create(sl,o):
    plane(sl)
    path_panel(sl,o)
    blades(sl,o)
    with block(sl,'Rotor rating'):
        text(sl,'Rotor capacity','5 MW',112,626,42,INK,True)
        text(sl,'Study type','rotor model',112,666,28.5,DIM)
    line(sl,'Study conditions',(35,725),(1645,725),HAIR,1.6)
    with block(sl,'Common operating conditions'):
        for label,txt,x in [('Offset amplitude','1.20 m reflection amplitude',209),('Preload','Zero pretension',529),('Rotation rates','Rotor speeds 0.75, 1.00 and 1.27 rad/s',961),('Carrier range','Carrier band 5 to 9 rad/s',1488)]:
            text(sl,label,txt,x,761,29,DIM)
        for j,x in enumerate([402,677,1260]):
            orb(sl,'Condition separator '+str(j+1),x,762,3.6,3.6,'7DA4B5')
def powerpoint_edit(app,pr):
    info={'application':str(app.Name),'build':str(app.Build),'version':str(app.Version),'before':record(pr)}
    shape=pr.Slides.Item(1).Shapes
    flow=shape.AddLine(900,50,968,50)
    flow.Name='From stationary readings to rotating response'
    flow.Line.Weight=3.8;flow.Line.ForeColor.RGB=label_color(INK)
    flow.Line.EndArrowheadStyle=2
    flow.Line.EndArrowheadLength=2;flow.Line.EndArrowheadWidth=2
    flow.Shadow.Visible=0
    flow.AlternativeText='From three matched stationary readings to rotating inerter tuning'
    # The terminal schematic is expanded from Fig. 1(c). Keep its common port in register.
    device=shape.Item('Parallel terminal')
    device.Top=device.Top+(50.0-(device.Top+device.Height*53./110.))
    info['port_y_pt']=device.Top+device.Height*53./110.
    # Set chart spacing and the response stroke through desktop PowerPoint.
    tune=shape.Item('Excess relative to the selected optimum').Chart
    tune.ChartGroups(1).GapWidth=144
    cur=shape.Item('Spanwise deflection difference').Chart
    cur.SeriesCollection(1).Format.Line.Weight=4.75
    info['chart_gap']=tune.ChartGroups(1).GapWidth
    info['line_width']=cur.SeriesCollection(1).Format.Line.Weight
    # Use named ranges to retain separate scientific objects inside logical groups.
    def collect(group,children):
        # Numeric selection avoids selection-pane localization.
        names={s.Name:k for k,s in enumerate(shape,1)}
        ix=[names[n] for n in children]
        target=shape.Range(tuple(ix)).Group()
        target.Name=group
        info.setdefault('groups',{})[group]=target.GroupItems.Count
    collect('Reflected cable paths',['Projection from the rotating blade','Path Q','Path P','Shared attachment geometry','Path key'])
    collect('Blade assembly',['Tower shell and fixed base','Blade 3','Blade 2','Blade 1 in detail','Hub and spinner'])
    collect('Transfer functions',['Inertial contrast','Difference in inertial cross moments','Consequence of the moment gap'])
    # Leave both editable native charts independent in the Selection Pane.
    collect('Peak excess and decision',['Limit on peak gain','Exact settings','Implementation uncertainty','Bound for sharing','Bound for path-specific tuning','Design consequence'])
    collect('Operating conditions',['Study conditions','Common operating conditions'])
    info['note_shapes']=pr.Slides(1).NotesPage.Shapes.Count
    pr.Save()
    info['after']=record(pr)
    return info
def prepare(target,gen,finalize):
    o=material()
    pr,sl=new()
    gen(sl,o)
    root=Path(target).resolve()
    if not root.is_absolute() or root.is_relative_to(C):
        raise ValueError('Use an external work directory')
    root.mkdir(parents=True,exist_ok=False)
    file=root/'graphical_abstract_final.pptx'
    pdf=file.with_suffix('.pdf')
    pr.save(str(file))
    pythoncom.CoInitialize()
    app,old,items,p=office.open_hidden_copy(com,office.norm(file),False)
    try:
        assert p.Windows.Count==0
        info=powerpoint_edit(app,p)
        p.Close();p=None
        print(info,flush=True)
        finalize(file,o)
        info['reopen']=export(file,pdf)
        print(info['reopen'],flush=True)
    finally:
        if p is not None:p.Saved=-1;p.Close()
        app=None;gc.collect();pythoncom.CoUninitialize()
    info['pptx']=sha(file);info['pdf']=sha(pdf)
    return o,info

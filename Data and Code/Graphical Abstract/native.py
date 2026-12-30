"""Editable PowerPoint vector primitives. Dimensions are in points."""
from base import *
from copy import deepcopy
from pptx import Presentation
from pptx.util import Pt
from pptx.enum.shapes import MSO_SHAPE,MSO_CONNECTOR
from pptx.enum.text import MSO_ANCHOR,MSO_AUTO_SIZE,PP_ALIGN
from pptx.dml.color import RGBColor
from pptx.oxml.ns import qn
from pptx.chart.data import CategoryChartData, XyChartData
from pptx.enum.chart import XL_CHART_TYPE
from science import existing
from functools import lru_cache
import math
from math import cos,sin,pi,radians,atan2
from PIL import ImageFont
from contextlib import contextmanager


WIDTH,HEIGHT=1680,804
INK='102F48';NAVY='163247';DIM='456477';STEEL='65899D';HAIR='C2D6E1';WHITE='FFFFFF'
BLUE='006BA6';VIOLET='7D509B';TEAL='007D70';ORANGE='C3520E'
FONT='Times New Roman';MATH='Cambria Math'
obj=existing(A/'objects.py')
em=obj.elem; tag=obj.xml_tag
def sub(parent,elname,**kw):return ET.SubElement(parent,qn(elname),{k:str(v) for k,v in kw.items()})
def rgb(h):return RGBColor.from_string(h)
def u(x):return str(round(x*12700))
def ttype(e):return ET.QName(e).localname
def extent(items):
    x,y=zip(*items)
    return min(x),min(y),max(x)-min(x),max(y)-min(y)
def color_fill(sp,fill):
    for j in list(sp):
        if ttype(j) in {'noFill','solidFill','gradFill','blipFill','pattFill','grpFill'}:sp.remove(j)
    if not fill:el=sub(sp,'a:noFill')
    elif type(fill)==str:
        el=sub(sp,'a:solidFill');sub(el,'a:srgbClr',val=fill)
    else:
        raise ValueError('Only solid vector fills are accepted')
    prev=next((k for k in list(sp) if ttype(k) in ['ln','effectLst','effectDag','scene3d','sp3d','extLst','prstDash','custDash','round','bevel','miter','headEnd','tailEnd']),None)
    if prev is not None:prev.addprevious(el)
def line_style(sp,ink=None,wt=1,dash=None,cap='rnd',end=None):
    for k in sp.findall(qn('a:ln')):sp.remove(k)
    ln=sub(sp,'a:ln',w=u(wt),cap=cap)
    color_fill(ln,ink)
    if ink:
        sub(ln,'a:prstDash',val=dash or 'solid')
        sub(ln,'a:round')
        if end:sub(ln,'a:tailEnd',type=end,w='med',len='med')
def clean_shape(s,name,fill=None,stroke=None,wt=1,dash=None,cap='rnd',end=None,alt=None):
    s.name=name
    el=s._element
    n=el.find('.//'+qn('p:cNvPr'))
    if alt:n.set('descr',alt)
    for k in list(el):
        if ttype(k) in ['txBody','style']:el.remove(k)
    sp=el.find(qn('p:spPr'))
    color_fill(sp,fill)
    line_style(sp,stroke,wt,dash,cap,end)
    return s
@lru_cache
def typeface(bold,italic):
    return ImageFont.truetype(str(Path(os.environ['WINDIR'])/'Fonts'/('times'+('bi' if italic and bold else 'bd' if bold else 'i' if italic else '')+'.ttf')),1000)
def measure(s,size,b=False,it=False):
    return typeface(b,it).getlength(s)*size/1000
def text(sl,name,msg,x,y,size,col=INK,bold=False,align='center',width=None,it=False,leading=1.15):
    w=width or (max(measure(t,size,bold,it) for t in msg.split('\n'))+size*.38+3)
    h=size*leading*len(msg.split('\n'))+3
    l=x-{'left':0,'center':w/2,'right':w}[align]
    sh=sl.shapes.add_textbox(Pt(l),Pt(y-h/2),Pt(w),Pt(h))
    sh.name=name
    fr=sh.text_frame
    fr.word_wrap=False
    fr.margin_left=fr.margin_top=fr.margin_right=fr.margin_bottom=Pt(0)
    fr.auto_size=MSO_AUTO_SIZE.NONE
    fr.vertical_anchor=MSO_ANCHOR.MIDDLE
    for i,t in enumerate(msg.split('\n')):
        p=fr.add_paragraph() if i else fr.paragraphs[0]
        p.alignment={'center':PP_ALIGN.CENTER,'left':PP_ALIGN.LEFT,'right':PP_ALIGN.RIGHT}[align]
        p.line_spacing=1.0;p.space_before=p.space_after=Pt(0)
        r=p.add_run()
        r.text=t; f=r.font;f.name=FONT;f.size=Pt(size);f.bold=bold;f.italic=it;f.color.rgb=rgb(col)
        rp=r._r.get_or_add_rPr();rp.set('lang','en-US');rp.set('kern','1100')
        for face in ['a:ea','a:cs']:sub(rp,face,typeface=FONT)
        ep=sub(p._p,'a:endParaRPr',lang='en-US',sz=round(size*100))
        sub(ep,'a:latin',typeface=FONT)
    return sh
def formula(sl,name,terms,x,y,size,w,col=INK,align='center',bold=False):
    """PPT native a14:m equation with separate roman and mathematical italic runs."""
    h=1.4*size
    l=x-{'left':0,'center':w/2,'right':w}[align]
    sh=sl.shapes.add_textbox(Pt(l),Pt(y-h/2),Pt(w),Pt(h))
    sh.name=name
    fr=sh.text_frame
    fr.word_wrap=False;fr.auto_size=MSO_AUTO_SIZE.NONE
    fr.margin_left=fr.margin_right=fr.margin_top=fr.margin_bottom=Pt(0)
    fr.vertical_anchor=MSO_ANCHOR.MIDDLE
    p=fr.paragraphs[0]._p;p.clear()
    em('a:pPr',p,algn={'center':'ctr','left':'l','right':'r'}[align])
    root=em('a14:m');p.append(root)
    math=em('m:oMath',root)
    def run(par,s,style='p'):
        r=em('m:r',par);mp=em('m:rPr',r)
        em('m:sty',mp,**{tag('m:val'):('b' if style=='p' and bold else style)})
        prop=em('a:rPr',r,sz=str(round(size*100)),lang='en-US')
        em('a:srgbClr',em('a:solidFill',prop),val=col);em('a:latin',prop,typeface=MATH)
        em('m:t',r).text=s
    for k in terms:
        if isinstance(k,str):run(math,k)
        elif k[0]=='sub':
            token=em('m:sSub',math)
            run(em('m:e',token),k[1],'i');run(em('m:sub',token),k[2],'p')
        elif k[0]=='sup':
            token=em('m:sSup',math)
            run(em('m:e',token),k[1],'i');run(em('m:sup',token),k[2],'p')
        else:run(math,k[1],k[0])
    em('a:endParaRPr',p,sz=str(round(size*100)),lang='en-US')
    return sh
def rect(sl,name,x,y,w,h,fill,stroke=None,wt=1,alt=None):
    return clean_shape(sl.shapes.add_shape(MSO_SHAPE.RECTANGLE,*map(Pt,(x,y,w,h))),name,fill,stroke,wt,alt=alt)
def orb(sl,name,x,y,rx,ry,fill,stroke=None,wt=1,diamond=False,alt=None):
    return clean_shape(sl.shapes.add_shape(MSO_SHAPE.DIAMOND if diamond else MSO_SHAPE.OVAL,*map(Pt,(x-rx,y-ry,rx*2,ry*2))),name,fill,stroke,wt,alt=alt)
def line(sl,name,start,finish,col=INK,lw=1,dash=None,cap='rnd',end=None):
    return clean_shape(sl.shapes.add_connector(MSO_CONNECTOR.STRAIGHT,*map(Pt,(*start,*finish))),name,None,col,lw,dash,cap,end)
def vpath(sl,name,segments,fill=None,ink=None,lw=1,close=False,dash=None,alt=None):
    pts=[(m[i],m[i+1]) for m in segments for i in range(0,len(m),2)]
    x,y,w,h=extent(pts)
    w,h=max(w,.001),max(h,.001)
    sh=sl.shapes.add_shape(MSO_SHAPE.RECTANGLE,*map(Pt,(x,y,w,h)))
    sp=sh._element.find(qn('p:spPr'))
    for item in sp.findall(qn('a:prstGeom')):sp.remove(item)
    g=sub(sp,'a:custGeom')
    for s in ('avLst','gdLst','ahLst','cxnLst'):sub(g,'a:'+s)
    sub(g,'a:rect',l='l',t='t',r='r',b='b')
    path=sub(sub(g,'a:pathLst'),'a:path',w=u(w),h=u(h),fill='norm' if fill else 'none',stroke=1 if ink else 0,extrusionOk=0)
    for j,m in enumerate(segments):
        c=sub(path,'a:'+('moveTo' if not j else {2:'lnTo',4:'quadBezTo',6:'cubicBezTo'}[len(m)]))
        for i in range(0,len(m),2):sub(c,'a:pt',x=u(m[i]-x),y=u(m[i+1]-y))
    if close:sub(path,'a:close')
    return clean_shape(sh,name,fill,ink,lw,dash,alt=alt)
def poly(sl,name,pts,fill,ink=None,lw=1,alt=None):return vpath(sl,name,pts,fill,ink,lw,True,alt=alt)
@contextmanager
def block(sl,name,alt=None):
    old=len(sl.shapes)
    yield
    kids=list(sl.shapes)[old:]
    assert kids,name
    g=sl.shapes.add_group_shape(kids)
    g.name=name
    if alt:g._element.find('.//'+qn('p:cNvPr')).set('descr',alt)
def new():
    """Reuse the project's existing one-slide Office master. Rebuild the artwork in a copy."""
    pr=Presentation(str(original()))
    assert len(pr.slides)==1
    sl=pr.slides[0]
    tree=sl.shapes._spTree
    for e in list(tree)[2:]:tree.remove(e)
    for r in list(sl.part.rels.values()):
        if r.reltype.split('/')[-1] in ['chart','image']:sl.part.drop_rel(r.rId)
    pr.slide_width=Pt(WIDTH);pr.slide_height=Pt(HEIGHT)
    pr._element.find(qn('p:sldSz')).set('type','custom')
    sl.name='Cable paths and shared inerter tuning'
    sl.background.fill.solid()
    sl.background.fill.fore_color.rgb=rgb(WHITE)
    sl.shapes.turbo_add_enabled=True
    return pr,sl
def chart(sl,kind,data,name,rect,bounds):
    return obj.chart(sl,kind,data,name,rect,bounds)
def add_terminal(sl):
    group=ET.parse(A/'terminal.xml').getroot()
    assert len(group)==27
    for item in list(group)[2:]:
        shape=deepcopy(item)
        shape.find('.//{*}cNvPr').set('id',str(sl.shapes._next_shape_id))
        sl.shapes._spTree.insert_element_before(shape,'p:extLst')

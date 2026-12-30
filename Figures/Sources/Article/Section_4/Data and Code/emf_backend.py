from pathlib import Path
import os,ctypes as ct,math,struct
from ctypes import wintypes as wt
import numpy as np
from matplotlib.backend_bases import RendererBase
from matplotlib.path import Path as MplPath
from matplotlib.font_manager import findfont,get_font
from matplotlib.ft2font import LoadFlags

lib=ct.WinDLL('gdi32',use_last_error=True)
ip=ct.c_void_p;I=ct.c_int;U=ct.c_uint;strW=ct.c_wchar_p
class Brush(ct.Structure):
    _fields_=[('style',U),('color',U),('hatch',ct.c_size_t)]
def api(name,restype,*args):
    f=getattr(lib,name)
    f.argtypes=args;f.restype=restype;return f
def check(result):
    if not result:raise ct.WinError(ct.get_last_error())
    return result
openmf=api('CreateEnhMetaFileW',ip,ip,strW,ip,strW)
closemf=api('CloseEnhMetaFile',ip,ip)
delete=api('DeleteEnhMetaFile',I,ip)
save=api('SaveDC',I,ip);restore=api('RestoreDC',I,ip,I)
select=api('SelectObject',ip,ip,ip)
stock=api('GetStockObject',ip,I)
free=api('DeleteObject',I,ip)
gm=api('SetGraphicsMode',I,ip,I)
mapmode=api('SetMapMode',I,ip,I)
window=api('SetWindowExtEx',I,ip,I,I,ip)
viewport=api('SetViewportExtEx',I,ip,I,I,ip)

header=api('GetEnhMetaFileHeader',U,ip,U,ip)
def physical_grid(rc):






    dc=check(openmf(None,None,ct.byref(rc),None))
    try:
        check(move(dc,0,0,None))
        check(line(dc,1,1))
    finally:
        handle=check(closemf(dc))
    try:
        b=ct.create_string_buffer(108)
        if check(header(handle,ct.sizeof(b),ct.byref(b)))<88:
            raise RuntimeError('Incomplete enhanced-metafile header')
        pixels=struct.unpack_from('<4i',b.raw,72)
        if min(pixels)<=0:raise ValueError('Invalid recording device')
        return pixels
    finally:
        check(delete(handle))
def page_pixels(grid,width,height):
    x,y,a,b=grid
    return round(width*x/(100*a)),round(height*y/(100*b))

def check_mapping(blob):

    if len(blob)<108 or blob[40:44]!=b' EMF':raise ValueError('Not an EMF')
    f=struct.unpack_from('<4i',blob,24)
    physical=struct.unpack_from('<4i',blob,72)
    want=page_pixels(physical,f[2]-f[0],f[3]-f[1])
    seen=[];i=0
    while i<len(blob):
        tag,n=struct.unpack_from('<II',blob,i)
        if n<8 or i+n>len(blob) or n%4:raise ValueError('Bad record')
        if tag==11:seen.append(struct.unpack_from('<2i',blob,i+8))
        i+=n
    if seen!=[want] or min(want)<=0:
        raise ValueError(('Device and page scales disagree',want,seen))

clip=api('IntersectClipRect',I,ip,I,I,I,I)
pen=api('ExtCreatePen',ip,U,U,ip,U,ip)
solid=api('CreateSolidBrush',ip,U)
begin=api('BeginPath',I,ip);end=api('EndPath',I,ip)
move=api('MoveToEx',I,ip,I,I,ip);line=api('LineTo',I,ip,I,I)
bezier=api('PolyBezierTo',I,ip,ip,U)
close=api('CloseFigure',I,ip)
fill=api('FillPath',I,ip);stroke=api('StrokePath',I,ip);paint=api('StrokeAndFillPath',I,ip)
txtcolor=api('SetTextColor',U,ip,U);align=api('SetTextAlign',U,ip,U)
bk=api('SetBkMode',I,ip,I)
newfont=api('CreateFontW',ip,I,I,I,I,I,U,U,U,U,U,U,U,U,strW)
printw=api('ExtTextOutW',I,ip,I,I,U,ip,strW,U,ip)
S=100
def u(x):return round(x*S)
def color(c):
    if len(c)==4 and abs(c[3]-1)>1e-10:raise ValueError('Transparency is unsupported')
    return sum(round(x*255)<<(8*i)for i,x in enumerate(c[:3]))
class Emf(RendererBase):
    def __init__(self,path,w,h):
        super().__init__()
        self.w=w;self.h=h;self.dpi=72
        rc=wt.RECT(0,0,round(2540*w/72),round(2540*h/72))
        physical=physical_grid(rc)
        self.dc=dc=check(openmf(None,str(path),ct.byref(rc),None))
        check(gm(dc,2))
        check(mapmode(dc,8))
        check(window(dc,u(w),u(h),None))
        wd,hd=page_pixels(physical,rc.right,rc.bottom)
        check(viewport(dc,wd,hd,None))
        check(bk(dc,1));align(dc,24)
        self.cleaned=False
    def get_canvas_width_height(self):return self.w,self.h
    def finish(self):
        if not self.cleaned:
            metafile=check(closemf(self.dc));check(delete(metafile));self.cleaned=True
    def point(self,p):return (u(p[0]),u(self.h-p[1]))
    def addclip(self,gc):
        rect=gc.get_clip_rectangle()
        if rect is not None:
            a,b,c,d=rect.extents
            if np.isfinite([a,b,c,d]).all():
                check(clip(self.dc,u(a),u(self.h-d),u(c),u(self.h-b)))
        if gc.get_clip_path()[0] is not None:raise ValueError('Nonrectangular clip')
    def draw_path(self,gc,path,transform,rgbFace=None):
        dc=self.dc
        do_fill=rgbFace is not None and (len(rgbFace)<4 or rgbFace[3]>0)
        rgb=gc.get_rgb()
        do_stroke=gc.get_linewidth()>0 and (len(rgb)<4 or rgb[3]>0)
        if not (do_fill or do_stroke):return
        lev=check(save(dc));handles=[]
        try:
            self.addclip(gc)
            if do_fill:
                brush=check(solid(color(rgbFace)))
                handles.append(brush);check(select(dc,brush))
            else:check(select(dc,stock(5)))
            if do_stroke:
                off,seq=gc.get_dashes()
                if off:raise ValueError('A non-zero dash origin requires custom path segmentation')
                style=0x10000+{'round':0,'butt':0x200,'projecting':0x100}[gc.get_capstyle()]
                style+={'round':0,'bevel':0x1000,'miter':0x2000}[gc.get_joinstyle()]
                data=None;n=0
                if seq is not None and len(seq):
                    style+=7;n=len(seq)
                    data=(U*n)(*[max(1,u(q))for q in seq])
                brush=Brush(0,color(rgb),0)
                p=check(pen(style,max(1,u(gc.get_linewidth())),ct.byref(brush),n,data))
                handles.append(p);check(select(dc,p))
            else:check(select(dc,stock(8)))
            check(begin(dc))
            count=0;prev=None
            for coords,op in path.iter_segments(transform,remove_nans=True,curves=True,simplify=False,snap=False):
                if op==MplPath.CLOSEPOLY:
                    check(close(dc));continue
                pts=coords.reshape(-1,2)
                if op==MplPath.MOVETO:check(move(dc,*self.point(pts[0]),None))
                elif op==MplPath.LINETO:check(line(dc,*self.point(pts[0])));count+=1
                elif op in (MplPath.CURVE3,MplPath.CURVE4):
                    if op==MplPath.CURVE3:pts=np.array([(prev+2*pts[0])/3,(pts[1]+2*pts[0])/3,pts[1]])
                    p=(wt.POINT*3)(*[wt.POINT(*self.point(q))for q in pts])
                    check(bezier(dc,p,3));count+=1
                else:raise ValueError(op)
                prev=pts[-1]
            check(end(dc))
            if count:check((paint if do_stroke and do_fill else fill if do_fill else stroke)(dc))
        finally:
            check(restore(dc,lev))
            for h in handles:check(free(h))
    def metrics(self,s,prop):
        font=get_font(findfont(prop,fallback_to_default=False))
        font.set_size(prop.get_size_in_points(),72)
        font.set_text(s,0.,flags=LoadFlags.NO_HINTING)
        w,h=font.get_width_height()
        return w/64,h/64,font.get_descent()/64
    def get_text_width_height_descent(self,s,prop,ismath):
        if ismath:raise ValueError('Use a plain Unicode symbol for this renderer')
        return self.metrics(s,prop)
    def draw_text(self,gc,x,y,s,prop,angle,ismath=False,mtext=None):
        if not s:return
        if ismath:raise ValueError('Unsupported math')
        dc=self.dc;lev=check(save(dc))
        weight=prop.get_weight()
        if isinstance(weight,str):weight=700 if weight in ('bold','heavy','semibold') else 400
        opt=round(angle*10)
        handle=check(newfont(-u(prop.get_size_in_points()),0,opt,opt,int(weight),int(prop.get_style()!='normal'),0,0,1,4,0,4,0,'Times New Roman'))
        try:
            self.addclip(gc)
            check(select(dc,handle));txtcolor(dc,color(gc.get_rgb()))

            pos=[0]+[u(self.metrics(s[:j],prop)[0]) for j in range(1,len(s)+1)]
            dx=(I*len(s))(*np.diff(pos).astype(int))
            check(printw(dc,u(x),u(y),0,None,s,len(s),dx))
        finally:
            check(restore(dc,lev));check(free(handle))
    def draw_image(self,*args,**kwargs):raise ValueError('Bitmap drawing was requested')

def export(fig,path):
    if os.name!='nt':raise OSError('This export backend requires Windows')
    dpi=fig.dpi
    temp=path.with_name(path.stem+'.new.emf')
    page=Emf(temp,*(fig.get_size_inches()*72))
    try:
        fig.set_dpi(72);fig.draw(page)
    finally:
        fig.set_dpi(dpi);page.finish()
    q=bytearray(temp.read_bytes());i=0;tags=[]
    while i<len(q):
        op,n=struct.unpack_from('<II',q,i)
        assert n>=8 and i+n<=len(q)
        if op==84:


            chars,offset=struct.unpack_from('<II',q,i+44)
            advances=struct.unpack_from('<I',q,i+72)[0]
            end=offset+2*chars
            if advances:
                assert 0<=advances-end<=2 and advances+4*chars<=n
                q[i+end:i+advances]=bytes(advances-end)
        tags.append(op);i+=n
    assert tags[-1]==14 and tags.count(84)>0 and not (set(tags)&{76,77,78,79,80,81,114,116})
    check_mapping(q)
    temp.write_bytes(q)
    os.replace(temp,path)



import os,sys,json,hashlib,io,copy,re
from pathlib import Path
from functools import lru_cache
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import ticker,colors
from matplotlib.lines import Line2D
from matplotlib.patches import Patch,Rectangle
from matplotlib.font_manager import findfont,FontProperties
from matplotlib.legend import Legend
from matplotlib.text import Text
from matplotlib.transforms import Bbox
BASE=Path(__file__).resolve().parents[1]
HOME=BASE
FON='Times New Roman'
INK='#183449';GREY='#536A77';SKY='#006BA6';GRN='#007D70';ORG='#C3520E'
VIO='#7D509B';GOLD='#986605';ICE='#D9E4EB';PALE='#EAF2F6';WARM='#FDF0E5';MINT='#E4F3EF';PURPLE='#F2EBF7'
LIGHT='#98AEBB';WHITE='white'
C0,C1,C2=SKY,GRN,ORG
SOUTH=GREY;TOWER=VIO;PER=INK
FIX=SKY;TAPER=GRN
FIRST=GREY;EIGHT=GOLD;SCALAR=ORG;STAT=VIO;MOM=GRN;MESH=INK
P1=SKY;P2=ORG
CURVE=1.28;AUX=1.03;LREF=.84;FRAME=.63;GRID=.38;SYM=4.5
SIZE=9.5;LABEL=10.;TICK=9.;LEG=9.;PANEL=11.5
W=190*72/25.4
RAT=[.95,1.,1.07,1.14]
XRT='Inertance ratio'
XFR='Carrier frequency (rad/s)'
XOM='Rotor speed (rad/s)'
XMX='Constant-offset fraction'
YGN='Tip gain (μm/N)'
YPG='Peak gain (μm/N)'
YSK='Spring stiffness (kN/m)'
YDC='Damping (kN s/m)'
YLS='Selection loss (%)'
YGAP='Gain difference (%)'
MM='–'
def setup(root):
    global HOME
    HOME=Path(root).resolve()
    os.environ.setdefault('SOURCE_DATE_EPOCH','1767225600')

    findfont(FontProperties(family=FON),fallback_to_default=False)
    mpl.rcParams.update({'font.family':FON,'font.size':SIZE,'mathtext.fontset':'custom',
        'mathtext.rm':FON,'mathtext.it':FON+':italic','mathtext.bf':FON+':bold','mathtext.sf':FON,'mathtext.tt':FON,
        'mathtext.cal':FON+':italic','text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':GREY,
        'axes.linewidth':FRAME,'axes.labelsize':LABEL,'axes.labelpad':3.,'axes.axisbelow':True,
        'axes.spines.top':False,'axes.spines.right':False,'axes.xmargin':.035,'axes.ymargin':.06,
        'axes.formatter.useoffset':False,'axes.unicode_minus':True,'xtick.color':INK,'ytick.color':INK,
        'xtick.labelsize':TICK,'ytick.labelsize':TICK,'xtick.major.size':3.0,'ytick.major.size':3.0,
        'xtick.major.width':.60,'ytick.major.width':.60,'xtick.major.pad':2.4,'ytick.major.pad':2.4,
        'xtick.minor.size':1.7,'ytick.minor.size':1.7,'xtick.minor.width':.4,'ytick.minor.width':.4,
        'legend.fontsize':LEG,'legend.frameon':False,'legend.handlelength':1.75,'legend.handletextpad':.48,
        'legend.borderaxespad':.45,'legend.borderpad':.16,'legend.labelspacing':.30,'legend.columnspacing':1.0,
        'grid.color':ICE,'grid.linewidth':GRID,'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none',
        'svg.hashsalt':'three-blade-response','path.simplify':False,'path.snap':False,'figure.dpi':144,
        'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white','savefig.transparent':False,
        'lines.solid_capstyle':'round','lines.dash_capstyle':'butt','lines.dash_joinstyle':'round',
        'lines.linewidth':CURVE,'lines.markersize':SYM,'lines.markeredgewidth':.88,'scatter.edgecolors':'face',
        'figure.max_open_warning':0})
    table.cache_clear()

def figroot():
    return HOME/'figures'
def sha(f):
    with f.open('rb') as s:return hashlib.file_digest(s,'sha256').hexdigest()
def file(tag):
    if tag=='harmonic_parts':return HOME/'gravity/curves.csv'
    return HOME/('tables' if tag.startswith('@')else 'input' if tag.startswith('!')else 'results')/(tag.lstrip('@!')+'.csv')
@lru_cache(None)
def table(tag):

    def numeric(column):
        try:return column.astype(float)
        except (TypeError,ValueError):return column
    return pd.read_csv(file(tag),dtype=str).apply(numeric)
def pick(a,**keys):
    m=np.ones(len(a),dtype=bool)
    for k,v in keys.items():
        if isinstance(v,(list,tuple,set,np.ndarray)):m &=a[k].isin(v).values
        elif isinstance(v,(int,float,np.number)):m &=np.isclose(a[k],v,rtol=1e-12,atol=1e-14)
        else:m &=a[k]==v
    return a.loc[m].copy()
def face(h,level=.25):
    return colors.to_hex(np.array(colors.to_rgb(h))*level+1-level)
def ink_for(bg):
    def lum(h):
        c=np.array(colors.to_rgb(h))
        return np.dot(np.where(c<=.04045,c/12.92,((c+.055)/1.055)**2.4),[.2126,.7152,.0722])
    light=lum(bg)+.05
    if light<=1.05/4.5:return WHITE
    if light/(lum(INK)+.05)>=4.5:return INK
    return '#041623'
def linear(a,n=5,nt=False):
    ticks=ticker.MaxNLocator(nbins=n,integer=nt,steps=[1,1.5,2,2.5,4,5,6,8,10])
    a.set_major_locator(ticks)
def tens(ax,which='y',step=1):

    exp=str.maketrans('0123456789-','⁰¹²³⁴⁵⁶⁷⁸⁹⁻')
    unit=ax.yaxis if which=='y' else ax.xaxis
    if which=='y':ax.set_yscale('log')
    else:ax.set_xscale('log')
    unit.set_major_locator(ticker.LogLocator(base=10,numticks=20))
    unit.set_major_formatter(ticker.FuncFormatter(lambda x,pos:('10'+str(int(round(np.log10(x)))).translate(exp)) if int(round(np.log10(x)))%step==0 else ''))
    unit.set_minor_locator(ticker.NullLocator() if step>1 else ticker.LogLocator(10,subs=[2.,5.],numticks=20))
    unit.set_minor_formatter(ticker.NullFormatter())
def curve(a,x,y,lab,c=INK,ls='-',m=None,me=None,lw=CURVE,sz=SYM,filled=False,z=3,**kw):
    return a.plot(x,y,label=lab,color=c,ls=ls,marker=m,markevery=me,lw=lw,ms=sz,
             markeredgecolor=c,markerfacecolor=c if filled else WHITE,zorder=z,**kw)[0]
def pts(a,x,y,lab,c,m='o',sz=SYM,filled=False,z=5,**kw):
    return curve(a,x,y,lab,c,'none',m,None,0,sz,filled,z,**kw)
def key(lab,c=INK,ls='-',m=None,fill=False,lw=CURVE,sz=SYM):
    return Line2D([],[],label=lab,color=c,ls=ls,lw=lw,marker=m,ms=sz,markeredgecolor=c,markerfacecolor=c if fill else WHITE)
def dash(a,h=0,c=GREY,ls=(0,(3.,2.5)),lw=LREF,z=1):
    return a.axhline(h,c=c,ls=ls,lw=lw,zorder=z)
def mark(a,x,c=GREY,ls=(0,(3.,2.5)),lw=LREF):
    return a.axvline(x,c=c,ls=ls,lw=lw,zorder=1)
def label(a,x,y,t,c=INK,align='left',va='center',s=SIZE,relative=False,weight='normal',**kw):
    return a.text(x,y,t,transform=a.transAxes if relative else a.transData,ha=align,va=va,fontsize=s,color=c,fontweight=weight,**kw)
def axes(a,x,y,limx=None,limy=None,xt=None,yt=None,xlab=None,ylab=None):
    a.set(xlabel=x,ylabel=y)
    if xt is not None:a.set_xticks(xt,labels=xlab)
    if yt is not None:a.set_yticks(yt,labels=ylab)
    if limx is not None:a.set_xlim(*limx)
    if limy is not None:a.set_ylim(*limy)
def leg(a,loc='upper right',nc=1,handles=None,**kw):
    return a.legend(loc=loc,ncol=nc,handles=handles,**kw)
def top(a,nc=2,handles=None,dx=0,dy=0,**kw):

    a._try_inset=handles,dict(kw)
    wr=a._width;ht=a._height
    return a.legend(loc='center',bbox_to_anchor=(.5+dx/wr,1+(a._top/2+dy)/ht),
            handles=handles,ncol=nc,borderaxespad=0,**kw)
def xtR(a):
    a.set_xticks(RAT,labels=['0.95','1.00','1.07','1.14'])
    a.set_xlim(.935,1.155)
def tracks(a,d,x,y=('collective','lower','upper'),me=60):
    for j,(tag,col,ls,m) in enumerate([('Collective',C0,'-','o'),('Lower',C1,'--','s'),('Upper',C2,'-.','^')]):
        curve(a,d[x],d[y[j]],tag,col,ls,m,(j*me//3,me)if me else None,sz=3.75)
def path_curves(a,x1,y1,x2,y2,mi=None):
    curve(a,x1,y1,'Constant',FIX,'-','o' if mi else None,mi)
    curve(a,x2,y2,'Tapered',TAPER,'--','s' if mi else None,mi)


def window(x,y,lo,hi):




    x,y=np.asarray(x),np.asarray(y)
    assert np.all(np.diff(x)>=0)and x[0]<=lo<hi<=x[-1]
    sub=(x>lo)&(x<hi)
    return np.r_[lo,x[sub],hi],np.r_[np.interp(lo,x,y),y[sub],np.interp(hi,x,y)]

def _occupied(ax,box,rend,u):


    def intersects(v,padding=4.6,area=False):
        box2=box.padded(padding*u)
        w=v.vertices
        if not len(w):return False
        if ((w[:,0]>=box2.x0)&(w[:,0]<=box2.x1)&(w[:,1]>=box2.y0)&(w[:,1]<=box2.y1)).any():return True
        return len(w)>1 and v.intersects_bbox(box2,filled=area)
    for a in ax.lines:
        if not a.get_visible():continue
        pad=max(3.5,a.get_markersize()/2.+3.0) if a.get_marker()not in [None,'None','none','',' ']else 3.8
        if intersects(a.get_transform().transform_path(a.get_path()),pad):return True
    for a in ax.patches:
        if a.get_visible()and intersects(a.get_transform().transform_path(a.get_path()),3.8,True):return True
    for a in ax.collections:
        if not a.get_visible():continue
        for p in a.get_paths():
            if intersects(a.get_transform().transform_path(p),4.7,True):return True
    for a in ax.texts:
        if a.get_visible() and a.get_window_extent(rend).padded(4.5*u).overlaps(box):return True
    return False

def place(sheet):




    sheet.f.canvas.draw()
    rend=sheet.f.canvas.get_renderer();u=sheet.f.dpi/72.
    locs=[]
    for j,ax in enumerate(sheet.ax):
        old=ax.get_legend()
        if old is None:locs.append('direct labels');continue
        chosen='outside'


        outside={'4':'a','11':'d','13':'c','S1':'ab','S5':'abcdef','S8':'ab',
                 'S11':'c','S13':'b','S18':'abcd','S20':'bd','S21':'cd','S22':'d',
                 '16':'bcd','17':'bd','S23':'cd','S24':'abcd','S25':'abcd','18':'acd','S26':'abcd','20':'cd','21':'cd','S27':'cd','S28':'d','S29':'abcd','S30':'abcd'}
        allow=chr(97+j)not in outside.get(sheet.name[7:],'')
        if allow and hasattr(ax,'_try_inset') and len(ax.patches)<5 and (ax.lines or ax.collections):


            count=len(old.get_texts())
            if count>1 and count<=5:
                hs,opts=ax._try_inset
                fg=dict(opts);fg.pop('ncol',None);fg.pop('ncols',None)
                fg.update(frameon=True,fancybox=False,facecolor='white',edgecolor='none',framealpha=1.,borderaxespad=.58)
                for ncol in ([1,2]if count>=4 else [1]):
                    for loc in ('upper right','upper left','lower right','lower left'):
                        legend=ax.legend(handles=hs,ncol=ncol,loc=loc,**fg)
                        bbox=legend.get_window_extent(rend)
                        if bbox.width>ax.bbox.width*.70 or bbox.height>ax.bbox.height*.45:continue
                        if _occupied(ax,bbox,rend,u):continue
                        chosen=loc;break
                    if chosen!='outside':break
                if chosen=='outside':ax.legend_=old
        locs.append(chosen)
    for i in range(sheet.rows):
        indexes=range(i*sheet.cols,(i+1)*sheet.cols)
        if all(locs[z] not in ['outside','direct labels'] for z in indexes):


            oldpos=[]
            for z in indexes:
                ax=sheet.ax[z];p=ax.get_position();oldpos.append(p.frozen())
                dh=max(0,ax._top-18)
                ax.set_position([p.x0,p.y0,p.width,p.height+dh/sheet.h])
            if any(_occupied(sheet.ax[z],sheet.ax[z].get_legend().get_window_extent(rend),rend,u) for z in indexes):
                for z,p in zip(indexes,oldpos):sheet.ax[z].set_position(p)
    return locs

class Sheet:
    def __init__(self,id,rows=2,cols=2,h=178,topspace=24,left=43,right=10,bottom=32,width=W,gap=1):
        self.name='Figure_'+str(id)
        self.root=figroot()/self.name;self.root.mkdir(exist_ok=True,parents=True)
        self.source=self.root/'data';self.source.mkdir(exist_ok=True)
        self.prov=[];self.inputs=[];self.insights=[]
        self.rows=rows;self.cols=cols
        self.hh=h if isinstance(h,list) else [h]*rows
        self.w=width;self.h=sum(self.hh)+gap*(rows-1)
        self.f=plt.figure(figsize=(self.w/72,self.h/72))
        self.boxes=[];self.ax=[]
        for r in range(rows):
            for co in range(cols):
                j=co+cols*r
                at=lambda val:val[j] if isinstance(val,list)else val
                xx=self.w/cols*co;yy=sum(self.hh[:r])+gap*r
                le=at(left);ri=at(right);to=at(topspace);bt=at(bottom)
                ha=self.hh[r]-to-bt;wa=self.w/cols-le-ri
                a=self.f.add_axes([(xx+le)/self.w,1-(yy+to+ha)/self.h,wa/self.w,ha/self.h])
                a._width=wa;a._height=ha;a._top=to
                a.grid(axis='y',visible=True)
                a.tick_params(direction='out')
                self.ax.append(a)
                self.boxes.append([xx,yy,self.w/cols,self.hh[r]])
                self.f.text((xx+3.5)/self.w,1-(yy+10)/self.h,'('+chr(97+j)+')',ha='left',va='center',size=PANEL,weight='bold')
    def data(self,name,d,src,panels,cols=None):
        if cols:
            if isinstance(cols,str):cols=cols.split()
            d=d[cols]
        assert len(d)
        f=self.source/(name+'.csv')
        d.to_csv(f,index=False,float_format='%.17g',lineterminator='\n')
        for t in src.split():
            q=file(t)
            self.prov.append(dict(panels=panels,data=f.name,n=len(d),source=q.relative_to(HOME).as_posix(),source_sha=sha(q),data_sha=sha(f)))
        return d
    def take(self,tag,panels,name=None,cols=None,**sel):
        d=pick(table(tag),**sel)
        return self.data(name or tag.lstrip('@!').split('/')[-1],d,tag,panels,cols)
    def finish(self):

        legend_locations=place(self)
        self.f.canvas.draw()
        rend=self.f.canvas.get_renderer()
        unit=72/self.f.dpi
        critical=[];items=[];legenda=[]
        for a in self.ax:
            for item in a.get_children():
                if isinstance(item,Legend):legenda.extend(item.get_texts())
        bounds=[]
        for j,ax in enumerate(self.ax):
            box=ax.bbox
            artists=list(ax.lines)+list(ax.patches)+list(ax.collections)
            for i,art in enumerate(artists):
                if not art.get_visible():continue
                if hasattr(art,'get_paths'):
                    if hasattr(art,'get_segments'):parts=art.get_segments()
                    else:parts=[p.vertices for p in art.get_paths()]
                else:parts=[art.get_path().vertices]
                for arr in parts:
                    if not len(arr):continue
                    v=art.get_transform().transform(np.asarray(arr))
                    v=v[np.isfinite(v).all(axis=1)]
                    if not len(v):continue
                    dl,db=(v.min(axis=0)-box.min)*unit
                    dr,dt=(box.max-v.max(axis=0))*unit
                    if min(dl,db,dr,dt)<-.1:
                        bounds.append([chr(97+j),i,type(art).__name__,str(art.get_label()),*[round(float(g),2)for g in [dl,db,dr,dt]]])
        unseen=set()
        for ax in self.ax:
            for axis in [ax.xaxis,ax.yaxis]:
                lo,hi=sorted(axis.get_view_interval())
                for tck in axis.get_major_ticks()+axis.get_minor_ticks():
                    if tck.get_loc()<lo-1e-14 or tck.get_loc()>hi+1e-14:
                        unseen.update([tck.label1,tck.label2])
        for t in self.f.findobj(match=Text):
            if t in unseen:continue
            if not t.get_visible() or not t.get_text().strip():continue
            b=t.get_window_extent(rend).frozen()
            if b.width<1 or b.height<1:continue
            x0,y0,x1,y1=np.asarray(b.extents)*unit
            v=[t.get_text(),round(x0,3),round(self.h-y1,3),round(x1,3),round(self.h-y0,3),t.get_fontsize()]
            if x0<-.1 or x1>self.w+.1 or y0<-.1 or y1>self.h+.1:critical.append(['edge',v])
            for q in items:
                if min(q[3],v[3])-max(q[1],v[1])>.45 and min(q[4],v[4])-max(q[2],v[2])>.8:
                    critical.append(['overlap',q[0],v[0]])
            items.append(v)
        logs=HOME/'logs'/'layout';logs.mkdir(exist_ok=True)
        (logs/(self.name+'.json')).write_text(json.dumps(dict(points=[self.w,self.h],legend_locations=legend_locations,panels=self.boxes,issues=critical,range_review=bounds,text=items),ensure_ascii=False,indent=1)+'\n',encoding='utf8')

        self.f.savefig(self.root/(self.name+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'})
        self.f.savefig(self.root/(self.name+'.svg'),metadata={'Date':None,'Creator':'Matplotlib'})
        pd.DataFrame(self.prov).to_csv(self.root/'data_sources.csv',index=False,lineterminator='\n')
        if os.name=='nt' and os.environ.get('P21_EMF','1')!='0':
            from emf_backend import export
            export(self.f,self.root/(self.name+'.emf'))
        plt.close(self.f)
        print(self.name,len(items),'text boxes, check',critical[:7],flush=True)




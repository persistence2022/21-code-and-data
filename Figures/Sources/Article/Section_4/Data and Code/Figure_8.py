from pathlib import Path
import sys,shutil
from style import *
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

def get(sheet,panels,rel,name=None):
    src=here/((name or rel.split(':')[-1].split('/')[-1])+'.csv')
    df=pd.read_csv(src,dtype=str,keep_default_na=False)
    for k in df:
        try:df[k]=df[k].astype(float)
        except ValueError:pass
    target=sheet.source/((name or src.stem)+'.csv')
    shutil.copyfile(src,target)
    sheet.prov.append(dict(panels=panels,data=target.name,n=len(df),source=src.name,
               source_sha=sha(src),data_sha=sha(target)))
    return df

def outside(ax,nc=2,handles=None,dy=0.,**keywords):
    top(ax,nc,handles=handles,dy=dy,**keywords)
    if hasattr(ax,'_try_inset'):del ax._try_inset

def rowkey(ax,words,col=INK,dx=0,y=0):
    label(ax,.5+dx/ax._width,1.+(ax._top/2+y)/ax._height,words,col,align='center',s=9.55,relative=True)

def bounds(ax,xx,b,t,col,mark0='o',size=4,ls='-',filled=False,offset=.035):
    for x,l,h in zip(xx,b,t):
        ax.vlines(x,l,h,color=col,lw=1.32,zorder=3,linestyles=ls)
        for yy in [l,h]:ax.hlines(yy,x-offset,x+offset,color=col,lw=.96,zorder=4)
    if mark0:pts(ax,xx,(np.array(b)+np.array(t))/2,None,col,mark0,size,filled,z=5)

here=Path(__file__).resolve().parent.parent/'Figures'/'Figure_8'/'data'

def draw():
    s=Sheet(8,h=[177,180],topspace=27,left=[42,41,42,44],bottom=35,right=[13,14,13,15])
    a,b,c,d=s.ax
    root='geometry/locked/refined/'
    r=get(s,'a b',root+'sign_cases')
    f=get(s,'c',root+'admissible_examples')
    v=get(s,'c d',root+'reaction')

    u=r[r.signs.str.startswith('m')].sort_values('absolute_m')
    assert len(u)==16 and np.allclose(u.absolute_m,np.sort(r.absolute_m)[::2],atol=1.e-13)
    axes(a,'Reflected pair rank','Closure mismatch (m)',(.3,16.7),(-.23,5.0),[1,4,7,10,13,16],range(6))
    a.vlines(range(1,17),0,u.absolute_m,color=GREY,lw=1.05)
    pts(a,np.arange(2,17),u.absolute_m.iloc[1:],'Excluded',GREY,'o',4.0)
    pts(a,[1],[0.],'Closed',GRN,'D',5.0,True)
    dash(a,0,LIGHT);top(a)
    label(a,1.45,1.56,'Nearest gap',GREY,align='left')
    label(a,1.45,1.15,'0.3123 m',GREY,align='left',weight='bold')
    xx=np.linspace(0,55,400)
    for col,tag,lab,ls in [(ORG,'closure_radius_m','Closure','--'),(GRN,'geometric_radius_m','Geometry','-')]:
        radii=np.r_[0.,np.sort(r[tag].values)*1000.,55.]
        if len(radii)!=34:raise ValueError('Incomplete mask set')
        zz=np.unique(radii)
        yy=np.array([(r[tag].values*1000.<=t+1e-9).sum()for t in zz])
        b.step(zz,yy,where='post',label=lab,color=col,ls=ls,lw=1.28)
        i=np.argmin(r[tag].where(r.closed==0,np.inf).values)
        at=r[tag].iloc[i]*1000.
        pts(b,[at],[int((r[tag].values*1000.<=at+1e-9).sum())],None,col,'s'if col==GRN else 'o',4.4,col==GRN)
    axes(b,'Length error radius (mm)','Feasible sign patterns',(-.7,55.7),(-.6,34.),[0,10,20,30,40,50],[2,8,16,24,32])
    top(b)
    alt=f[f['first']==1].sort_values('station')
    assert len(alt)==8
    axes(c,'Distance from root (m)','Cable offset (m)',(-.9,62.5),(-.05,1.58),[0,10,20,30,40,50,60],[0,.3,.6,.9,1.2,1.5])
    curve(c,v.x_m,v.e_P_m,'Path P',SKY,'-','o',1,sz=4.4)
    curve(c,alt.x_m,alt.e_m,'First alternative',ORG,'--','D',1,sz=3.45,filled=True)
    top(c)
    h=v[(v.node>=1)&(v.node<=6)]
    axes(d,'Guide number','Half separation per tension',(.55,6.45),(-.014,.292),range(1,7),[0,.05,.1,.15,.2,.25])
    for offset,gap,lab,color,marker in [(-.095,h.signed_half_gap,'Signed transverse',GRN,'o'),(.095,abs(abs(h.fy_P)-abs(h.fy_Q))/2,'Absolute value',ORG,'s')]:
        d.vlines(h.node+offset,0,gap,color=color,lw=1.)
        pts(d,h.node+offset,gap,lab,color,marker,4.1,offset>0.)
    top(d)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

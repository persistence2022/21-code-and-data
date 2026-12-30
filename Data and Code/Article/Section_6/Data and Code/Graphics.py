from pathlib import Path
import sys,shutil
from style import *
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

def get(sheet,panels,rel,name=None):
    src=BASE.parent/'Figures'/sheet.name/'data'/(rel+'.csv')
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


loads=(100,500)
names=['n576_H8_load'+str(q) for q in (0,*loads)]
forces=['0','26.3894','131.9469']
def one(frame,**values):
    a=pick(frame,**values)
    if len(a)!=1:raise ValueError(values)
    return a.iloc[0]

def bracket(ax,x,lo,hi,c,m=None,filled=True,dx=.046):
    if hi<lo:raise ValueError((lo,hi))
    ax.vlines(x,lo,hi,lw=1.22,color=c,zorder=3)
    ax.hlines([lo,hi],x-dx,x+dx,lw=1.1,color=c,zorder=3)
    if m:pts(ax,[x],[(lo+hi)/2],None,c,m,4.3,filled)


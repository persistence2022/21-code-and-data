from pathlib import Path
import sys,shutil
from style import *
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

def get(sheet,panels,rel,name=None):
    src=here/(rel+'.csv')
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

here=Path(__file__).resolve().parent.parent/'Figures'/'Figure_10'/'data'

def draw():
    s=Sheet(10,h=[179,183],topspace=29,bottom=35,left=[45,45,45,46],right=[11,15,11,14])
    a,b,c,d=s.ax
    data=get(s,'a b c d','channels')
    z=data[data.owner==2]
    for i,ax in enumerate([a,b]):
        t=z[z.route==i]
        axes(ax,XOM,'Sector peak on '+('P','Q')[i]+' (μm/N)',(.736,1.284),(128.3,138.4),[.75,.9,1.,1.15,1.27],[129,131,133,135,137])
        for j,(lab,col,ls,m)in enumerate([('Collective',SKY,'-','o'),('Lower',GRN,'--','s'),('Upper',ORG,'-.','^')]):
            w=t[t.sector==j+1].sort_values('speed')
            curve(ax,w.speed,(w.low+w.high)/2,lab,col,ls,m,8,1.25,3.7,j==2)
        outside(ax,3,handlelength=1.5,columnspacing=.88)
    axes(c,XOM,'Upper − collective (μm/N)',(1.0215,1.0718),(-.88,.95),[1.02625,1.0425,1.050625,1.066875],[-.8,-.4,0,.4,.8],
         xlab=['1.02625','1.0425','1.050625','1.066875'])
    dash(c,0,GREY)

    for om in [1.0425,1.050625]:
        group=z[np.isclose(z.speed,om,rtol=0,atol=1.e-10)]
        q=group.set_index(['route','sector'])
        y=[(q.loc[(i,3)].low+q.loc[(i,3)].high-q.loc[(i,1)].low-q.loc[(i,1)].high)/2 for i in [0,1]]
        assert y[0]>0 and y[1]<0
        c.vlines(om,y[1],y[0],color=LIGHT,lw=1.05,zorder=2)
    for i,(col,lab,marker,filled)in enumerate([(SKY,'Path P','o',False),(VIO,'Path Q','D',True)]):
        t=z[(z.route==i)&(z.speed>1.02)&(z.speed<1.07)].sort_values('speed')
        groups=[t[t.sector==j].reset_index(drop=True)for j in [1,3]]
        xx=groups[0].speed
        low=groups[1].low-groups[0].high;upper=groups[1].high-groups[0].low
        pts(c,xx,(low+upper)/2,lab,col,marker,4.6,filled)
        c.vlines(xx,low,upper,color=col,lw=.9)
    top(c)

    axes(d,XOM,'Worst sector gain (μm/N)',(.736,1.284),(133.72,137.92),[.75,.90,1.,1.15,1.27],[134,135,136,137])
    for i,(col,lab,marker,ls)in enumerate([(SKY,'Path P','o','-'),(VIO,'Path Q','D','--')]):
        t=z[z.route==i].groupby('speed',sort=True)[['low','high']].max().reset_index()
        curve(d,t.speed,(t.low+t.high)/2,lab,col,ls,marker,(3 if i else 0,6),1.27,3.9,i==1)
    top(d)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

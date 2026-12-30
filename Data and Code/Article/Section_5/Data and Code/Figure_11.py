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

here=Path(__file__).resolve().parent.parent/'Figures'/'Figure_11'/'data'

def draw():
    s=Sheet(11,rows=3,h=[164,153,169],topspace=[20,20,18,18,25,25],bottom=[34,34,34,34,35,35],left=[46,46,47,48,46,48],right=[12,15,12,15,12,15])
    a,b,c,d,e,f=s.ax
    v=get(s,'a b','port_sweep')
    u=get(s,'c d','port_witness')
    for i,ax in enumerate([a,b]):
        t=v[v.target==i]
        axes(ax,XFR,'Gain contribution (μm/N)',(4.97,9.03),(-5.55,5.85),range(5,10),[-5,-2.5,0,2.5,5])
        dash(ax,0,LIGHT);mark(ax,float(t[t.witness==1].omega.iloc[0]),GREY)
        for k,lab,col,ls,ms in [('A_um_N','Self',VIO,'--','s'),('C_um_N','Cross',GRN,'-.','^'),('delta_um_N','Sum',INK,'-','o')]:
            curve(ax,t.omega,t[k],lab,col,ls,ms,17,1.2,3.65,k.startswith('d'))
        top(ax,3,handlelength=1.65,columnspacing=1.0)
        label(ax,.035,.892,['Upper','Collective'][i],INK,relative=True)
        label(ax,.035,.793,['1.27 rad/s','0.75 rad/s'][i],INK,relative=True)
    for i,ax in enumerate([c,d]):
        r=u[u.target==i].iloc[0]
        lims=((-0.75,1.48) if i==0 else(-.111,.012))
        axes(ax,'Contribution at '+format(r.omega,'.4f')+' rad/s','Signed change (μm/N)',(-.52,2.55),lims,
              [0,1,2],[-.5,0.,.5,1.]if i==0 else[-.10,-.08,-.06,-.04,-.02,0.],['Self','Cross','Sum'])
        dash(ax,0,GREY)
        for j,(key,col)in enumerate([('A',VIO),('C',GRN),('delta',INK)]):
            v0=r[key+'_um_N']
            ax.bar(j,v0,width=.49,color=face(col,[.53,.09,.77][j]),edgecolor=col,lw=.88,zorder=2)
            label(ax,j,v0+(.121 if i==0 else .0078)*np.sign(v0),format(v0,'+.4f').replace('-','−'),col,'center',s=9.25)

    checks=get(s,'e f','contrast_check')
    assert len(checks)==32
    axes(e,XOM,'Gap difference (μm/N)',(-.51,1.51),(-.155,.687),[0,1],[-.1,0,.2,.4,.6],['1.0425','1.050625'])
    dash(e,0,GREY)
    for j,(key,lab,col,m) in enumerate([('self_contrast','Self',VIO,'s'),('cross_contrast','Cross',GRN,'^'),('net_fixed','Sum',INK,'o')]):
        low=checks.groupby('Omega',sort=True)[key].min().to_numpy()
        high=checks.groupby('Omega',sort=True)[key].max().to_numpy()
        x=np.array([0,1])+.239*(j-1)
        e.bar(x,(low+high)/2,width=.183,label=lab,color=face(col,[.53,.09,.77][j]),edgecolor=col,lw=.88,zorder=2)
        bounds(e,x,low,high,col,None,offset=.05)
    outside(e,3,handlelength=1.38,columnspacing=1.15)
    axes(f,'Carrier sources','Peak correction (nm/N)',(-.43,3.43),(-3.48,3.48),range(4),[-3,-2,-1,0,1,2,3],['PP','PQ','QP','QQ'])
    dash(f,0,GREY)
    groups=['PP','PQ','QP','QQ']
    for j,(om,col,mark0) in enumerate([(1.0425,SKY,'o'),(1.050625,ORG,'s')]):
        q=checks[checks.Omega==om].copy()
        q['pair']=q.upper_reference+q.collective_reference
        lo=q.groupby('pair').frequency_adjustment_lower.min().loc[groups].to_numpy()*1000
        hi=q.groupby('pair').frequency_adjustment_upper.max().loc[groups].to_numpy()*1000
        x=np.arange(4)+(2*j-1)*.101
        bounds(f,x,lo,hi,col,None,offset=.066)
        pts(f,x,(lo+hi)/2,str(om)+' rad/s',col,mark0,3.85,j==1)
    outside(f,2,handlelength=1.1,columnspacing=1.15)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

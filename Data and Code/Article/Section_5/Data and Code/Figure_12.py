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

here=Path(__file__).resolve().parent.parent/'Figures'/'Figure_12'/'data'

def draw():
    s=Sheet(12,rows=3,h=[165,175,161],topspace=[22,20,23,23,27,27],left=[44,43,58,66,42,45],right=[12,14,10,14,11,15],bottom=[34,34,36,36,34,34])
    a,b,c,d,e,f=s.ax
    order=['G0T0','G1T0','G0T1','G1T1'];labs=['Neither','Gravity','Tower','Both']
    cols=[GREY,ORG,VIO,GRN]
    r=get(s,'a b','cells').set_index('case').loc[order]
    axes(a,'Retained terms',YSK,(-.48,3.48),(512,580),range(4),[520,535,550,565,580],labs)
    dash(a,r.iloc[-1].k_kNm,LIGHT)
    for n,((_,v),lab,col,m)in enumerate(zip(r.iterrows(),labs,cols,['o','s','D','^'])):
        pts(a,[n],[v.k_kNm],None,col,m,5.15,n in (1,3))
        dy=6.8
        label(a,n,v.k_kNm+dy,format(v.k_kNm,'.6f'),INK,'center',s=9.05)
        label(a,n,v.k_kNm-dy,format(v.d_kNsm,'.6f'),GREY,'center',s=9.05)
    rowkey(a,'Damping below symbols (kN s/m)')
    axes(b,'Retained terms','Minimax excess (%)',(-.48,3.48),(.083,.236),range(4),[.1,.13,.16,.19,.22],labs)
    dash(b,.1,GREY)
    label(b,.02,.106,'0.1%',GREY)
    for k,(lo,up,col)in enumerate(zip(r.lower_pct,r.upper_pct,cols)):
        bounds(b,[k],[lo],[up],col,None,offset=.135)
    M=get(s,'c','matrix')
    z=M.pivot(index='target',columns='source',values='high_pct').loc[order,order].to_numpy()
    axes(c,'Design model','Receiving model',(-.5,3.5),(3.5,-.5),range(4),range(4),labs,labs)
    c.grid(False)
    for j in range(4):
        for k in range(4):
            v=z[j,k]
            hue=face('#005681',.14+.18*v)
            c.add_patch(Rectangle((k-.5,j-.5),1.,1.,facecolor=hue,edgecolor=WHITE,lw=1.1,zorder=1))
            label(c,k,j,format(np.ceil(v*1.e4)/1.e4,'.4f'),ink_for(hue),'center',s=9.4,weight='bold'if j==k else'normal')
    rowkey(c,'Transferred excess upper bound (%)')
    g=get(s,'d','effects')
    effects=g[g.setting=='retuned']
    names=['G only','G with T','T only','T with G','Interaction']
    axes(d,'Loss change (percentage points)','',(-.081,.021),(4.5,-.55),[-.08,-.06,-.04,-.02,0.,.02],range(5),ylab=names)
    mark(d,0.,GREY)
    for j,er in enumerate(effects.itertuples(index=False)):
        col=[ORG,ORG,VIO,VIO,INK][j]
        d.hlines(j,er.lower_pp,er.upper_pp,color=col,lw=1.45,zorder=4)
        for x in (er.lower_pp,er.upper_pp):d.vlines(x,j-.105,j+.105,color=col,lw=1.)

    controls=get(s,'e','controls')
    pair=controls[controls.test=='exchange']
    axes(e,'Coefficients updated','Transferred excess (%)',(-.48,3.48),(-.3,5.36),range(4),[0,1,2,3,4,5],['None','Spring','Damper','Both'])
    dash(e,.1,GREY)
    for j,(start,end,col,m,lab) in enumerate([('G1T0','G1T1',GRN,'o','Fixed to moving'),('G1T1','G1T0',VIO,'D','Moving to fixed')]):
        q=pair[pair.target==end].set_index(['k_source','d_source'])
        idx=[(start,start),(end,start),(start,end),(end,end)]
        low=q.loc[idx].lower_pct.to_numpy();high=q.loc[idx].upper_pct.to_numpy()
        x=np.arange(4)+(2*j-1)*.105
        bounds(e,x,low,high,col,None,offset=.053)
        pts(e,x,(low+high)/2,lab,col,m,4.9,j==1)
    outside(e,2,handlelength=1.14,columnspacing=1.)
    preload=get(s,'f','preload')
    z=preload[preload['div']==12].sort_values('tension_N')
    axes(f,'Initial tension (kN)','Worst excess (%)',(-.46,2.46),(.057,.683),range(3),[.1,.2,.3,.4,.5,.6],['0']+[format(v/1000,'.4f')for v in z.tension_N])
    dash(f,.1,GREY)
    for j,(key,lab,col,m,field)in enumerate([('preset','Retained',ORG,'D','fixed_'),('joint','Retuned',GRN,'s','')]):
        low=np.r_[r.loc['G1T1',field+'lower_pct'],z[key+'_low_pct'].to_numpy()]
        high=np.r_[r.loc['G1T1',field+'upper_pct'],z[key+'_high_pct'].to_numpy()]
        x=np.arange(3)+(2*j-1)*.076
        bounds(f,x,low,high,col,None,offset=.046)
        pts(f,x,(low+high)/2,lab,col,m,4.54,j==1)
    top(f,2,handlelength=1.,columnspacing=1.08)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

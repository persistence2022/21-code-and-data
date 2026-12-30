from pathlib import Path
import sys
from style import *
RUN=BASE.parent/'Figures'/'Figure_5'/'data'

cases=['apex','stations','turn']
names=['Apex','Stations','Late turn']
modes=[('reported','Reported',GREY,'D'),('common','One load',GRN,'o'),('separate','Two loads',ORG,'s')]
def read(f,stage,kind,case,what,panels,tight=True):
    plate='_'.join([stage,kind,case,what])
    if tight and (RUN/(plate+'_tight.csv')).exists():plate+='_tight'
    path=RUN/(plate+'.csv')
    df=pd.read_csv(path,dtype=str)
    for col in df:
        try:df[col]=df[col].astype(float)
        except ValueError:pass
    target=f.source/(plate+'.csv')

    import shutil
    shutil.copyfile(path,target)
    if any(r['data']==target.name for r in f.prov):return df
    f.prov.append(dict(panels=panels,data=target.name,n=len(df),source=path.relative_to(RUN).as_posix(),
             source_sha=sha(path),data_sha=sha(target)))
    return df

def bound(ax,x,lo,hi,col,m):
    assert hi>=lo
    ax.errorbar(x,.5*(hi+lo),yerr=.5*(hi-lo),ls='none',fmt=m,ms=4.25,
            mec=col,color=col,mfc=WHITE,elinewidth=1.12,capsize=2.9,mew=1.,zorder=5)
def shared(z):
    q=pick(z,owner=2).iloc[0]
    return 100*(q.lower-1),100*(q.upper-1)
def decor(ax,bottom,title,limit,ticks=None):
    axes(ax,bottom,title,(-.44,2.44),limit,range(3),ticks,names)
def legends(ax,solid=True,lines=False):
    top(ax,3,[key(t,c,('-.','-','--')[i] if lines else'none',m,solid)for i,(_,t,c,m)in enumerate(modes)],
        dx=-2,columnspacing=1.04,handlelength=1.66 if lines else .92)
def polygon(kind):


    v=1 if kind=='reported'else 2
    xy=[(-v,-v),(v,-v),(v,v),(-v,v)]
    if kind=='common':xy=[(-2,-2),(0,-2),(2,0),(2,2),(0,2),(-2,0)]
    return np.array(xy+[xy[0]],float).T

def draw():
    f=Sheet(5,h=[191,183],topspace=[25,25,25,25],bottom=[34,34,34,34],
        left=[78,42,44,71],right=[W/2-78-132,11,11,12])
    a,b,c,d=f.ax
    for i in (2,1,0):
        kind,txt,col,m=modes[i]
        x,y=polygon(kind)
        a.fill(x,y,fc=[PALE,MINT,WARM][i],ec='none',zorder=1+(2-i)*.1)
        curve(a,x,y,None,col,['-.','-','--'][i],lw=(1.36 if i==1 else 1.1),z=4 if i==2 else 3)

        pairs=[]
        for j,case in enumerate(cases):
            p=read(f,'primary',kind,case,'contact','a b').iloc[0]
            x0=np.log(p.alt_aa/p.guided_aa)/p.log_radius
            y0=np.log(p.alt_ta/p.guided_ta)/p.log_radius
            pairs.append([x0,y0])
            pts(b,j+(i-1)*.208,p.critical_pct,None,col,m,4.7,True)
            r=read(f,'primary',kind,case,'optimum','c d'if kind=='common'and j==1 else'c')
            bound(c,j+(i-1)*.208,*shared(r),col,m)
        assert np.allclose(pairs,[(1,-1),(0,-2),(2,-2)][i],atol=3.e-8,rtol=0.)
        pts(a,*np.array(pairs).T,None,col,m,5.,True,6)
    axes(a,'Scaled log self ratio','Scaled log cross ratio',(-2.34,2.34),(-2.34,2.34),range(-2,3),range(-2,3))
    legends(a,True,True)
    decor(b,'Guide layout','First contact error (%)',(-.06,3.81),np.arange(0,3.61,.6))
    legends(b)
    tens(c);dash(c,.1)
    decor(c,'Guide layout','Minimax loss (%)',(.014,3.0))
    legends(c,False)
    rows=[('primary',False),('primary',True),('refined',False),('refined',True)]
    for j,(stage,tight) in enumerate(rows):
        lo,hi=shared(read(f,stage,'common','stations','optimum','d',tight))
        col=GRN if tight else GREY
        d.errorbar(.5*(lo+hi),j,xerr=.5*(hi-lo),fmt='none',ecolor=col,capsize=3.4,elinewidth=1.7,mew=1.1)
    mark(d,.1)
    axes(d,'Minimax loss (%)','',(.09942,.10545),(3.49,-.49),[.100,.101,.102,.103,.104,.105],
            [.5,2.5],None,['384 elements','576 elements'])
    d.grid(False);d.axhline(1.5,color=ICE,lw=.65)
    d.xaxis.set_major_formatter(ticker.FormatStrFormatter('%.3f'))
    top(d,2,[key('Initial (upper)',GREY,'-'),key('Tight (lower)',GRN,'-')],columnspacing=1.1)
    f.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

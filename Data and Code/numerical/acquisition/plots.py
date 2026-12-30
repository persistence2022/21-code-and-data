from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'plots'))
from style import *

cases=['apex','stations','turn']
names=['Apex','Stations','Late turn']
modes=[('reported','Reported',GREY,'D'),('common','One load',GRN,'o'),('separate','Two loads',ORG,'s')]
def read(f,stage,kind,case,what,panels,tight=True):
    path=Path(stage)/kind/case/(what+'.csv')
    use=tight and (RUN/'precision_results'/path).is_file()
    folder='precision_results'if use else'acquisition_results'
    path=RUN/folder/path
    df=pd.read_csv(path,dtype=str)
    for col in df:
        try:df[col]=df[col].astype(float)
        except ValueError:pass
    plate='_'.join([stage,kind,case,what])+('_tight'if use else'')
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

def fig18():
    f=Sheet(18,h=[191,183],topspace=[25,25,25,25],bottom=[34,34,34,34],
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
    top(d,2,[key('Initial',GREY,'-'),key('Tight',GRN,'-')],columnspacing=1.1)
    f.finish()

def figS26():
    f=Sheet('S26',h=[180,181],left=[46,44,46,44],right=11,topspace=25,bottom=33)
    a,b,c,d=f.ax
    tens(c);tens(d)
    dash(c,.1);dash(d,.1)
    for i,(kind,txt,col,m)in enumerate(modes):
        for j,case in enumerate(cases):
            x=j+(i-1)*.208
            z=read(f,'primary',kind,case,'optimum','a b')
            for ax,v in [(a,'k_kNm'),(b,'d_kNsm')]:
                diff=pick(z,owner=1).iloc[0][v]-pick(z,owner=0).iloc[0][v]
                pts(ax,x,diff,None,col,m,4.72,True)
            tr=read(f,'primary',kind,case,'transfer','c d')
            for owner,ax in enumerate((c,d)):
                p=pick(tr,method=0,owner=owner,receiver=1-owner).iloc[0]
                bound(ax,x,p.loss_low_pct,p.loss_high_pct,col,m)
    decor(a,'Guide layout','Stiffness shift (kN/m)',(-1.,55.),np.arange(0,51,10))
    decor(b,'Guide layout','Damping shift (kN s/m)',(-.2,8.45),np.arange(0,9,2))
    legends(a);legends(b)
    for ax,y in [(c,'Loss on straight route (%)'),(d,'Loss on guided route (%)')]:
        decor(ax,'Guide layout',y,(.033,6.1));legends(ax,False)
    f.finish()

if __name__=='__main__':
    RUN=Path(sys.argv[1]).resolve()if len(sys.argv)>1 else BASE
    setup(RUN)
    nameset={'18':fig18,'S26':figS26}
    for fig in (sys.argv[2:] or nameset):nameset[fig]()


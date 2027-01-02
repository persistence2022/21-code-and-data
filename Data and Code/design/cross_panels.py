from pathlib import Path
import csv,hashlib,shutil,sys
from operating_figures import *

plots={'S78':[('abcd','cross_loaded/results/summary.csv')],
       'S79':[('ab','blade_errors/results/cyclic.csv'),('c','blade_errors/results/tower.csv'),('d','blade_errors/results/corners.csv')]}
def source(k,j):
    p=C/plots[k][j][1]
    return frame(p.parent,p.stem)

def record(folder,seq):
    data=[]
    for part,rel in plots[seq]:
        path=C/rel
        dest=folder/'data'/path.name
        shutil.copyfile(path,dest)
        with path.open(encoding='utf-8-sig',newline='')as fp:
            n=sum(1 for r in csv.DictReader(fp))
        digest=hashlib.sha256(dest.read_bytes()).hexdigest()
        data.append(dict(panels=part,data=path.name,source=rel,n=n,data_sha=digest,source_sha=digest))
    with (folder/'data_sources.csv').open('w',encoding='utf-8-sig',newline='') as fp:
        w=csv.DictWriter(fp,fieldnames=list(data[0]));w.writeheader();w.writerows(data)

def policy():
    s=Sheet('S78',h=178,left=[47,44,47,44],right=[14]*4,bottom=33,topspace=25)
    a,b,c,d=s.ax
    r=source('S78',0)
    labels=['576','768 fixed','768 refit']
    pts0=np.arange(3)
    data=r[r.family=='sector'].set_index('case').loc[['base','fixed','refit']]
    for j,(var,lab,col,m) in enumerate([('path_only','Path',VIO,'D'),('inertance_only','Inertance',ORG,'^'),('policy_high','Both',GRN,'s')]):
        xx=pts0+(j-1)*.21
        y=data[var].to_numpy()
        a.vlines(xx,1000,y,color=col,lw=1.5)
        arrow(a,xx,y,m,col,lab,5,j==2)
    dash(a,1000)
    axes(a,'Elements and geometry','Peak excess (ppm)',(-.47,2.47),(850,1200),pts0,[900,1000,1100,1200],labels)
    header(a,3,width=.8)
    t=np.linspace(0,59,130)
    for j,(row,lab,col,m,ls) in enumerate(zip(data.itertuples(),labels,[SKY,ORG,GRN],['o','^','s'],['-','--',':'])):
        z=np.sort(np.append(t,float(row.margin_ppm)))
        y=(1e6+float(row.policy_high))*(1+z*1.e-6)/(1-z*1.e-6)-1e6
        b.plot(z,y,label=lab,color=col,marker=m,ms=4.6,ls=ls,lw=1.3,mfc='white',markevery=[16+28*j,102+8*j])
    dash(b,1000)
    mark(b,50,INK)
    axes(b,'Uniform gain error (ppm)','Joint upper bound (ppm)',(-1,61),(880,1022),[0,10,20,30,40,50,60],[900,950,1000])
    header(b,3,dx=6,width=.7)
    for ax,kind,ref,lim,ticks in [(c,'sector',624.4,(-7,58),[0,15,30,45]),(d,'combined',374.6,(73,120),[80,90,100,110,120])]:
        t=r[r.family==kind].set_index('case').loc[['base','fixed','refit']]
        for j,(k,lab,m,col) in enumerate([('coarse','Bandwise','o',SKY),('fine','Local','s',GRN)]):
            lo=1000*(t[k+'_low'].to_numpy()-ref)
            hi=1000*(t[k+'_high'].to_numpy()-ref)
            x=pts0+.22*(j-.5)
            ax.vlines(x,lo,hi,lw=1.5,color=col)
            ax.hlines(hi,x-.055,x+.055,lw=1.1,color=col)
            arrow(ax,x,lo,m,col,lab,5,j==1)
        if kind=='sector':dash(ax,0,ORG)
        axes(ax,'Elements and geometry','Limit minus '+str(ref)+' N (mN)',(-.48,2.48),lim,pts0,ticks,labels)
        header(ax)
    put(s)

def dispersion():
    s=Sheet('S79',h=178,left=[44,39,44,39],right=[13,12,13,12],bottom=33,topspace=25)
    a,b,c,d=s.ax
    data=source('S79',0)
    base=data[(data.mesh=='baseline')&(data['index']<64)].sort_values('force1_N')
    for kind,lab,col,m in [('split','Unequal',SKY,'o'),('common','Common',ORG,'D')]:
        use=(base.profile==kind).to_numpy()
        arrow(a,np.arange(1,65)[use],base.force1_N.to_numpy()[use]-18000,m,col,lab,2.05 if kind=='split' else 3.05,kind=='common')
    axes(a,'Rank by force','Force above budget (N)',(-1,66),(-37,6),[1,16,32,48,64],[-30,-20,-10,0])
    dash(a);header(a)
    ids=[0,2,3,19];z=np.arange(4)
    xl=['All low','D2','D2+D3','D2+D3+K2']
    for j,(mesh,lab,col,m)in enumerate([('baseline','576',SKY,'o'),('fixed','768 fixed',ORG,'^'),('refit','768 refit',GRN,'s')]):
        r=data[data.mesh==mesh].set_index('index').loc[ids]
        arrow(b,z+.15*(j-1),r.force1_N.to_numpy()-18000,m,col,lab,4.7,j==2)
    axes(b,'Errors at upper endpoint','Force above budget (N)',(-.48,3.59),(-2,3.2),z,[-2,-1,0,1,2,3],xl)
    dash(b);header(b,3,dx=6,width=.7)
    r=source('S79',1)
    for j,(mov,lab,col,m)in enumerate([(1,'Moving tower',SKY,'o'),(0,'Fixed tower',GREY,'D')]):
        q=r[(r.H==8)&(r.moving_tower==mov)].set_index('index').loc[ids].force_N.to_numpy()
        c.bar(z+(j-.5)*.31,q-q[0],width=.28,fc=face(col,.26),ec=col,lw=.8)
        arrow(c,z+(j-.5)*.31,q-q[0],m,col,lab,4.6,not j)
    axes(c,'Errors at upper endpoint','Force change (N)',(-.48,3.59),(-.4,4.5),z,[0,1,2,3,4],xl)
    header(c)
    g=source('S79',2)
    seq=['tip_C','tip_U','elastic_sector','elastic_combined','stroke_sector','stroke_combined']
    for j,(kind,col,m,lab) in enumerate([('common',ORG,'D','Common'),('split',SKY,'o','Unequal')]):
        yy=g[g.design==kind].groupby('probe')['separation_ppm'].max().loc[seq].to_numpy()
        xx=np.arange(6)+(j-.5)*.23
        d.vlines(xx,0,yy,lw=1.3,color=col)
        arrow(d,xx,yy,m,col,lab,4.7,not j)
    axes(d,'Probe','Tip gain gap (ppm)',(-.42,5.42),(-3,44),np.arange(6),[0,10,20,30,40],['TC','TU','FC','FM','XC','XM'])
    header(d)
    put(s)
if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    if out.is_relative_to(C):raise ValueError('Select a separate output folder')
    setup(out)
    for code in sys.argv[2:] or plots:
        {'S78':policy,'S79':dispersion}[code]()
        record(out/('Figure_'+code),code)



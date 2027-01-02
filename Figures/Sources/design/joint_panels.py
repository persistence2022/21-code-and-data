from pathlib import Path
import csv,hashlib,shutil,sys
from operating_figures import *

plots={'S76': [('abd','fine_grid/results/summary.csv'),('c','fine_grid/results/cuts.csv'),('d','design/results/distance_information.csv')],
       'S77': [('a','loaded_tuning/gain_error.csv'),('b','loaded_tuning/commands.csv'),('c','loaded_demand/results/nominal_comparison.csv'),('d','loaded_demand/results/limits.csv')]}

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

def fine():
    s=Sheet('S76',h=177,left=[46,46,47,44],topspace=25,right=[16,16,16,16],bottom=32)
    a,b,c,d=s.ax
    raw=source('S76',0)
    for ax,policy in [(a,'fixed'),(b,'joint')]:
        subset=raw[(raw.policy==policy)&(raw.b==53)]
        for cal,lab,col,marker,ls,dx in [('nodal','Nodal',SKY,'o','-',-13),('curvature','Curvature',VIO,'D','--',13)]:
            r=subset[subset.calibration==cal].sort_values('n')
            assert len(r)==8
            lo=r.lower_at_policy.to_numpy()-1000.
            hi=r.upper_ppm.to_numpy()-1000.
            x=r.n.to_numpy()+dx
            ax.plot(x,.5*(hi+lo),lw=1.2,ls=ls,c=col,marker=marker,ms=4.2,mfc='white',label=lab)
            ax.vlines(x,lo,hi,color=col,lw=1.3)
        dash(ax,0,ORG)
        axes(ax,'Elements per blade','Excess above target (ppm)',(475,2400),(-1.95,.38),[576,960,1440,1728,2016,2304],[-1.5,-1,-.5,0])
        header(ax)
    p=source('S76',1)
    q=p[(p['b']==54)&(p.reading==46)&(p.path=='P')].sort_values('dm')
    assert len(q)==2
    for i,(e,lab,col,mark0) in enumerate(zip(q.dm,['Collective','Upper'],[SKY,ORG],['o','^'])):
        c.plot([e,46],[i,i],lw=1.7,color=col)
        arrow(c,e,i,mark0,col,lab,ms=6,fill=i==1,z=4)
        arrow(c,46,i,'|',INK,ms=9)
    c.axvline(46,color=GREY,lw=1.,ls=(0,(3,2)))
    axes(c,'Inertance deviation (ppm)','Elements per blade',(-26,117),(-.62,1.62),[-8,19,46,73,100],[0,1],ylab=['576','2304'])
    header(c)
    ref=source('S76',2)
    ep=np.arange(0,56,.25)
    t=(1e6+ep)/(1e6-ep)
    z=float(raw[(raw.policy=='joint')&(raw.b==25)].upper_ppm.max())
    for val,key0,ls,col,up in [(z,'Both','-',GRN,True),(float(ref[(ref.policy=='shared')&(ref.b==0)&(ref.grids==2)].iloc[0].lower_ppm),'Inertance','--',ORG,False),(float(ref[(ref.policy=='identified')&(ref.b==100)&(ref.grids==2)].iloc[0].lower_ppm),'Path','-.',VIO,False)]:
        y=(1.e6+val)*(t if up else 1/t)-1.e6
        d.plot(ep,y,label=key0,ls=ls,color=col,lw=1.4)
        arrow(d,50,y[200],'o',col,ms=4.0)
    dash(d,1000,INK)
    axes(d,'Uniform gain error (ppm)','Peak excess (ppm)',(-2,58),(870,1195),[0,10,20,30,40,50],[900,1000,1100])
    header(d,3,width=.98)
    put(s)

def tension():
    s=Sheet('S77',h=182,left=[46,54,44,47],topspace=25,right=[17,14,15,16],bottom=34)
    a,b,c,d=s.ax
    v=source('S77',0)
    q=np.arange(4)
    for j,(epsilon,label0,col,mark0) in enumerate([(0,'Nominal model',SKY,'o'),(50,'50 ppm error',ORG,'D')]):
        y=v[v.error_ppm==epsilon].set_index('data').loc[['no_information','path_only','inertance_only','both']].excess_ppm.values
        a.bar(q+(j-.5)*.34,y-1000,width=.30,bottom=1000,fc=face(col,.26),ec=col,lw=.85)
        arrow(a,q+(j-.5)*.34,y,mark0,col,label0,ms=4.6,fill=j==1)
    axes(a,'Available information','Peak excess bound (ppm)',(-.51,3.51),(835,1520),q,[900,1000,1200,1400],['None','Path','Inertance','Both'])
    dash(a,1000,INK)
    header(a)
    r=source('S77',1)
    for z,co,m,ls in [('P',SKY,'o','-'),('Q',VIO,'D','--')]:
        g=r[r.path==z].sort_values('c')
        b.plot(g.k,g.d,color=co,label='Path '+z,marker=m,ls=ls,ms=5.5,lw=1.5,mfc='white')
    axes(b,'Stiffness (kN/m)','Damping (kN s/m)',(562,566.45),(114.78,115.16),[562,563,564,565,566],[114.8,114.9,115,115.1])
    header(b)
    w=source('S77',2)
    for j,(fam,col,mark0,lab) in enumerate([('sector',INK,'o','Cyclic'),('combined',GRN,'s','Free')]):
        r=w[w.family==fam].set_index('rule').loc[['common_centre_P','stiffness_only_P','damping_only_P','split_centre']]
        y=1000*mid(r,'stroke_margin')
        c.bar(q+(j-.5)*.34,y,width=.30,fc=face(col,.23),ec=col,lw=.85)
        arrow(c,q+(j-.5)*.34,y,mark0,col,lab,ms=4.6,fill=j==1)
    axes(c,'Parameters changed on Q','Travel gap (nm/N)',(-.51,3.51),(-11,34),q,[-10,0,10,20,30],['None','Stiffness','Damping','Both'])
    dash(c,0,INK)
    header(c)
    r=source('S77',3)
    for j,(fam,col,mark0,lab) in enumerate([('sector',INK,'o','Cyclic'),('combined',GRN,'s','Free')]):
        item=r[(r.path=='both')&(r.family==fam)].iloc[0]
        xx=np.unique(np.r_[np.linspace(3.55,4.20,80),item.elastic_upper/item.stroke_upper,3.89])
        yy=np.minimum(xx/item.elastic_upper,1/item.stroke_upper)*5000
        d.plot(xx,yy,color=col,ls='-' if not j else '--',lw=1.45,marker=mark0,ms=4.8,mfc='white',label=lab,markevery=[int(np.argmax(yy))])
    d.axvline(3.89,color=GREY,ls=(0,(3,2)),lw=.94)
    axes(d,'Allowance ratio (MN/m)','Admissible input (N)',(3.53,4.22),(330,726),[3.6,3.75,3.89,4.05,4.2],[350,450,550,650])
    header(d)
    put(s)
if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    if out.is_relative_to(C):raise ValueError('Select a separate output folder')
    setup(out)
    for code in sys.argv[2:] or plots:
        {'S76':fine,'S77':tension}[code]()
        record(out/('Figure_'+code),code)


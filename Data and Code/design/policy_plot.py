from pathlib import Path
import csv,sys,hashlib,shutil
from operating_figures import *

PLOTS={'S73':(('policy_ends','a'),('distance_channels','bc'),('distance_interior','c'),('control_slopes','d')),
       'S74':(('distance_information','ab'),('distance_outcomes','d'),('policy_boxes','c'),('transfer_boxes','c')),
       'S75':(('speed_channels','ac'),('speed_vertices','b'),('policy_ends','b'),('distance_information','d'))}
STATES=(('shared','Unknown path',ORG,'^','--'),('identified','Known path',GRN,'o','-'))
ER='Reading error bound (ppm)'
EV='Peak excess (ppm)'

def verification(source):
    s=Sheet('S73',h=172,topspace=23,left=[43,39,45,47],right=[13,12,15,14],bottom=32)
    a,b,c,d=s.ax
    grid=frame(source,'policy_ends')
    q=grid[(grid.b==25)&(grid.policy=='identified')&(grid.path=='P')]
    limit=grid.c.max()
    radius=q.b.min()
    span=q.c.max()
    assert limit==span+radius and span==-q.c.min()
    x=np.array([-limit-radius,-span,span,limit+radius])
    lo,hi=np.maximum(x-radius,-limit),np.minimum(x+radius,limit)
    centre=np.clip(x,-span,span)
    a.fill_between(x,lo,hi,facecolor=face(SKY,.19),edgecolor=SKY,lw=.78,label='Admissible errors')
    a.plot(x,centre,color=ORG,lw=1.62,label='Policy centre')
    arrow(a,[-span,span],[-span,span],'o',ORG,ms=4.5)
    axes(a,'Reported deviation (ppm)','True deviation (ppm)',(-133,133),(-113,113),[-125,-75,0,75,125],[-100,-50,0,50,100])
    header(a)
    ch=frame(source,'distance_channels')
    ch=ch[ch.family=='policy']
    assert len(ch)==720
    ids=np.arange(1,len(ch)+1)
    for field,t,col,ls in [('uniform_ratio','Uniform',GREY,'--'),('weighted_ratio','By distance',GRN,'-')]:
        y=np.sort(ch[field].values)
        b.plot(ids,y,color=col,ls=ls,lw=1.45,label=t)
    b.set_yscale('log')
    b.yaxis.set_minor_locator(ticker.NullLocator())
    dash(b,1,ORG,(0,(3,2)),1.)
    axes(b,'Channel rank','Separation ratio',(-6,732),(.38,22),[1,180,360,540,720],[.5,1,2,5,10,20],ylab=['0.5','1','2','5','10','20'])
    header(b)
    cases=frame(source,'distance_interior')
    pairs=cases.merge(ch[['policy','b','path','n','Omega','sector','uniform_ratio']],how='inner',
           on=['policy','b','path','n','Omega','sector'],validate='one_to_one')
    assert len(pairs)==100 and pairs.uniform_ratio.max()<1
    for i,(f,lab,co,mr)in enumerate([('C','Collective',SKY,'o'),('L','Lower',GRN,'s'),('U','Upper',ORG,'^')]):
        m=pairs[pairs.sector==f]
        arrow(c,m.uniform_ratio,100*m.fraction,mr,co,lab,ms=4.1,fill=i==2,z=3-i*.2)
    axes(c,'Uniform separation ratio','Error / bound (%)',(.455,1.034),(.007,.0375),[.5,.6,.7,.8,.9,1.],[.01,.02,.03])
    header(c,3,width=.98)
    slopes=frame(source,'control_slopes')
    handles=[]
    for k,t,co,m,ls in STATES:
        q=slopes[slopes.policy==k].sort_values('b')
        r=q[q.b.isin([10.,25.,50.,75.])]
        d.plot(q.b,q.slope,color=co,ls=ls,lw=1.28)
        arrow(d,r.b,r.rebalanced.map(float),m,co)
        handles.append(key(t,co,ls,m))
    axes(d,ER,'Local slope (ppm/ppm)',(-4,104),(3.6454,3.65256),[0,25,50,75,100],[3.646,3.648,3.650,3.652])
    header(d,handles=handles)
    put(s)

def interval(a,y,lo,hi,color,mode='s',solid=False,w=2.0):
    assert lo<=hi
    a.plot([lo,hi],[y,y],color=color,lw=w,solid_capstyle='butt',zorder=3)
    if mode:
        arrow(a,.5*(lo+hi),y,mode,color,ms=4.5,fill=solid,z=4)
    else:
        a.plot([lo,hi],[y,y],ls='none',color=color,marker='|',mew=.88,ms=5.2,zorder=4)

def choice(source):
    s=Sheet('S74',h=166,topspace=[23,23,23,23],left=[45,61,49,57],right=[12,12,12,12],bottom=32)
    a,b,c,d=s.ax
    result=frame(source,'distance_information')
    base=result[result.grids==2]
    res=frame(source,'distance_outcomes')
    transfer=result[result.grids==4]
    for policy,label0,co,m,ls in STATES:
        q=base[(base.policy==policy)&base.b.isin([0.,10.,25.,50.,75.,100.])].sort_values('b')
        a.plot(q.b,.5*(q.lower_ppm+q.upper_ppm),color=co,lw=1.2,marker=m,ls=ls,mew=.95,mfc=WHITE,label=label0,ms=4.45)
    dash(a,1000,INK,(0,(5,2)),.96)
    axes(a,ER,'Minimum excess (ppm)',(-4,104),(755,1525),[0,25,50,75,100],[800,1000,1200,1400])
    header(a)
    bars(b,['17 ppm','Path only','18 ppm'])
    for j,(policy,radius)in enumerate([('shared',17.),('identified',100.),('shared',18.)]):
        sel=base[(base.policy==policy)&(base.b==radius)].iloc[0]
        shift=transfer[(transfer.policy==policy)&(transfer.b==radius)].iloc[0]
        interval(b,j-.132,sel.lower_ppm,sel.upper_ppm,SKY,None,w=2.1)
        interval(b,j+.132,sel.lower_ppm,shift.upper_ppm,VIO,None,w=2.1)
    axes(b,'Minimum excess (ppm)',None,(1168.4,1174.0),None,[1169,1170,1171,1172,1173,1174])
    header(b,handles=[key('Two grids',SKY,lw=2.),key('Four grids',VIO,lw=2.)])
    boxes=pd.concat([frame(source,'policy_boxes'),frame(source,'transfer_boxes')],ignore_index=True)
    ns=[576,768,960,1152]
    bars(c,[str(n) for n in ns])
    mark(c,0,INK)
    for j,radius in enumerate([53.,54.]):
        for i,n in enumerate(ns):
            k=boxes[(boxes.policy=='identified')&(boxes.b==radius)&(boxes.n==n)]
            assert len(k)==2
            low,high=k.lower_at_policy.max()-1000.,k.upper_ppm.max()-1000.
            interval(c,i,low,high,[GRN,ORG][j],None,w=2.1)
    axes(c,'Excess relative to target (ppm)','Elements per blade',(-1.65,4.01),None,[-1,0,1,2,3,4])
    header(c,handles=[key('53 ppm',GRN,lw=2.),key('54 ppm',ORG,lw=2.)])
    bars(d,['Pivot','Midpoint','Spring','Both'])
    for i,t in enumerate(['pivot','intercept','spring','identified']):
        k=res[(res.family==('policy' if i==3 else 'control'))&(res.policy==t)&(res.b==25)]
        assert len(k)==1
        v=k.iloc[0]
        interval(d,i,v.lower_at_policy,v.upper_ppm,GRN if i==3 else GREY,'o' if i==3 else 's',solid=i==3,w=2.1)
    axes(d,EV,None,(895.9,906.1),None,[896,898,900,902,904,906])
    header(d,handles=[key('Fixed damping',GREY,'none','s'),key('Both adjusted',GRN,'none','o',True)])
    put(s)

def operating_speed(source):
    s=Sheet('S75',h=168,topspace=24,left=[46,47,58,46],right=[12,15,12,14],bottom=32)
    a,b,c,d=s.ax
    u=frame(source,'speed_channels')
    r=frame(source,'speed_vertices')
    groups=u[u['mode']=='outer']
    for j,(id0,t,co,m,ls)in enumerate([('C','Collective',SKY,'o','-'),('L','Lower',GRN,'s','-.'),('U','Upper',ORG,'^','--')]):
        crit=groups[groups.sector==id0].groupby('Omega',as_index=False).excess_hi.max()
        assert len(crit)==63
        y=crit.excess_hi/10000
        a.plot(crit.Omega,y,color=co,lw=1.18,marker=m,markevery=(1+2*j,8),ls=ls,mew=.86,mfc=WHITE,label=t,ms=3.95)
    dash(a,.1,INK,(0,(4,2)),.94)
    axes(a,'Rotor speed (rad/s)','Outer upper bound (%)',(.745,1.28),(-6.4,.54),[.75,.875,1.,1.125,1.25],[-6,-4,-2,0],
          xlab=['0.75','0.875','1.00','1.125','1.25'])
    header(a,3)
    paths=frame(source,'policy_ends')
    pairs=paths[(paths.path=='P')&(paths.b==25.)].sort_values('c')
    v=r[(r['mode']=='outer')&(r.n==576.)&(r.path=='P')&(r.sector=='C')&(r.Omega==groups.Omega.min())]
    t=v.loc[v.low.idxmax()]
    k0,k1=pairs.k.values
    x0,x1=pairs.c.values
    w=pairs.b.iloc[0]
    x=np.array([-100.,x0+w,x1-w,100.])
    ka=np.interp(x-w,[x0,x1],[k0,k1])*.999
    kb=np.interp(x+w,[x0,x1],[k0,k1])*1.001
    b.fill_between(x,ka,kb,facecolor=face(SKY,.21),edgecolor=SKY,lw=1.13,label='Joint range')
    b.plot([-100.,100.,100.,-100.,-100.],[ka[0],ka[0],kb[-1],kb[-1],ka[0]],color=GREY,ls='--',lw=1.1)
    assert abs(t.k-kb[-1])<1.e-9 and t.dm==-100.
    arrow(b,t.dm,t.k,'X',ORG,'Outer corner',ms=5.6,fill=True)
    axes(b,'True inertance deviation (ppm)','Delivered stiffness (kN/m)',(-111,111),(568.9,571.04),[-100,-50,0,50,100],[569,569.5,570,570.5,571])
    header(b)
    bars(c,['Outer','25 ppm','53 ppm'])
    mark(c,1000.,INK)
    for j,(n,co)in enumerate([(576,SKY),(768,VIO)]):
        q=u[(u.n==n)&(u.Omega==groups.Omega.min())&(u.path=='P')&(u.sector=='C')]
        for i,mode in enumerate(['outer','25','53']):
            sub=q[q['mode']==mode]
            assert len(sub)==1
            v=sub.iloc[0]
            interval(c,i+(j-.5)*.27,1.e6*(v.lower/v.ref_hi-1.),v.excess_hi,co,None)
    axes(c,EV,None,(347,1082),None,[400,600,800,1000])
    header(c,handles=[key('576 elements',SKY,lw=2.),key('768 elements',VIO,lw=2.)])
    intervals=frame(source,'distance_information')
    for radius,co,ls,m in [(25.,SKY,'-','s'),(53.,GRN,'--','o')]:
        row=intervals[(intervals.grids==4)&(intervals.policy=='identified')&(intervals.b==radius)].iloc[0]
        errors=np.linspace(0.,56.,113)
        margin=1.001e6-(1.e6+row.upper_ppm)*(1.e6+errors)/(1.e6-errors)
        d.plot(errors,margin,lw=1.3,color=co,ls=ls,marker=m,ms=4.5,mfc=WHITE,mew=.92,markevery=(10,26),label=str(int(radius))+' ppm')
        arrow(d,row.pass_accuracy,0.,m,co,ms=4.9,fill=True,z=4)
    dash(d,0.,INK,(0,(4,2)),.94)
    axes(d,'Uniform gain error (ppm)','Remaining margin (ppm)',(-1.8,58),(-123,120),[0,10,20,30,40,50],[-100,-50,0,50,100])
    header(d)
    put(s)

def makeindex(folder,source,seq):
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    result=[]
    for name,panels in PLOTS[seq]:
        p=source/(name+'.csv')
        q=folder/'data'/p.name
        shutil.copyfile(p,q)
        with q.open(encoding='utf-8-sig',newline='')as stream:
            count=sum(1 for row in csv.reader(stream))-1
        result.append(dict(panels=panels,data=p.name,source='design/results/'+p.name,n=count,data_sha=digest(q),source_sha=digest(p)))
    with (folder/'data_sources.csv').open('w',encoding='utf-8-sig',newline='')as stream:
        writer=csv.DictWriter(stream,fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)

def produce(source,root,which=('S73','S74','S75')):
    if root.is_relative_to(C)or root.is_relative_to(source):raise ValueError('Use a separate output directory')
    root.mkdir(parents=True,exist_ok=True)
    setup(root)
    for name in which:
        {'S73':verification,'S74':choice,'S75':operating_speed}[name](source)
        makeindex(root/('Figure_'+name),source,name)

if __name__=='__main__':
    if len(sys.argv)==2:produce(B/'results',Path(sys.argv[1]).resolve())
    else:produce(Path(sys.argv[1]).resolve(strict=True),Path(sys.argv[2]).resolve())
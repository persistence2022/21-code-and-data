import sys,os,shutil,importlib.util,csv,json
from pathlib import Path
from locations import SOURCE,NUMERICAL,OBS

def loaded():
    path=SOURCE/'distinction/plots.py'
    spec=importlib.util.spec_from_file_location('search_figure',path)
    mod=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

panel=loaded()
from style import (Sheet,setup,face,axes,curve,key,pts,dash,mark,label,top,
                   np,pd,Patch,Rectangle,sha,SKY,GRN,ORG,GREY,INK,WHITE,ICE)
source,heat,cc,at=panel.source,panel.heat,panel.cc,panel.at
H,HT,HC=panel.H,panel.HT,panel.HC

def measured(f,obs,panels,name):
    origin=obs/'geometry'/(name+'.csv')
    target=f.source/origin.name
    shutil.copyfile(origin,target)
    rows=pd.read_csv(target,dtype=str,keep_default_na=False)
    f.prov.append(dict(panels=panels,data=target.name,n=len(rows),
           source='observations/geometry/'+target.name,source_sha=sha(origin),data_sha=sha(target)))
    return rows

def draw(work,inputs,obs):
    (work/'logs').mkdir(parents=True,exist_ok=True)
    panel.RUN=inputs
    setup(work)
    f=Sheet('S7',rows=3,h=[175,201,184],topspace=[22,22,30,30,25,25],bottom=[36,36,35,35,35,35],
            left=[65,74,43,45,45,45],right=[14,14,14,14,14,14])
    a,b,c,d,e,hp=f.ax
    s=source(f,'a','equal_observations/design_primary/single')
    t=source(f,'b d','equal_observations/design_primary/attempts')
    u=source(f,'c d','equal_observations/design_primary/station_pairs')
    sel=source(f,'c d','equal_observations/design_primary/selected')
    ca=[];cb=[]
    for h in H:
        y=cc(s,tip=h/100)
        kind=np.select([y.matched==0,y.distinct==0,y.same_side==0,y.within==0],[0,1,2,3],default=4)
        ca.append(np.bincount(kind,minlength=5))
        y=cc(t,tip=h/100)
        cb.append([(y.status==r).sum()for r in ['start_geometry','geometry','angle','eligible']])
    assert np.array(ca).sum()==72 and np.array(cb).sum()==18972
    heat(a,np.array(ca).T,HT,['Residual','Straight','Side','Size','Eligible'],18)
    heat(b,np.array(cb).T,HT,['Initial size','Final size','Slope','Eligible'],4734)

    x=sorted(set(u.x1)|set(u.x2));idx={q:j+1 for j,q in enumerate(x)}
    g=u.groupby(['x1','x2']).sum(numeric_only=True)['count']
    c.grid(False)
    for (xi,yi),v in g.items():
        col=face(SKY,.065+.9*(v/float(g.max()))**.8)
        c.add_patch(Rectangle((idx[xi]-.47,idx[yi]-.47),.94,.94,ec=WHITE,fc=col,lw=.35))
    for xi,yi in set(zip(sel.x1,sel.x2)):
        c.add_patch(Rectangle((idx[xi]-.47,idx[yi]-.47),.94,.94,ec=ORG,fc='none',lw=1.42))
        pts(c,idx[xi],idx[yi],None,INK,'D',4.6,False)
    axes(c,'First guide index','Second guide index',(.34,17.75),(1.27,18.67),[1,4,7,10,13,16],[2,6,10,14,18])
    top(c,4,[Patch(fc=face(SKY,.065+.9*(v/34.)**.8),ec=ICE,label=str(v))for v in [0,17,34]]+
        [key('Selected',INK,'none','D',False,sz=4.6)],columnspacing=.97,handlelength=1.)


    for j,(h,(col,m,ls)) in enumerate(zip(H,HC)):
        y=cc(u,tip=h/100);q=y.loc[y['count']>0].sort_values('best_gap')
        xvals=j+np.linspace(-.277,.277,len(q))
        curve(d,xvals,q.best_gap,None,col,'-',lw=1.33)
        pts(d,xvals[-1],cc(sel,tip=h/100).gap.iloc[0],None,col,m,5.65,True)
    at(d,'Relative port distance',(-.025,.75),[0,.15,.3,.45,.6,.75])
    top(d,2,[key('Feasible pairs',GREY),key('Selected',INK,'none','o',True)],columnspacing=1.23,handlelength=1.56)


    raw=measured(f,obs,'e f','station_enclosures')
    t=measured(f,obs,'e','station_trace')
    rows=raw[(raw.level=='full')&(raw.role=='candidate')]
    assert len(rows)==18
    arr=lambda key:rows[key].astype(float).to_numpy()
    g=arr('x_m')
    gp=.5*(arr('derivative_per_m_low')+arr('derivative_per_m_high'))
    at0=float(t.loc[t.turn=='1','x_m'].iloc[0])
    curve(e,t.x_m.astype(float),1000*t.derivative_per_m.astype(float),None,INK,lw=1.16)
    pts(e,g,1000*gp,None,GRN,'o',4.0)
    mark(e,at0,ORG)
    dash(e)
    label(e,at0-1.8,-4.55,'%.4f m'%at0,ORG,align='right',s=9.5)
    axes(e,'Distance from root (m)','Test derivative (1/km)',(-1,63),(-10.2,4.6),[0,15,30,45,60],[-10,-8,-6,-4,-2,0,2,4])
    top(e,2,[key('Shooting',INK),key('Station enclosure',GRN,'none','o')],handlelength=1.28)
    lo=arr('fraction_floor_pct')
    hi=100*arr('kink_high')/arr('J_low')
    example=.5*(arr('tip015_pct_low')+arr('tip015_pct_high'))
    idx=np.arange(1,len(g)+1)
    assert min(lo)>95.27 and np.all(lo<=example)and np.all(example<=hi)
    dash(hp,100)
    for x,y,z in zip(idx-.19,lo,hi,strict=True):
        curve(hp,[x,x],[y,z],None,GRN,lw=1.16)
        for bound in (y,z):curve(hp,[x-.14,x+.14],[bound,bound],None,GRN,lw=.95)
    pts(hp,idx+.18,example,None,SKY,'o',3.7)
    axes(hp,'Guide index','Test relative to parallel (%)',(.2,18.8),(94.6,106),[1,4,7,10,13,16,18],[95,97,99,101,103,105])
    top(hp,2,[key('All slopes',GRN),key('0.15 m',SKY,'none','o')],handlelength=1.38)
    for ax in (c,d,e,hp):
        if hasattr(ax,'_try_inset'):del ax._try_inset
    f.finish()
    layout=work/'logs/layout/Figure_S7.json'
    obj=json.loads(layout.read_text('utf8'))
    assert not obj['issues'],obj['issues']
    return f.root,layout

def render(base,inputs,obs):
    work=base/'temporary'/'station_drawing'
    work.mkdir(exist_ok=True,parents=True)
    dest=base/'figures/Figure_S7'
    assert dest.resolve()==dest and work.resolve()==work and base.resolve()==base
    assert not base.is_relative_to(SOURCE.parent) and not SOURCE.parent.is_relative_to(base)
    art,record=draw(work,inputs,obs)
    old=dest/'data_sources.csv'
    if old.exists():
        with old.open(encoding='utf-8-sig')as f:
            before=list(csv.DictReader(f))
        with (art/'data_sources.csv').open(encoding='utf-8-sig')as f:
            after=list(csv.DictReader(f))
        assert len(before)in(4,6)and len(after)==6
        assert all(a['data_sha']==b['data_sha'] and a['n']==b['n'] and a['panels']==b['panels']
                   for a,b in zip(before[:4],after[:4],strict=True))
    for f in art.rglob('*'):
        if not f.is_file():continue
        dst=dest/f.relative_to(art)
        dst.parent.mkdir(exist_ok=True,parents=True)
        assert dst.resolve()==dst
        shutil.copyfile(f,dst)
    entry=next(q for q in json.loads((Path(__file__).resolve().parent/'placements.json').read_text('utf8'))
               if q['id']=='S7')
    (dest/'caption.txt').write_text(entry['plain']+'\n',encoding='utf8',newline='\n')
    rec=obs/'geometry/station_layout.json'
    if obs.is_relative_to(base) and not rec.exists():shutil.copyfile(record,rec)
    if rec.is_file():
        prior=json.loads(rec.read_text('utf8'))
        now=json.loads(record.read_text('utf8'))
        assert not prior['issues'] and now['panels']==prior['panels']
    return dest

if __name__=='__main__':
    render(Path(sys.argv[1]).resolve(),NUMERICAL,OBS)


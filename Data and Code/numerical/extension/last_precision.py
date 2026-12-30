from witness import *
def one(root,dest,idx):
    mw,kind,r=idx
    p=sr.params(root,mw)
    b,a,x,_=ct.route_info(mw,kind,8)
    fine={om:bc.Energy(b,om,8,6,a)for om in limits.speeds(mw)}
    off={}
    for om,y in fine.items():
        q=copy.copy(y);q.N=2;q.L=5;q.orders=np.arange(-2,3)
        q.eg=0.;q.g=0.;q.Eg=np.zeros_like(y.Eg)
        q.gravity=np.zeros_like(y.gravity);q.full_G=np.zeros_like(y.full_G)
        off[om]=q
    points=active_sets(root,mw,kind,r)
    rows=[];leaves=[]
    prev=bc.read(root/'results'/'ties'/(ct.tag(*idx)+'_peaks.csv'))
    prev=prev[prev.gravity==0].set_index('uid')
    for u in points.itertuples():
        for gravity,Y in enumerate([off]):
            cover=[]


            lo=prev.loc[u.uid,'lo'];hi=0.;n=0
            for om,y in Y.items():
                for j in range(3):
                    f=limits.System(y,p,x,r,u.k_kNm,u.d_kNsm,j)
                    ll,hh,w,t,B=limits.single_band(f,p,lo,tol=2.e-9)
                    cover.append([om,j+1,ll,hh,w,t,len(B),B[0,0],B[-1,1]])
                    lo=max(lo,ll);hi=max(hi,hh);n+=t
            rows.append([mw,kind,r,u.uid,u.model,gravity,lo,hi,n])
            leaves.extend([[mw,kind,r,u.uid,gravity,*a] for a in cover])
    tag=ct.tag(mw,kind,r)
    f=tag+'_peaks.csv';g=tag+'_bands.csv'
    bc.save(pd.DataFrame(rows,columns='MW kind ratio uid model gravity lo hi evaluations'.split()),dest/f)
    bc.save(pd.DataFrame(leaves,columns='MW kind ratio uid gravity Omega mode lower upper omega calls leaves left right'.split()),dest/g)
    print(tag,'near-tie refinement',len(rows),flush=True)
    return [f,g]
def main(home):
    root=Path(home).resolve()
    p=root/'tables'/'target_sequence.csv'
    v=bc.read(p)
    tasks=[(int(i.MW),int(i.kind),float(i.ratio))for i in v.itertuples() if i.off_keep==0]
    log=root/'logs'/'last_precision';dest=root/'results'/'last_precision'
    for s in (log,dest):s.mkdir(parents=True,exist_ok=True)
    for task in tasks:
        deps=[D/n for n in ('witness.py','ties.py','last_precision.py','compatibility.py','limits.py','second_rotor.py','bandcover.py','routes.py')]
        stem=ct.tag(*task)
        deps.extend([p,root/'results'/'ties'/(stem+'_peaks.csv'),root/'results'/'rotors.csv',root/'results'/'compatibility'/(stem+'_decisions.csv'),
                     root/'results'/'screen'/(stem+'_bounds.csv')])
        key=hashlib.sha256((wide.key(deps)+pd.__version__+str(task)).encode()).hexdigest()
        f=log/(stem+'.json')
        if f.exists():
            z=json.loads(f.read_text('utf8'))
            if z['fingerprint']==key and all((dest/n).is_file()and wide.digest(dest/n)==v for n,v in z['outputs'].items()):continue
        t=time.perf_counter();utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
        files=one(root,dest,task)
        out={n:wide.digest(dest/n)for n in files}
        tmp=f.with_suffix('.pending')
        tmp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-t),indent=2)+'\n',encoding='utf-8')
        os.replace(tmp,f)
def summarize(home,ch,save):
    root=Path(home).resolve()
    g=['MW','kind','ratio']
    f=bc.read(root/'tables'/'target_sequence.csv')
    x=bc.read(root/'tables'/'target_candidates.csv')
    files=[root/'results'/'last_precision'/(ct.tag(int(i.MW),int(i.kind),float(i.ratio))+'_peaks.csv')for i in f.itertuples() if i.off_keep==0]
    if not files:
        save(f,'screen_verdict');return
    a=pd.concat([bc.read(t)for t in files])
    ch('tie_second_pass',a.hi/a.lo-1,2.01e-9)
    assert (a.hi>=a.lo).all()
    for t in files:
        first=bc.read(root/'results'/'ties'/t.name)
        j=first[first.gravity==0].merge(a,on=g+['uid','model','gravity'],validate='one_to_one')
        assert (np.maximum(j.lo_x,j.lo_y)<=np.minimum(j.hi_x,j.hi_y)).all()
    f['off_check']=0
    for idx,rows in a.groupby(g+['gravity']):
        key=idx[:3];grav=int(idx[-1]);name='on' if grav else 'off'
        mask=np.all(f[g].to_numpy()==np.array(key),axis=1)
        assert mask.sum()==1
        col=['gain_lower','gain_upper']if grav else['off_lo','off_hi']
        t=rows.merge(x[g+['uid','model','out',*col]],on=g+['uid','model'],validate='one_to_one')
        assert len(t)==len(rows)==f.loc[mask,'unique'].iloc[0]
        assert (np.maximum(t.lo,t[col[0]])<=np.minimum(t.hi,t[col[1]])).all()
        t['lo']=np.maximum(t.lo,t[col[0]]);t['hi']=np.minimum(t.hi,t[col[1]])
        b=t[t.out==0];d=t[t.out==1]
        if b.hi.min()<d.lo.min():val=[1,0.,0.]
        else:val=[-1 if b.lo.min()>d.hi.min()else 0,max(0,100*(b.lo.min()/t.hi.min()-1)),100*(b.hi.min()/t.lo.min()-1)]
        f.loc[mask,[name+'_'+s for s in ['keep','loss_lo','loss_hi']]]=val
        f.loc[mask,'off_check']=1
    save(f,'screen_verdict')
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE)


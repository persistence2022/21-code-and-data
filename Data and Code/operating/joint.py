from uncertainty import *
PLAN=[
('separate_nominal','both','nominal',1000,0,0,0),
('separate_fixed','both','nominal',1000,100,0,0),
('common_fixed','both','retained',1000,100,0,0),
('separate_coarse','C','separate',1000,59,0,0),
('separate_fine','F','separate',1000,59,0,0),
('separate_joint','both','separate',1000,58,0,0),
('separate_unknown','both','separate',1000,100,0,0),
('common_unknown','both','common',1000,100,0,0),
('separate_tight','both','separate',774,100,0,0),
('common_tight','both','common',377,100,0,0),
('known_low','both','separate',1000,0,-100,0),
('known_high','both','separate',1000,0,100,0),
('measured','both','feedback',1000,25,0,100),
('separate_origin','both','separate',1000,0,0,0)]
EXCLUSIONS=[
('coarse_next','C','P',1000,60),
('fine_next','F','P',1000,60),
('joint_next','both','P',1000,59),
('unknown_separate','both','P',1000,100),
('unknown_common','both','common',1000,100),
('tight_separate_next','both','P',775,100),
('tight_common_next','both','common',378,100),
('origin','both','P',1000,0)]
def optimizer(grid,policy,e,radius,bias=0):
    c=geometry(16 if grid=='F'else 12)
    f=geometry(16)if grid=='both'else None
    x,g,items,rst=c.propose(bias,radius,policy,e,f)
    return x,g,items,c,f
def exclude(cfg):
    ident,grid,policy,e,radius=cfg
    x,g,items,c,f=optimizer(grid,policy,e,radius)
    cuts=[(*a[:-1],m.ref[1])for a,m in zip(items,(c,f or c),strict=True)]
    head=dict(id=ident,grid=grid,policy=policy,k=x[0],d=x[1],spring_radius=e,mass_radius=radius)
    limit=g/c.ref[1]
    proof,summary=fixed_cover(c.y,c.p,x,cuts,limit,0,6.e-8,other=f)
    print('Whole rectangle',ident,(proof['lower']-1)*1.e6,flush=True)
    return dict(**head,**proof,excess_L=(proof['lower']-1)*1.e6),[dict(**head,**r)for r in summary]
def setting(cfg):
    name,grid,pol,e,radius,bias,calib=cfg
    for i in (0,1):
        p='common'if pol=='common'else 'PQ'[i]
        if pol in ('nominal','retained'):
            b,sep,shared=denoms()
            x=sep[i]if pol=='nominal'else shared
        else:
            x=optimizer(grid,p,e,0 if calib else radius,bias)[0]
        for div in ([12,16]if grid=='both'else [12 if grid=='C'else 16]):
            yield name,grid,pol,div,i,x,e,bias,radius,calib
def verify_one(item):
    name,grid,pol,div,i,x,e,bias,radius,calib=item
    m=geometry(div)
    head=dict(id=name,scope=grid,policy=pol)
    res=study(m,i,x,e,bias,radius,head,calibration=calib)
    v=res[0][0]
    print(name,m.n,i,round(v['excess_L'],5),round(v['excess_U'],5),flush=True)
    return res
def outcome(accepted,excluded):
    results=[]
    for tag,ids,nxt in [('m_coarse','separate_coarse','coarse_next'),('m_fine','separate_fine','fine_next'),('m_both','separate_joint','joint_next'),('kd_separate','separate_tight','tight_separate_next'),('kd_common','common_tight','tight_common_next')]:
        use=[v for v in accepted if v['id']==ids]
        nextcase=next(v for v in excluded if v['id']==nxt)
        m=max(a['excess_U']for a in use)
        q=nextcase['excess_L']
        varied='mass_radius'if tag.startswith('m_')else 'spring_radius'
        v=use[0][varied]
        need(all(a[varied]==v for a in use)and v+1==nextcase[varied]and m<=1000<q,'Threshold '+tag)
        results.append(dict(effect=tag,scope=use[0]['scope'],policy=use[0]['policy'],pass_id=ids,exclusion_id=nxt,accepted=v,rejected=v+1,
                            upper_excess=m,lower_excess=q,pass_margin=1000-m,rejection_margin=q-1000))
    return results
def run(small=False):
    tab=PLAN if not small else PLAN[3:4]
    neg=EXCLUSIONS if not small else EXCLUSIONS[:1]
    items=[item for spec in tab for item in setting(spec)]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        checks=[pool.submit(exclude,cfg)for cfg in neg]
        results=[pool.submit(verify_one,cfg)for cfg in items]
        rows=[]
        for result in results:
            rows.append(result.result())
        lower=[a.result()for a in checks]
    claims,raw=zip(*lower)
    for lab,groups in zip(('joint','joint_channels','joint_vertices','joint_slabs'),zip(*rows),strict=True):
        a=list(itertools.chain.from_iterable(groups))
        save(lab+'.csv',a)
        if lab=='joint':reports=a
    save('exclusions.csv',claims)
    save('support_pairs.csv',list(itertools.chain.from_iterable(raw)))
    if not small:save('tradeoffs.csv',outcome(reports,claims))
if __name__=='__main__':run('--small'in sys.argv)

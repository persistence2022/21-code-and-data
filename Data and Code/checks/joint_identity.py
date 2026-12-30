from cross_resolution import expanded_rows, CODE, collections, csv, hashlib, json, require, resolve, rows
from decimal import Decimal as D
def augmented():
    batches,old=expanded_rows()
    transfer=[r[:20]for r in old]
    def sid(obj):
        return hashlib.sha256(json.dumps(obj,sort_keys=True).encode("utf8")).hexdigest()
    def asnum(s):
        v=D(s)
        require(v.is_finite(),s)
        return float(v).hex()
    total_scans=0
    index=24
    for source in sorted((CODE/'cross_results').glob('n*')):
        for g in ['C','F']:
            nid,side=('n576','H8') if g=='C' else ('n768','H10')
            label=source.name+'/'+g
            prefix='cross'
            folder=source/g
            ref=CODE/('radius_results'if g=='C'else 'mesh_results')/source.name
            for k in ('device','geometry','reassembled','spectrum'):
                require(rows(ref/(k+'.csv'))==rows(folder/(k+'.csv')),label+' '+k)
            settings=rows(folder/'checks/transfer.csv')
            period=[r for r in rows(folder/'checks/periodic.csv')if r['accepted']=='1']
            geo=rows(folder/"geometry.csv")
            device=rows(folder/"device.csv")
            force=rows(folder/"reassembled.csv")
            scans=sum(len({r['run']for r in rows(f)})for f in source.glob('*/test*/'+g+'/bands.csv'))
            require(scans==len(settings),'One path and setting per scan')
            total_scans+=scans
            require(len(period)==len(settings)*3 and len(geo)==16 and len(device)==len(force)==2,label)
            batches.append(["R"+str(index),prefix,label,nid[1:],side[1:],len(settings),len(period),scans])
            for number,rec in enumerate(settings,1):
                route=rec["receiver"]
                dev=next(x for x in device if x["role"]==route)
                tx=next(x for x in force if x["role"]==route)
                points=sorted([x for x in geo if x["profile"]==route],key=lambda r:int(r["node"]))
                require(len(points)==8,label+" geometry")
                geom=tuple((asnum(g["x_m"]),asnum(g["e_m"]))for g in points)
                oper=(nid,side,asnum(tx["tension_N"]),geom,tuple(asnum(dev[k])for k in ("kc_Nm","mc_kg","mi_kg")))
                coefficients=tuple(asnum(rec[k])for k in ("k_kNm","d_kNsm"))
                scenario=sid(oper)
                key=sid([oper,coefficients])
                use=[v for v in period if all(asnum(v[g])==asnum(rec[g]) for g in ("method","receiver","owner","k_kNm","d_kNsm"))]
                check=[v for v in use if v["frequency_checked"]=="1"]
                require(len(use)==3 and {D(v["Omega"])for v in use}=={D(".75"),D("1"),D("1.27")}and len(check)==1,label+" periodic cases")
                cv=check[0]
                require(all(asnum(cv[v])==asnum(rec[v])for v in ("Omega","omega","sector")),label+" point matching")
                rho=max(D(v["rho"])for v in use)
                diff=D(cv["relative_difference"])
                require(D(0)<rho<D("0.901") and D(0)<=diff<D("0.00002"),label+" stability or point")
                require(D(rec["gain_low"])<=D(rec["gain_high"]) and D(rec.get("best_lo",rec.get("common_low")))<=D(rec.get("best_hi",rec.get("common_high"))),label+" response")
                transfer.append(["R"+str(index),label,str(number),rec["method"],rec["owner"],route,nid[1:],side[1:],tx["tension_N"],rec["k_kNm"],rec["d_kNsm"],scenario,key,rec["gain_low"],rec["gain_high"],rec["omega"],rec["Omega"],rec["sector"],str(rho),str(diff)])
    groups=collections.defaultdict(list)
    for k,r in enumerate(transfer,1):
        groups[r[12]].append(k)
    for idx in groups.values():
        for i in idx:transfer[i-1].extend([str(idx[0]),str(len(idx))])
        require(max(D(transfer[i-1][13])for i in idx)<=min(D(transfer[i-1][14])for i in idx),"Duplicate response disagreement")
    require(len(transfer)==497 and total_scans==96,'Cross-grid settings')
    return batches,transfer

def compare_settings(t):

    pool=collections.defaultdict(list)
    cohort=rows(CODE/"resolution_results/verification/witness_check.csv")
    for n,r in enumerate(cohort,1):
        pool[(48*int(r["div"]),int(r["H"]),0.0,float(r["k_kNm"]),float(r["d_kNsm"]))].append((n,r))
    def disp(f,route):
        a=[r for r in rows(f/"geometry.csv")if r["profile"]==route]
        return [(float(g["x_m"]),float(g["e_m"]))for g in sorted(a,key=lambda z:int(z["node"]))]
    def model(x):
        return CODE/({"R11":"balance","R12":"tangent","R13":"peak","R14":"scale","R15":"setpoint","R16":"implementation","R19":"radius","R20":"mesh","R21":"reserve","R22":"border","R24":"cross"}[x[0]]+"_results")/x[1]
    def separation(u,v):
        return max(abs(x-y)for a,b in zip(u,v,strict=True)for x,y in zip(a,b,strict=True))
    shared=[];paired=[]
    for i,r in enumerate(t,1):
        geo=disp(model(r),r[5])
        k=int(r[6]),int(r[7]),float(r[8]),float(r[9]),float(r[10])
        for n,z in pool.get(k,[]):
            diff=separation(geo,disp(resolve(CODE,z["geometry"]),z["receiver"]))
            shared.append([i,r[1],r[5],n,z["branch"],z["receiver"],*k,diff,int(diff<=1e-9)])
        for j,s in enumerate(t[:i-1],1):
            if k[:3]!=(int(s[6]),int(s[7]),float(s[8])):continue
            dk,dc=abs(k[3]-float(s[9])),abs(k[4]-float(s[10]))
            if max(dk,dc)>1.e-6:continue
            diff=separation(geo,disp(model(s),s[5]))
            if diff<=1e-9:
                paired.append([i,j,r[1],s[1],r[5],diff,dk,dc,int(s[12]==r[12])])
    return shared,paired
def run():
    b,t=augmented()
    s,p=compare_settings(t)
    same={v[12]for v in t[:401]}
    new={v[12]for v in t[401:]}
    groups=list(range(len(t)))
    for a in p:
        i,j=a[0]-1,a[1]-1
        require(t[i][11]==t[j][11],'Nearby settings on different models')
        orig,now=groups[i],groups[j]
        groups=[now if k==orig else k for k in groups]
    counts=collections.Counter(groups)
    require(sum(n*(n-1)//2 for n in counts.values())==len(p),'Near neighbours')
    items=[]
    for i,row in enumerate(t):
        group=groups[i]
        zs=[t[v]for v in range(len(t))if groups[v]==group]
        require(max(float(r[13])for r in zs)<=min(float(r[14])for r in zs),'Neighbour peak overlap')
        items.append([*row,group+1,len(zs)])
    actual=(len(t),len(same),len(new),len(new&same),len(new|same),len({r[11]for r in t}),
              len(s),sum(q[-1]for q in s),len(p),len(counts),sum(q[6]for q in b))
    print('Cross-grid rows, previous distinct, new distinct, overlap, union, models, candidate matches, matches, near pairs, near groups, speeds',*actual)
    print('Largest nodal discrepancy',max(abs(float(r[19]))for r in t))
    require(actual[0]==497 and actual[4:6]==(458,28),'Model and setting identities')
    return {'cases':b,'receivers':items,'shared':s,'near':p}

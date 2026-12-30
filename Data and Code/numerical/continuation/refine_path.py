from run_path import *
jobs=[(12,v)for v in [750,760,770,780,790,800,810,900]]+[(8,v)for v in [750,780,810,900]]

def evaluate(home,place,n,r):
    from decisions import calculate
    start=time.perf_counter()
    data=calculate(home,place,n,r,True,projection=6)
    print(n,r,data['lower_pct'],data['upper_pct'],'seconds',round(time.perf_counter()-start,2),flush=True)

def main(home,w,workers):
    root=w/'family_results'/'focus'
    logs=w/'family_log'/'focus'
    logs.mkdir(parents=True,exist_ok=True)
    state=inputs(home);state['script']=sha(Path(__file__))
    sig=objid(state);(logs/'sources.json').write_text(json.dumps(state,sort_keys=True,indent=1),'utf8')
    def one(spec):
        n,a=spec
        name='n%d_a%04d'%(n*48,a)
        base=root/name;log=logs/(name+'.log');proof=logs/(name+'.json')
        key=objid([n,a,sig])
        if proof.is_file():
            z=json.loads(proof.read_text('utf8'))
            if z['key']==key and z['results'] and files(base)==z['results']:
                print('Verified',name,flush=True)
                return rows(base/'decision.csv')[0]
        if files(base):raise ValueError('Use a fresh output directory for '+name)
        command=[sys.executable,'-B',str(Path(__file__).resolve()),str(home),str(base),str(n),str(a)]
        start=stamp();t=time.perf_counter()
        print(start,name,'started',flush=True)
        with log.open('w',encoding='utf8')as stream:
            subprocess.run(command,check=True,stdout=stream,stderr=subprocess.STDOUT)
        data=rows(base/'decision.csv')[0]
        payload=dict(key=key,start=start,elapsed=time.perf_counter()-t,finished=stamp(),results=files(base),log_hash=sha(log))
        temp=proof.with_suffix('.part');temp.write_text(json.dumps(payload,indent=1,sort_keys=True),'utf8')
        temp.replace(proof)
        print(stamp(),name,'passed',data['lower_pct'],data['upper_pct'],flush=True)
        return data

    first=one((8,750))
    with ThreadPoolExecutor(max_workers=min(len(jobs),workers))as pool:
        values=list(pool.map(one,[p for p in jobs if p!=(8,750)]))
    assert inputs(home)=={k:v for k,v in state.items()if k!='script'}
    with (root/'focus.csv').open('w',encoding='utf8',newline='')as stream:
        wr=csv.DictWriter(stream,list(first),lineterminator='\n');wr.writeheader()
        wr.writerows(sorted(values+[first],key=lambda d:(int(d['n_el']),float(d['amplitude_m']))))

if __name__=='__main__':
    if sys.flags.optimize:raise ValueError('Keep assertions enabled')
    home=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
    if out.is_relative_to(ROOT)or ROOT.is_relative_to(out):raise ValueError('Use external workspace')
    if len(sys.argv)==5:evaluate(home,out,int(sys.argv[3]),int(sys.argv[4]))
    else:main(home,out,int(sys.argv[3]))

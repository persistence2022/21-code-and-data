from pathlib import Path
import sys,itertools
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from frontier import geometry,study,jobs,D,save,load,need

def positive(cfg):
    key,scope,policy,div,i,x,e,bias,r,cal=cfg
    m=geometry(div)
    def part(center,radius,branch):
        prefix=dict(id=key,scope=scope,policy=policy,branch=branch,halfwidth=radius,centre=center)
        return study(m,i,x,e,center,radius,prefix,tol=9.e-9)
    records=[part(bias,r,0)]
    if records[0][0][0]['excess_L']<=1000.<records[0][0][0]['excess_U'] and r>0:
        for depth in range(1,5):
            count=2**depth
            half=r/count
            records=[part(bias-r+(2*j+1)*half,half,j+1)for j in range(count)]
            if max(t[0][0]['excess_U']for t in records)<=1000. or max(t[0][0]['excess_L']for t in records)>1000.:break
    return [list(itertools.chain.from_iterable(t))for t in zip(*records,strict=True)]

def rounded(v,path,digits):
    return [float(format(float(v[f+'_'+path]),'.'+str(digits)+'f'))for f in ('k','d')]

def solve(request):
    v,div,i,digits=request
    x=np.array(rounded(v,'PQ'[i],digits))
    e,r=int(v['dk_dd']),int(v['dm'])
    label=v['id']
    cfg=label,'both',v['policy'],div,i,x,e,0.,r,0.
    data=positive(cfg)
    for block in data:
        for rec in block:rec['digits']=digits
    return data

def audit(p,sample=False):
    inputs=load(p/'frontier.csv')
    need(len(inputs)==19,'Boundary command count')
    if sample:inputs=inputs[:1]
    todo=inputs
    buckets=[]
    result=[]
    seen={}
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        for digits in (4,5,6,8,10):
            groups=list(itertools.product(todo,(12,16),(0,1),(digits,)))
            pending=[]
            for j,sub in enumerate(pool.map(solve,groups)):
                buckets.append(sub)
                if j%4!=3:continue
                r=groups[j][0]
                group=[v for data in buckets[-4:]for v in data[0]]
                need(len({(v['path'],v['n'])for v in group})==4 and all(v['id']==r['id']and v['digits']==digits for v in group),'Grouping')
                low=max(v['excess_L']for v in group)
                leader=max(group,key=lambda v:v['excess_U'])
                high=leader['excess_U']
                if digits==4:
                    seen[r['id']]=(low,high,leader['path'],leader['n'])
                print(r['id'],digits,low,high,flush=True)
                if high>1000:
                    pending.append(r)
                    continue
                L,U,path,n=seen[r['id']]
                kp,dp=rounded(r,'P',digits)
                kq,dq=rounded(r,'Q',digits)
                if r['policy']=='common':need(kp==kq and dp==dq,'Shared commands')
                result.append(dict(id=r['id'],policy=r['policy'],dk_dd=r['dk_dd'],dm=r['dm'],
                    full_upper=r['upper'],four_low=L,four_high=U,four_path=path,four_n=n,
                    digits=digits,k_P=kp,d_P=dp,k_Q=kq,d_Q=dq,low=low,high=high))
            if not pending:break
            todo=pending
    need(len(result)==len(inputs),'Delivered precision')
    d={r['id']:r for r in result}
    save('frontier_display.csv',[d[r['id']]for r in inputs])
    for suffix,columns in zip(('box','channel','vertex','segment'),zip(*buckets),strict=True):
        save('frontier_display_'+suffix+'.csv',list(itertools.chain.from_iterable(columns)))

if __name__=='__main__':
    audit(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else D,'--small'in sys.argv)
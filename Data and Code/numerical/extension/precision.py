from compatibility import route_info,tag,bc,eb,limits,sr,D,wide
from pathlib import Path
import pandas as pd
import numpy as np
import datetime,hashlib,json,os,sys,time

def refine(home,dest,mw,kind,r):
    assert kind in [0,1]
    p=sr.params(home,mw)
    b,a,x,arm=route_info(mw,kind,8)
    ys={om:bc.Energy(b,om,7,6,a)for om in limits.speeds(mw)}
    branch=[];points=[];steps=[]
    scale=np.array([p.k_scale,p.d_scale])
    old=bc.read(home/'tables'/'design_ranges.csv')
    v=old[(old.MW==mw)&(old.fraction==kind)&(old.ratio==r)].iloc[0]
    calls={}
    def scan(k,d):
        key=(k,d)
        if key in calls:return calls[key]
        vals=[];best=0.;ref=len(calls)+1
        for om,y in ys.items():
            for j in range(3):
                s=limits.System(y,p,x,r,k,d,j)
                lo,hi,w,it,boxes=limits.single_band(s,p,best,tol=5e-7)
                steps.append([ref,k,d,om,j+1,lo,hi,w,it,len(boxes),
                    boxes[0,0],boxes[-1,1],int(boxes[:,2].max()),np.max(abs(boxes[1:,0]-boxes[:-1,1]))])
                best=max(best,lo)
                vals.append([lo,hi,w,om,j])
        vals.sort(reverse=True)
        top=max(t[1]for t in vals)
        assert top>=best and top/best-1<=5.01e-7
        calls[key]=(best,top,vals,ref)
        return calls[key]
    cuts=[];seen=set();reuse={}
    def update(u,lim):
        for lo,hi,w,om,j in u[2]:
            if lo<lim or (w,om,j)in seen:continue
            sy=ys[om]
            if (om,w)not in reuse:reuse[(om,w)]=bc.complete(sy,w)
            W,er,df=reuse[om,w]
            v=limits.Point(sy,p,W,w,j,x,r,*scale)
            check=v.gain(np.array([pos/scale]))[0]
            assert lo-check<1e-8 and check-hi<1e-8
            seen.add((w,om,j));cuts.append(v)
            points.append([u[3],om,w,j+1,lo,hi,check,er,df])
    pos=np.array([v.wide_k,v.wide_d]);u=scan(*pos);upper=u[1]
    update(u,u[0]*.991)
    covered=False
    for tol in [4e-6,8e-6,1.6e-5]:
        for count in range(30):
            mark=upper/(1+tol)
            covered,pt,rep=eb.cover(cuts,mark)
            branch.append([tol,rep[0],upper,len(cuts),int(covered),rep[1],rep[2],rep[3],rep[4]])
            if covered:
                lower=rep[0];assert abs(rep[1]-260000)<1e-6
                break
            pos=pt*scale;new=scan(*pos)
            upper=min(upper,new[1])
            if new[0]<mark:continue
            n=len(cuts);update(new,max(mark,.996*new[0]))
            if len(cuts)==n:break
        if covered:break
    if not covered:raise ValueError(('unresolved',kind,r,v.wide_upper,branch[-1]))
    assert upper>=lower and upper/lower-1<=1.60001e-5
    assert max(lower,v.wide_lower)<=min(upper,v.wide_upper)
    stem=tag(mw,kind,r)
    def store(name,rows,fields):
        z=pd.DataFrame(rows,columns=fields.split())
        z.insert(0,'ratio',r);z.insert(0,'kind',kind);z.insert(0,'MW',mw)
        bc.save(z,dest/(stem+'_'+name+'.csv'))
    store('cover',steps,'ref k_kNm d_kNsm Omega mode lower upper witness trials pieces left right depth gap')
    store('boxes',branch,'tol lower upper anchors covered area leaves depth branches')
    store('points',points,'ref Omega omega mode lower upper complete residual symmetry')
    print('Refined',stem,len(calls),lower,upper,flush=True)
def main(home):
    home=Path(home).resolve()
    inputs=sorted((home/'results'/'compatibility').glob('*_decisions.csv'))
    assert len(inputs)==18
    x=pd.concat([bc.read(f)for f in inputs])
    trigger=x[(x.loss_low<=.1)&(x.loss_high>.1)].groupby(['MW','kind','ratio'])
    log=home/'logs'/'precision';dest=home/'results'/'precision'
    for p in log,dest:p.mkdir(exist_ok=True,parents=True)
    linked=inputs+[D/n for n in ['precision.py','compatibility.py','routes.py','limits.py','second_box.py','second_rotor.py','bandcover.py','enclose_beam.py']]
    linked+=[home/'tables'/'design_ranges.csv',home/'results'/'rotors.csv']
    for (mw,k,r),set0 in trigger:
        task=(int(mw),int(k),float(r))
        label=tag(*task);marker=log/(label+'.json')
        key=hashlib.sha256((wide.key(linked)+pd.__version__+str(task)).encode()).hexdigest()
        if marker.exists():
            prev=json.loads(marker.read_text('utf8'))
            if prev['fingerprint']==key and all((dest/n).exists() and wide.digest(dest/n)==v for n,v in prev['outputs'].items()):
                continue
        t=time.perf_counter();utc=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec='seconds')
        refine(home,dest,*task)
        files=[label+'_'+n+'.csv'for n in ('cover','boxes','points')]
        out={n:wide.digest(dest/n)for n in files}
        tmp=marker.with_suffix('.pending')
        tmp.write_text(json.dumps(dict(fingerprint=key,outputs=out,started=utc,seconds=time.perf_counter()-t),indent=2)+'\n',encoding='utf-8')
        os.replace(tmp,marker)
if __name__=='__main__':main(sys.argv[1] if len(sys.argv)>1 else wide.BASE)


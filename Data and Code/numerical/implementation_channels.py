from setpoint_check import read,write,stamp,need,disp,FORMAL
from setting_limits import STATES,refs,state_map
from fractions import Fraction as F
from itertools import product
import numpy as np
import sys
TOL=2e-8
CHANNELS=tuple(product((.75,1.,1.27),(1,2,3)))
CORNERS=tuple(product((-1,1),repeat=2))
def sub(a,b):
    return a[0]-b[1],a[1]-b[0]
def mixed(data,u,v):

    return sub(sub(data[u,v],data[u,0]),sub(data[0,v],data[0,0]))
def ppm(t,ref):
    both=[1_000_000*n/r for n,r in product(t,ref)]
    return min(both),max(both)
def separate(data,active,u,v):
    held=active[0,0]
    upper={k:tuple(max(r[j]for r in values.values())for j in [0,1])for k,values in data.items()}
    terms={'envelope':mixed(upper,u,v)}
    keys=[(0,0),(u,0),(0,v),(u,v)]
    if held is None or any(active[k]is None for k in keys):return terms
    base={k:data[k][held]for k in data}
    diff={k:sub(upper[k],base[k])if active[k]!=held else (F(0),F(0))for k in data}
    terms['fixed']=mixed(base,u,v)
    terms['switch']=mixed(diff,u,v)
    h=terms['fixed'];s=terms['switch'];e=terms['envelope']
    need(h[0]+s[0]<=e[0]<=e[1]<=h[1]+s[1],'Envelope identity')
    return terms

def unit():
    data={};active={}
    for u,v in STATES:
        a=100+3*u+v;b=98-u+2*v
        active[u,v]=0 if a>b else 1 if a<b else None
        data[u,v]={0:(F(a),F(a)),1:(F(b),F(b))}
    a=separate(data,active,-1,1)
    need(a['fixed']==(0,0)and a['switch']==a['envelope']==(1,1),'Affine switching')
    need(ppm((F(-2),F(-1)),(F(2),F(4)))==(-1000000,-250000),'Negative interval')
    need(ppm((F(-2),F(3)),(F(2),F(4)))==(-1000000,1500000),'Mixed signs')
    active[0,0]=None
    need(set(separate(data,active,1,-1))=={'envelope'},'Ambiguous winner')
    print('Checked affine change of maximizer, ambiguity, signed division and mixed differences')

def solve(w,label):
    import peak_budget as api
    import limits
    from operator_check import iterative
    from model import ports_at
    root=w/'channel_results'/label
    root.mkdir(parents=True,exist_ok=True)
    spec=api.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    z=api.build(w/'run',w,root,spec).rotor
    settings=state_map(w,label)
    entries=[];checks=[];cache={}
    for i in (0,1):
        for u,v in STATES:
            req=settings[u,v,i]
            pt=tuple(float(req[c])for c in ('k_kNm','d_kNsm'))
            rows=[]
            for om,j in CHANNELS:
                system=limits.System(z.system[i][om],z.sets[i],1.,api.mm.rv,*pt,j-1)
                lo,hi,omega,n,bins=limits.single_band(system,z.sets[i],0.,tol=TOL)
                rows.append(dict(route=i,u=u,v=v,k_kNm=pt[0],d_kNsm=pt[1],sector=j,Omega=om,omega=omega,
                     lo=lo,hi=hi,evals=n,leaves=len(bins),depth=int(max(bins[:,2])),
                     left=bins[0,0],right=bins[-1,1],gap=np.max(abs(bins[1:,0]-bins[:-1,1]))if len(bins)>1 else 0.))
            entries.extend(rows)
            p=max(rows,key=lambda x:x['lo'])
            j,omega,om=p['sector'],p['omega'],p['Omega']
            y=z.system[i][om];key=i,om,omega
            if key not in cache:cache[key]=iterative(y,omega,8)
            U,res,skew,n=cache[key]
            g=ports_at(y,omega,j-1,z.sets[i],U,*pt).gain
            checks.append(dict(route=i,u=u,v=v,k_kNm=pt[0],d_kNsm=pt[1],Omega=om,sector=j,omega=omega,
                              value=g,residual=res,symmetry=skew,iterations=n))
            print(stamp(),label,i,u,v,j,om,g,flush=True)
    write(root/'bands.csv',entries)
    write(root/'check.csv',checks)
    out,control=analyze(w,label)
    write(root/'comparison.csv',out);write(root/'active.csv',control)
    print(stamp(),label,'Checked',len(entries),'independent channel searches',flush=True)

def analyze(w,label):
    dest=w/'channel_results'/label
    for a,b in zip(read(w/'setpoint_results'/label/'geometry.csv'),read(dest/'geometry.csv'),strict=True):
        need(all(float(a[k])==float(b[k])for k in ('profile','x_m','e_m')),label+' geometry')
    _,low,high=refs(w,label)
    ref=(low,high)
    pts=state_map(w,label)
    bands=read(dest/'bands.csv');test=read(dest/'check.csv')
    need(len(bands)==162 and len(test)==18,'Channel counts')
    report=[];controls=[]
    for i in (0,1):
        data={};active={}
        for u,v in STATES:
            def which(r):return (int(r['route']),int(r['u']),int(r['v']))==(i,u,v)
            row=pts[u,v,i]
            selected=[r for r in bands if which(r)]
            check,=[r for r in test if which(r)]
            need(len(selected)==9,'All channels')
            values={}
            for r in selected+[check]:
                need(all(float(r[k])==float(row[k])for k in ('k_kNm','d_kNsm')),'Same setting')
            for r in selected:
                j=int(r['sector']);om=float(r['Omega'])
                values[om,j]=F(r['lo']),F(r['hi'])
                need(float(r['left'])==5 and float(r['right'])==9 and float(r['gap'])==0. and
                     5<=float(r['omega'])<=9 and 1.<=float(r['hi'])/float(r['lo'])<=1+TOL+1.e-12,'Band')
            need(set(values)==set(CHANNELS),'Channels')
            name=max(values,key=lambda k:values[k][0]);lo,up=values[name]
            hi=max(t[1]for t in values.values())
            runner=max(t[1]for k,t in values.items()if k!=name)
            need(max(lo,F(row['gain_low']))<=min(hi,F(row['gain_high'])),'Envelope intersection')
            first=max(selected,key=lambda r:F(r['lo']))
            need(all(first[k]==check[k] for k in ('Omega','omega','sector')) and
                 lo-F('1e-8')<=F(check['value'])<=up+F('1e-8') and
                 max(float(check[k])for k in ('symmetry','residual'))<1.e-10,'Pointwise independent check')
            active[u,v]=name if lo>runner else None
            data[u,v]=values
            controls.append(dict(case=label,route=str(i),u=str(u),v=str(v),Omega=first['Omega'],
                 sector=first['sector'],omega=first['omega'],lower=disp(lo),upper=disp(hi),
                 separation=disp(lo-runner),unique=str(int(lo>runner)),
                 lower_ppm=disp(1_000_000*(lo/high-1)),upper_ppm=disp(1_000_000*(hi/low-1))))
        for u,v in CORNERS:
            terms=separate(data,active,u,v)
            def tag(k):return '' if active[k]is None else '%g/%d'%active[k]
            r=dict(case=label,route=str(i),u=str(u),v=str(v),base=tag((0,0)),stiffness=tag((u,0)),
                   damping=tag((0,v)),both=tag((u,v)))
            for x in ('envelope','fixed','switch'):
                lo,hi=tuple(map(disp,ppm(terms[x],ref)))if x in terms else ('','')
                r[x+'_low_ppm']=lo;r[x+'_high_ppm']=hi
            report.append(r)
    return report,controls

def align(w,label):
    a,b=analyze(w,label)
    dest=w/'channel_results'/label
    need(a==read(dest/'comparison.csv')and b==read(dest/'active.csv'),label+' signed summaries')
    return a
def verify(w):
    align(w,'pilot')
    out=[r for m in FORMAL for r in align(w,m)]
    need(out==read(w/'channel_results/cases.csv'),'Pooled contrasts')
    print('Checked',len(out),'contrasts',sum(bool(r['both'])for r in out),'resolved corner maxima')

if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'channel')

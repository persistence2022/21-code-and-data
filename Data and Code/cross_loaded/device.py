import argparse
from pathlib import Path
from math import isclose
from itertools import product
import tempfile
from collections import defaultdict
from demands import (HERE,DATA,policy,delivered,systems,N,SPEEDS,CORNERS,LABELS,FAMILIES,TARGET,
                     np,norm,need,load,output,SCALE,LIMITS,TENSION,setlimits)
from port_basis import solve_physical

def matching(rows,**kw):
    return [x for x in rows if all(x[f]==v for f,v in kw.items())]

def one(rows,**kw):
    r,=matching(rows,**kw)
    return r

def compare(a,b,msg):
    need(isclose(float(a),float(b),rel_tol=1.e-10,abs_tol=1.e-12),(msg,a,b))

def read_rows(root):
    for name in ('bounds','witnesses','vertices','frequency','interpolation','limits'):
        a=load(root/(name+'.csv'))
        for row in a:
            for key in row:
                if key not in ('path','family','quantity','elastic_path','stroke_path','sector'):
                    row[key]=float(row[key])
        yield a

def inspect(root,cmd,H):
    b,w,v,f,r,u=read_rows(root)
    need((len(b),len(w),len(v),len(u))==(24,24,384,6),'Table sizes')
    st=defaultdict(list)
    for row in f:
        st[row['path'],row['Omega'],row['corner'],row['family']].append(row)
    channels=defaultdict(list)
    for row in r:
        need(0<row['port']<1,'Port contraction')
        for lab in LABELS:
            compare(row[lab+'_gap'],2*np.sqrt(2*H+1)*row['port']*row['rhs']*
                    row[lab+'_dual']/(1-row['port']),'Interpolation remainder')
        channels[row['path'],row['Omega'],row['sector']].append(row)
    need(len(st)==192 and len(channels)==18,'Covers')
    for tile in [*st.values(),*channels.values()]:
        need(tile[0]['left']==5. and tile[-1]['right']==9. and
             all(t['left']<t['right'] and t['gamma']<.95 and t['schur']>0. for t in tile)
             and all(t['right']==s['left']for t,s in zip(tile,tile[1:])),'Continuous carrier band')
    for path,speed,fam,label in product('PQ',SPEEDS,FAMILIES,LABELS):
        key=dict(path=path,Omega=speed,family=fam,quantity=label)
        table=matching(v,**key)
        a=one(b,**key)
        t=one(w,**key)
        gap=np.array([max(r[label+'_gap']for r in channels[path,speed,j])for j in 'CLU'])
        compare(a['remainder'],max(gap)if fam=='sector'else norm(gap),'Sector combination')
        compare(a['lower'],max(x['low']for x in table),'Lower')
        compare(a['upper'],max(x['high']for x in table)+a['remainder'],'Upper')
        compare(t['norm_load'],1,'Forcing norm')
        need(t['balance']<1.e-10 and t['reconstruction']<1.e-9,'Reconstruction')
        need(a['lower']*(1-1.e-9)<=t['amplitude']<=a['vertex_upper']*(1+1.e-9),'Attained peak')
        for vertex,x in enumerate(CORNERS):
            ent=one(table,corner=vertex)
            k,d,dm=delivered(cmd[path],x)
            compare(ent['k_kNm'],k,'Stiffness')
            compare(ent['d_kNsm'],d,'Damping')
            compare(ent['dm_ppm'],dm,'Inertance')
            tile=st[path,speed,vertex,fam]
            name='force'if label=='elastic'else 'stroke'
            for suffix in ('low','high'):
                compare(ent[suffix],max(y[name+'_'+suffix]for y in tile),'Band bound')
            need(0<ent['low']<=ent['high']<=(1+TARGET+1.e-12)*ent['low'],'Peak accuracy')
    for new,old in zip(setlimits(b),u,strict=True):
        for k,x in new.items():
            if isinstance(x,str):need(x==old[k],'Label')
            else:compare(old[k],x,'Allowance')
    print('Frequencies',len(f),'Remainder slabs',len(r),'Witness balance',max(a['balance']for a in w))
    return channels

def validate(cmd,channels,folder,model):
    trial,m,rv=model
    compare(trial.report['tension_N'],TENSION,'Pretension')
    result=[]
    for i,a in enumerate('PQ'):
        p=m.sets[i]
        for om,j in product(SPEEDS,range(3)):
            y=m.system[i][om]
            cells=channels[a,om,'CLU'[j]]
            for w,coords in [(6.609,(.15,-.61,.33,-.92)),(7.267,(-.39,.85,-.25,.50))]:
                r=next(t for t in cells if t['left']<=w<=t['right'])
                def solve(signs):
                    k,d,dm=delivered(cmd[a],signs)
                    z,_,_,err=solve_physical(y,p,p.mi*rv*(1+dm*SCALE),1000*k,1000*d,j,w)
                    need(max(err)<1.e-10,'Dynamic equilibrium')
                    return z[1:,0]
                weights=np.prod((1+np.array(CORNERS)*coords)*.5,axis=1)
                compare(sum(weights),1,'Interpolation weights')
                test=solve(coords)
                interp=sum(mass*solve(q)for mass,q in zip(weights,CORNERS))
                rem=np.sqrt(y.L)*norm(interp-test,axis=1)
                ratio=rem/np.array([r[t+'_gap']for t in LABELS])
                need(max(ratio)<=1.,'Interior enclosure')
                result.append(dict(path=a,Omega=om,sector='CLU'[j],carrier=w,
                                  centre_ppm=coords[0]*75,residual_ppm=coords[1]*25,
                                  dk_ppm=coords[2]*1000,dd_ppm=coords[3]*1000,
                                  elastic=rem[0],stroke=rem[1],force_fraction=ratio[0],travel_fraction=ratio[1]))
    folder.mkdir(parents=True,exist_ok=True)
    output(folder,'interior',result)
    print('Interior cases',len(result),'largest ratios',max(t['force_fraction']for t in result),max(t['travel_fraction']for t in result))


import math
def replay(root,tuning,folder,model):
    cmds=policy(tuning/'commands.csv')
    flags=load(tuning/'loaded_boxes.csv')
    limit=load(root/'limits.csv')
    g,z,rv=model
    result=[]
    for t in load(root/'witnesses.csv'):
        path=t['path']
        fam=t['family']
        om=float(t['Omega'])
        s=one(limit,path='both',family=fam)
        sb=one(flags,path=path)
        u=float(s['admitted_N'])
        beyond=math.ceil(float(s['input_N_upper'])*10)/10
        i='PQ'.index(path)
        p=z.sets[i]
        y=z.system[i][om]
        k,d,dm=delivered(cmds[path],CORNERS[int(t['corner'])])
        omega=float(t['omega'])
        psi=float(t['azimuth'])
        def amps(name,labels):
            return np.array([complex(float(t[name+j+'_re']),float(t[name+j+'_im']))for j in labels])
        sectors=amps('sector_','CLU')
        v=amps('blade','123')
        def solve(j,f=None):
            out,_,_,err=solve_physical(y,p,rv*p.mi*(1+dm*SCALE),1000*k,1000*d,j,omega,amplitudes=f)
            need(max(err)<1.e-10,'Three blade equilibrium')
            return out
        gains=np.array([norm(solve(j)[0])for j in range(3)])
        response=solve(0,v)
        tip=norm(response[0])
        convex=np.sum(abs(sectors)**2*gains**2)
        residual=abs(tip**2/convex-1)
        need(residual<1.e-10 and tip<=gains.max()*(1+1.e-10),'Squared gain')
        need(gains.max()<=float(sb['gain_upper']) and
             float(sb['gain_upper'])<=1.001*float(sb['ref_lo']),'Tip bound')
        elastic,stroke=response[1:,0]@np.exp(1j*psi*y.orders)
        acted=elastic if t['quantity']=='elastic'else stroke
        compare(abs(acted),t['amplitude'],'Attained response')
        need(u*abs(elastic)<=18000 and u*abs(stroke)<=5000,'At common input')
        result.append(dict(path=path,Omega=om,quantity=t['quantity'],family=fam,corner=t['corner'],
                           carrier=omega,azimuth=psi,tip_umN=tip,maximum_sector_umN=max(gains),
                           energy_relative=residual,admitted_N=u,elastic_N=u*abs(elastic),
                           travel_mm=u*abs(stroke)*.001,tension_min_N=TENSION-u*abs(elastic),
                           test_N=beyond,test_elastic_N=beyond*abs(elastic),check_N=624.5 if fam=="sector" else 374.8,
                           check_elastic_N=abs(elastic)*(624.5 if fam=="sector" else 374.8),
                           share_max=max(abs(v)**2)))
    for family in ('sector','combined'):
        lead=max((r for r in result if r['family']==family),key=lambda x:x['test_elastic_N'])
        print(family,lead)
        need(lead['test_elastic_N']>18000,'Input exceeds elastic allowance')
    folder.mkdir(parents=True,exist_ok=True)
    output(folder,'joint_response',result)
    print('Squared gain residual',max(r['energy_relative']for r in result))

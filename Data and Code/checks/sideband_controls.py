import csv
from pathlib import Path
from fractions import Fraction as Q
import sys
import tempfile
import numpy as np
from scipy.optimize import minimize_scalar
from sideband_test import enclose, keep, ppm, table, need, MODES, labels


def controls(data,n,h,work, orders=None, probes=None):

    from balance_rotor import OffsetMatch, Rotor, shared_configuration, ports_at, check_force, iterative
    case=f'n{n}_H{h}_T500'
    directory=Path(data)/'balance_results'/case
    pair=sorted([row for row in table(directory/'spring.csv')
                 if row['method']=='1' and row['owner']=='2'],key=lambda r:int(r['receiver']))
    need([q['receiver'] for q in pair]==['0','1'],'Retained setting')
    x=pair[0]
    fixed_tuple=tuple(float(x[name]) for name in ('k_kNm','d_kNsm'))
    omega=[float(q['omega']) for q in pair]
    need(all((float(r['k_kNm']),float(r['d_kNsm']),float(r['Omega']),int(r['sector'])) ==
             (*fixed_tuple,.75,1) for r in pair),'Fixed input, collective sector')
    waves=table(directory/'harmonics.csv')
    sub=work/case
    sub.mkdir()
    print('Assembling',case,flush=True)
    trial=OffsetMatch(Path(data),n//48).checked(500,sub)
    shared_configuration(trial.parameters)
    model=Rotor(trial,h,sub)
    memo={}
    def forced(i,freq,command=fixed_tuple):
        k,d=command
        need(command==(float(pair[i]["k_kNm"]),float(pair[i]["d_kNsm"])),"Command invariant")
        if (i,freq) in memo:
            return memo[i,freq]
        system=model.system[i][.75]
        U,e,sym,it=iterative(system,freq,r=8)
        need(max(e,sym)<1e-10,'Reassembled port')
        res=ports_at(system,freq,0,model.sets[i],U,k,d)
        info,force,u=check_force(system,freq,model.sets[i],k,d,res)
        need(info['reaction_error']<1.e-9,'Local mechanical balance')
        full={}
        for key,seq,scale in [('elastic',force,1),('u',u,10**6)]:
            full[key]={int(m):(scale*Q(str(float(w.real))),scale*Q(str(float(w.imag))))
                       for m,w in zip(system.orders,seq,strict=True)}
        if probes is not None:
            probes.append(dict(case=case, receiver=i, omega_rad_s=freq, k_kNm=x['k_kNm'], d_kNsm=x['d_kNsm'],
                               tip_um_per_N=float(res.gain), residual=float(e),
                               reciprocity=float(sym), reaction_error=float(info['reaction_error'])))
        memo[i,freq]=(float(res.gain),full)
        return memo[i,freq]

    error=0.
    for i,r in enumerate(pair):
        gain,spectrum=forced(i,omega[i])
        need(abs(gain/float(r['gain_um_per_N'])-1)<1e-9,'Tip gain reproduction')
        raw=[t for t in waves if labels(t)==labels(r)]
        for key,unit in [('elastic',1),('u',10**6)]:
            u=spectrum[key]
            need(len(u)==len(raw)==2*h+1,'Completeness of orders')
            a=[complex(*u[int(t['order'])])for t in raw]
            b=[unit*complex(float(t[key+'_Re']),float(t[key+'_Im']))for t in raw]
            error=max(error,float(np.linalg.norm(np.subtract(a,b))/np.linalg.norm(b)))
    print('Harmonic relative discrepancy',case,error,flush=True)
    need(error<1.e-9,'Archived complex amplitudes differ')
    ss=[]
    for i,w in enumerate(omega):
        fun=lambda t:forced(i,float(t))[0]
        width=.002
        loc=minimize_scalar(lambda x:-fun(w+x),bounds=(-width,width),method='bounded',
                            options={'xatol':2.e-9,'maxiter':60})
        need(loc.success and abs(loc.x)<.9*width,'Interior tip maximum')
        top=w+float(loc.x)
        need(fun(top)>=max(fun(w+v) for v in (-width,0,width))-1.e-10,'Local peak')

        other=top
        roots=[]
        for step in (.00010,.000025):
            ym,y0,yp=fun(other-step),fun(other),fun(other+step)
            dd=(ym-y0)+(yp-y0)
            need(dd<0,'Local concavity')
            move=step*.5*(ym-yp)/dd
            need(abs(move)<.45*step,'Local vertex')
            other+=move
            roots.append(other)
        need(abs(roots[0]-roots[1])<2e-6 and abs(top-other)<2e-6,'Local peak convergence')
        ss.append((top,*roots))
        print('Local carrier checks',case,i,omega[i],*ss[-1],flush=True)
    actions=dict(stored=omega,common_P=[omega[0]]*2,common_Q=[omega[1]]*2,
                 common_mid=[sum(omega)*.5]*2,bounded=[z[0]for z in ss],
                 quadratic_wide=[z[1] for z in ss],quadratic_narrow=[z[2]for z in ss])

    solutions={job:[forced(i,w)for i,w in enumerate(frequencies)]for job,frequencies in actions.items()}
    for i in [0,1]:
        high=solutions["bounded"][i][0]
        need(max(abs(solutions[job][i][0]-high) for job in ('quadratic_wide','quadratic_narrow'))<1.e-7,
             'Local gains must agree')
        need(all(v[i][0]>0 and v[i][0]<=high+1.e-7 for v in solutions.values()),'Local maximum query')
    output=[]
    for job,frequencies in actions.items():
        sol=solutions[job]
        if orders is not None:
            for i,(gain,waves) in enumerate(sol):
                for m,u in waves['u'].items():
                    force=waves['elastic'][m]
                    orders.append(dict(case=case, placement=job, receiver=i, order=m,
                        omega_rad_s=frequencies[i], k_kNm=x['k_kNm'], d_kNsm=x['d_kNsm'],
                        tip_um_per_N=gain, u_Re_m_per_N=float(u[0]/10**6),
                        u_Im_m_per_N=float(u[1]/10**6), elastic_Re=float(force[0]),
                        elastic_Im=float(force[1])))
        for mode in MODES:
            r=dict(case=case,placement=job,terms=mode,k_kNm=x['k_kNm'],d_kNsm=x['d_kNsm'],
                   speed_rad_s='.75',sector=1,carrier_P=frequencies[0],carrier_Q=frequencies[1],
                   tip_P_um_per_N=sol[0][0],tip_Q_um_per_N=sol[1][0])
            for key,field in [('elastic','force'),('u','stroke')]:
                ends=[]
                for i,(_,data_i) in enumerate(sol):
                    partial={n:q for n,q in data_i[key].items()if keep(mode,n)}
                    lo,hi,_,_=enclose(partial)
                    need(0<lo<hi,'Envelope interval')
                    ends.append((lo,hi))
                (p_low,p_high),(q_low,q_high)=ends
                r[field+'_low_ppm']=ppm(p_low,q_high,False)
                r[field+'_high_ppm']=ppm(p_high,q_low,True)
                r[field+'_larger']='P' if q_high<p_low else 'Q' if p_high<q_low else 'open'
            output.append(r)
    print('Carrier and component pairs',case,len(output),'harmonic solves',len(memo),flush=True)
    return output


def compute(data,plan=((384,6),(576,8),(768,8)), orders=None, probes=None):
    data=Path(data).resolve()
    base=Path(__file__).resolve().parents[1]/'numerical'
    if not (base/'balance_rotor.py').exists():
        base=data
    sys.path.insert(0,str(base))
    rows=[]
    with tempfile.TemporaryDirectory(prefix='fixed_carriers_')as p:
        for n,h in plan:
            rows.extend(controls(data,n,h,Path(p),orders,probes))
    return rows


if __name__ == '__main__':
    import argparse
    args=argparse.ArgumentParser(description='Test how attachment loads change at matched and locally refined carriers.')
    args.add_argument('data',type=Path)
    args.add_argument('out',type=Path)
    a=args.parse_args()
    out=a.out.resolve()
    need(out.is_dir() and not any(out.iterdir()) and not out.is_relative_to(a.data.resolve())
         and not out.is_relative_to(Path(__file__).resolve().parents[1]), 'Isolated results directory')
    orders,probes=[],[]
    pairs=compute(a.data,orders=orders,probes=probes)
    for filename,records in [('carrier_controls',pairs),('carrier_orders',orders),('carrier_probes',probes)]:
        with (out/(filename+'.csv')).open('x',encoding='utf-8-sig',newline='') as f:
            w=csv.DictWriter(f,list(records[0]))
            w.writeheader()
            w.writerows(records)


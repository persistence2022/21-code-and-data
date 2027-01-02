from pathlib import Path
import argparse, csv, itertools, os, sys, tempfile
for v in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[v]='1'
import numpy as np
from numpy.linalg import norm
B=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(B/'operating'),str(B/'cross_loaded')]
from port_basis import N, systems, Trial, solve_physical, load, change_order
from blade_solver import kinematics, drive, multiply_by_cosine, real_operator

def cases():
    signs=list(itertools.product((-1,1),repeat=4))
    for r in load(B/'loaded_tuning/loaded_channels.csv'):
        if float(r['lower'])>137.50:
            yield dict(probe='tip_'+r['sector'],speed=float(r['Omega']),carrier=float(r['carrier']),azimuth=0.,reading=int(r['c']),mass_ppm=int(r['dm']),common_k=int(r['dk']),common_d=int(r['dd']),origin=float(r['lower']))
    for r in load(B/'loaded_demand/results/witnesses.csv'):
        if r['path']=='P' and float(r['Omega'])==(1.27 if r['quantity']=='elastic' else .75):
            c,e,k,d=signs[int(r['corner'])]
            yield dict(probe=r['quantity']+'_'+r['family'],speed=float(r['Omega']),carrier=float(r['omega']),azimuth=float(r['azimuth']),reading=75*c,mass_ppm=75*c+25*e,common_k=1000*k,common_d=1000*d,origin=float(r['amplitude']))

def reduce(y,p,ratio,w,modes):
    t=Trial(y,p,ratio,0.,0.,modes)
    q,phi,_=kinematics(y.N)
    L=len(q)
    V=np.exp(1j*phi[:,None,None]*(q[:,None]+np.array([0,1,-1])))/np.sqrt(3.)
    T=np.zeros((2,L,3,3+3*L),complex)
    for j in range(3):
        a,b,nu=t.kernel(w,j)
        F=np.stack((a,b))
        T[:,:,j,j]=F[:,:,0]
        T[:,:,j,3:]=np.einsum('unm,km->unkm',F[:,:,2:],V[:,:,j].conj()).reshape(2,L,-1)
    R=np.einsum('inj,unjk->uink',V,T).reshape(2,3*L,-1)
    return R,nu

def evaluate(R,nu,p,mi,k,d):
    L=len(nu)
    c=p.kc+p.mc*nu**2
    z=c/(p.kc+k[:,None]+1j*nu*d[:,None]-(mi+2*p.mc)*nu**2)
    imp=(p.kc-2*p.mc*nu**2-c*z).ravel()
    Y,X=R
    a=np.linalg.solve(np.eye(3*L)+X[:,3:]*imp,X[:,:3])
    h=Y[:,:3]-Y[:,3:]@(imp[:,None]*a)
    return np.stack((h,p.kc*(1-z.ravel()[:,None])*a,1.e6*z.ravel()[:,None]*a)).reshape(3,3,L,3)

def gains(outputs,n,az):
    tips=outputs[0].reshape(-1,3)
    dev=np.exp(1j*n*az)@outputs[1:,0]
    ti=norm(tips,2)
    c=norm(tips,axis=0)
    fi,st=norm(dev,axis=1)
    return dict(tip=ti,cyclic_tip=max(c),separation_ppm=1.e6*max(0.,ti/max(c)-1),cyclic_force_mode='CLU'[abs(dev[0]).argmax()],cyclic_travel_mode='CLU'[abs(dev[1]).argmax()],elastic_sector=max(abs(dev[0])),elastic_combined=fi,stroke_sector=max(abs(dev[1])),stroke_combined=st)

def metrics():
    signs=list(itertools.product((-1000,1000),repeat=6))
    for s in signs:
        yield 'common' if len(set(s[:3]))==len(set(s[3:]))==1 else 'split',np.array(s[:3]),np.array(s[3:])

def params(case,commands,p,ratio):
    r,=[x for x in commands if x['path']=='P' and int(x['c'])==case['reading']]
    return ratio*p.mi*(1+case['mass_ppm']*1.e-6),1.e3*float(r['k']),1.e3*float(r['d'])


def direct(y,p,mi,k,d,w,j):
    H=y.N
    n,phi,C=kinematics(H)
    nu=w+y.om*n
    sq=nu**2
    L=len(n)
    tip,a,h=y.full_P.T
    G=np.ascontiguousarray(y.full_G)
    inv=1./(1.+(1j*y.alpha*nu-sq)[:,None]*y.full_mu)
    k=k[:,None]; d=d[:,None]
    coupling=p.kc+p.mc*sq
    z=coupling/(p.kc+k+1j*nu*d-(mi+2.*p.mc)*sq)
    imp=p.kc-2.*p.mc*sq-coupling*z
    u=a*inv
    tau=imp/(1.+imp*(u@a))
    def free(f):
        v=inv*f
        return v-((v@a)*tau)[...,None]*u
    b=free(h)
    W=C.reshape(3*L,L)*sq
    B=W.conj().T
    diag=p.KT+1j*p.CT*nu-p.MT*sq
    Z=np.diag(diag)-B@((b@h).reshape(-1,1)*W)
    transf=np.linalg.solve(Z,B)
    loads=np.zeros_like(b)
    loads[:,H]=drive(phi,j)[:,None]*tip
    q=np.zeros_like(b)
    tower=np.zeros_like(diag)
    rhs=loads
    for iteration in range(32):
        dq=free(rhs)
        dt=transf@(dq@h).ravel()
        dq+=(W@dt).reshape(3,L,1)*b
        q+=dq
        tower+=dt
        if norm(dq)<1.e-14*norm(q) and norm(rhs)<1.e-14*norm(tip):
            break
        rhs=C@real_operator(dq,G)
    cable=q@a
    stroke=cable*z
    force=p.kc*(cable-stroke)
    reaction=force-p.mc*sq*(2.*cable+stroke)
    blade=q/inv+reaction[...,None]*a-loads
    blade+=multiply_by_cosine(np.tile(-sq*tower,(3,1)),H)[...,None]*h
    blade-=multiply_by_cosine(real_operator(q,G),H)
    term=(k+1j*nu*d-sq*mi)*stroke-force-p.mc*sq*(cable+2.*stroke)
    hub=sq*multiply_by_cosine(q@h,H).sum(axis=0)
    res=max(norm(blade)/norm(tip),norm(term)/norm(force),norm(hub-diag*tower)/max(norm(hub),1.))
    if not np.isfinite(res) or res>1.e-10:
        raise ArithmeticError('Full system residual')
    return np.stack((1.e6*(q@tip),force,1.e6*stroke)),res

def save(path,rows):
    with path.open('x',newline='',encoding='utf-8')as g:
        writer=csv.DictWriter(g,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def run(folder,output):
    cmd=load(B/'loaded_tuning/commands.csv')
    trial,b,ratio=systems(N,folder,576,500,(8,))
    p=b.sets[0]
    out=[]
    selected=[]
    bands=[]
    keys=['k1','k2','k3','d1','d2','d3']
    quantities=['tip','cyclic_tip','elastic_sector','elastic_combined','stroke_sector','stroke_combined']
    for c in cases():
        y=b.system[0][c['speed']]
        mi,k,d=params(c,cmd,p,ratio)
        R,nu=reduce(y,p,ratio,c['carrier'],48)
        R2,_=reduce(y,p,ratio,c['carrier'],24)
        local=[]
        tag='tip' if c['probe'].startswith('tip') else c['probe']
        for kind,a,h in metrics():
            par=(nu,p,mi,k*(1+1.e-6*a),d*(1+1.e-6*h))
            z=gains(evaluate(R,*par),y.orders,c['azimuth'])
            z2=gains(evaluate(R2,*par),y.orders,c['azimuth'])
            e=max(abs(z[t]/z2[t]-1.) for t in quantities)
            local.append(dict(**c,design=kind,**dict(zip(keys,tuple(a)+tuple(h))),**z,relative_24_48=e))
        out.extend(local)
        common=max([r for r in local if r['design']=='common'],key=lambda x:x[tag])
        split=max([r for r in local if r['design']=='split'],key=lambda x:x[tag])
        gap=max(local,key=lambda x:x['separation_ppm'])
        if abs(common[tag]/c['origin']-1)>1.e-7:
            raise ArithmeticError('Symmetry check')
        for criterion,r in [('common',common),('split',split),('gap',gap)]:
            kactual=k*(1.+1.e-6*np.array([r[s] for s in keys[:3]]))
            dactual=d*(1.+1.e-6*np.array([r[s] for s in keys[3:]]))
            states=[]; residual=0.
            args=(y,p,mi,kactual,dactual)
            for j in range(3):
                v,err=direct(*args,c['carrier'],j)
                residual=max(residual,err)
                if criterion=='common':
                    u,_,_,_=solve_physical(y,p,mi,kactual[0],dactual[0],j,c['carrier'])
                    if norm(v-u)>1.e-10*norm(u):raise ArithmeticError('Reference solver')
                states.append(v)
            z=gains(np.stack(states,axis=-1),y.orders,c['azimuth'])
            err=max(abs(z[t]/r[t]-1.)for t in quantities)
            if err>1.e-8:raise ArithmeticError('Physical reconstruction')
            selected.append(dict(probe=c['probe'],test=criterion,solver_residual=residual,relative_48_full=err,
                **{s:r[s]for s in keys},**z))
            if c['probe']=='elastic_sector' and criterion!='gap':
                for order in (8,10,12):
                    y2=change_order(y,order)
                    u,err=direct(y2,p,mi,kactual,dactual,c['carrier'],'CLU'.index(z['cyclic_force_mode']))
                    force,stroke=abs(u[1:,0]@np.exp(1j*c['azimuth']*y2.orders))
                    bands.append(dict(test=criterion,H=order,sector=z['cyclic_force_mode'],force_N=624.4*force,stroke_mm=.6244*stroke,tip=norm(u[0]),input_N=18000/force,residual=err))
    if len(out)!=384 or len(selected)!=18 or len(bands)!=6:raise ArithmeticError('Incomplete probe set')
    save(output/'corners.csv',out)
    save(output/'directions.csv',selected)
    save(output/'orders.csv',bands)


def transfer_cases(output):
    from transfer import construct
    cmd=load(B/'loaded_tuning/commands.csv')
    caseset=load(output/'directions.csv')
    probes=[x for x in cases() if x['probe']=='elastic_sector']
    c,=probes
    selected=[r for r in caseset if r['probe']=='elastic_sector' and r['test']=='split'][0]
    keys=['k1','k2','k3','d1','d2','d3']
    dk=np.array([int(selected[m]) for m in keys[:3]])
    dd=np.array([int(selected[m]) for m in keys[3:]])
    mean_k,mean_d=np.full(3,dk.mean()),np.full(3,dd.mean())
    tests=list(metrics())+[('average',mean_k,mean_d),('only_k_split',dk,mean_d),('only_d_split',mean_k,dd)]
    results=[]
    for mesh in ['baseline','fixed','refit']:
        if mesh=='baseline':
            with tempfile.TemporaryDirectory()as tmp:
                trial,b,ratio=systems(N,Path(tmp),576,500,(8,))
        else:
            trial,b,ratio=construct(mesh,None)
        p=b.sets[0];y=b.system[0][c['speed']]
        mi,k,d=params(c,cmd,p,ratio)
        R,nu=reduce(y,p,ratio,c['carrier'],48)
        for idx,(kind,a,h) in enumerate(tests):
            kactual,dactual=k*(1.+1.e-6*a),d*(1.+1.e-6*h)
            F=evaluate(R,nu,p,mi,kactual,dactual)
            unit=drive(kinematics(y.N)[1],2)
            if abs(norm(unit)-1.)>1.e-13:raise ArithmeticError('Unit input')
            cyc=F[:,:,:,2]
            amps=np.exp(1j*y.orders*c['azimuth'])
            forces=624.4*abs(cyc[1]@amps)
            travels=.6244*abs(cyc[2]@amps)
            eq=rec=''
            if (np.array_equal(a,dk)and np.array_equal(h,dd))or kind!='split':
                direct_out,eq=direct(y,p,mi,kactual,dactual,c['carrier'],2)
                rec=max(norm(A-B)/norm(B) for A,B in zip(cyc,direct_out))
                if rec>1.e-8:raise ArithmeticError('Cyclic reconstruction')
                forces=624.4*abs(direct_out[1]@amps)
                travels=.6244*abs(direct_out[2]@amps)
            results.append(dict(mesh=mesh,H=y.N,profile=kind,index=idx,speed=c['speed'],carrier=c['carrier'],azimuth=c['azimuth'],
                                reading=c['reading'],mass_ppm=c['mass_ppm'],**dict(zip(keys,tuple(a)+tuple(h))),
                                **{f'force{j+1}_N':val for j,val in enumerate(forces)},
                                **{f'travel{j+1}_mm':val for j,val in enumerate(travels)},
                                norm_N=624.4,upper_tip_umN=norm(cyc[0]),residual=eq,reconstruction=rec))
        print(mesh,len(results),flush=True)
    save(output/'cyclic.csv',results)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('destination',type=Path)
    output=parser.parse_args().destination.resolve()
    if output.is_relative_to(B):raise ValueError('Use a new directory outside Data and Code')
    output.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory()as temp:
        run(Path(temp),output)
    transfer_cases(output)


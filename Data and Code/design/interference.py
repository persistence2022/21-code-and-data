from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from port_basis import *
from collections import defaultdict
def evaluate(case):
    (n,h,omega),entries=case
    yy,pp,pt=unloaded(n//48,h,[omega])
    rows=[]
    for i in (0,1):
        route='PQ'[i]
        y,p=yy[i,omega],pp[i]
        small=Trial(y,p,mm.rv,*pt,nm=16)
        for j in range(3):
            d={int(z['external']):z for z in entries if z['route']==route and z['sector']==sectorname(j)}
            need(len(d)==2,'Two loads')
            for b in (0,1):
                w=float(d[b]['carrier'])
                physical=[]
                residual=0.
                for a in (0,1):
                    ans,_,_,balance=solve_physical(y,p,p.mi*mm.rv,pt[0]*1000,pt[1]*1000,j,w,external=a)
                    residual=max(residual,max(balance))
                    physical.append(ans[0])
                x,z=physical
                direct=z-x
                A=norm(x)
                B=norm(z)
                U=norm(direct)
                den=A+B
                cross=2*np.vdot(x,direct).real/den
                square=U**2/den
                need(abs(cross+square-(B-A))<1.e-11,'Norm identity')
                B0,F,_,_=small.assemble(w,j,True)
                F[:,1]-=F[:,0]
                state=solve_banded((small.bw,small.bw),B0[small.Ib,small.cols],F,check_finite=False)
                xf=np.einsum('lma,m->al',state[small.conn,:],small.t)*1.e6
                phase=np.exp(1j*np.outer(np.arange(3)*(2*np.pi/3.),np.arange(-h,h+1)+(0,1,-1)[j]))/np.sqrt(3.)
                different=norm(direct-phase*xf[1])/A
                relative=norm(x-phase*xf[0])/A
                need(max(different,relative)<1.e-8 and residual<1.e-10,'Separate projection')
                need(abs(norm(physical[b])/float(d[b]['tip_um_N'])-1)<1.e-10,'Matched carrier')
                if not j:need(U<1.e-10,'Collective cancellation')
                shift=B-A
                diff_low=float(d[1]['lower'])-float(d[0]['upper'])
                diff_high=float(d[1]['upper'])-float(d[0]['lower'])
                rows.append(dict(n=n,H=h,Omega=omega,route=route,sector=sectorname(j),anchor=b,carrier=w,
                      paired=A,tip_only=B,direct=U,interference=cross,square=square,change=shift,
                      delta_lo=diff_low,delta_hi=diff_high,shift_lo=diff_low-shift,shift_hi=diff_high-shift,
                      relative=relative,direct_error=different,balance=residual))
    return rows
def compute(source,small=False):
    batch=defaultdict(list)
    for r in load(source/'loads.csv'):
        batch[int(r['n']),int(r['H']),float(r['Omega'])].append(r)
    cases=list(batch.items())
    if small:cases=[q for q in cases if abs(q[0][-1]-1.0425)<1.e-8]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        out=[z for t in pool.map(evaluate,cases)for z in t]
    save('interference.csv',out)
    for s in 'CLU':
        r=[t for t in out if t['sector']==s and 1.03<t['Omega']<1.11]
        print('Transition',s,len(r),flush=True)
        for col in ('interference','direct','square','shift_hi','shift_lo','relative','direct_error','balance'):
            xx=[t[col]for t in r]
            print(col,min(xx),max(xx),flush=True)
    need(len(out)==len(cases)*12,'Anchors')
if __name__=='__main__':compute(Path(sys.argv[1]).resolve(),'--small'in sys.argv)
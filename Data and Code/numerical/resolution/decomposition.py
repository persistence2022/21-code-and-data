from model import *
from operator_check import iterative
from concurrent.futures import ProcessPoolExecutor
from numpy.linalg import norm

def split(P,Q,index):


    delta_C=P.C-Q.C;delta_A=P.A-Q.A
    alpha=-(delta_C@P.Q@P.C.T+Q.C@Q.Q@delta_C.T)
    beta0=Q.C@Q.Q@delta_A@P.Q@P.C.T
    dH=P.H-Q.H
    dC=.5*(alpha+alpha.T);dA=.5*(beta0+beta0.T)
    gap=P.closed-Q.closed
    fullscale=norm(P.closed)+norm(Q.closed)
    residual=norm(gap-dC-dA-dH)/fullscale
    resolvent=norm(P.Q-Q.Q+Q.Q@delta_A@P.Q)/(norm(P.Q)+norm(Q.Q))
    def col(z):return z[:,index]*1.e6
    x=P.response;y=Q.response
    chord=(x+y)/(norm(x)+norm(y))
    def signed(v):return float(np.vdot(chord,v).real)
    def contributions(a,b):return signed(col(a)),signed(col(b))
    c,a=contributions(dC,dA)
    h=signed(col(dH))
    ydiff=P.gain-Q.gain


    cfirst=-P.C@Q.Q@P.C.T+Q.C@Q.Q@Q.C.T
    alast=P.C@(Q.Q-P.Q)@P.C.T
    afirst=Q.C@(Q.Q-P.Q)@Q.C.T
    clast=-P.C@P.Q@P.C.T+Q.C@P.Q@Q.C.T
    c1,a2=contributions(cfirst,alast)
    c2,a1=contributions(clast,afirst)
    assert max(norm(gap-cfirst-alast-dH),norm(gap-afirst-clast-dH))<fullscale*1e-9
    change=norm(x-y-col(dH+dC+dA))/(P.gain+Q.gain)
    closure=max(abs(ydiff-h-u-v)for u,v in [(c,a),(c1,a2),(c2,a1)])/(P.gain+Q.gain)
    assert max(closure,change,residual,resolvent,norm(dH)/fullscale)<1.e-9
    def center(z):return z[index,index]*1.e9
    def side(z):return norm(np.delete(z,index))**2/norm(z)**2
    result=dict(P_um_N=P.gain,Q_um_N=Q.gain,delta_um_N=ydiff,C_um_N=c,A_um_N=a,
        C_first=c1,C_last=c2,A_first=a1,A_last=a2,H_um_N=h,
        C_order_mean=.5*(c1+c2),A_order_mean=.5*(a1+a2),
        cancellation=1.-abs(c+a)/max(1.e-100,abs(c)+abs(a)),
        p_side_energy=side(x),q_side_energy=side(y),
        matrix_residual=residual,resolvent=resolvent,vector_residual=change,gain_residual=closure,
        H_invariance=norm(dH)/fullscale,other_condensation=max(P.discrepancy,Q.discrepancy))
    for key,item in (('A_P',P.A),('A_Q',Q.A),('C_P',P.C),('C_Q',Q.C),('H',P.H)):
        result[key+'_real_nm_N']=center(item).real;result[key+'_imag_nm_N']=center(item).imag
    size=len(x)
    parts=[]
    for l in range(size):
        item=dict(order=l-index,P_re=x[l].real,P_im=x[l].imag,Q_re=y[l].real,Q_im=y[l].imag)
        for label,mat in [('C',dC),('A',dA),('H',dH)]:
            value=col(mat)[l]
            item[label+'_re']=value.real;item[label+'_im']=value.imag
            item[label+'_signed']=(np.conj(chord[l])*value).real
        parts.append(item)
    assert abs(sum(z['C_signed']for z in parts)-c)<1.e-9
    assert abs(sum(z['A_signed']for z in parts)-a)<1.e-9
    return result,parts

def unit():

    rng=np.random.default_rng(215021)
    def sym():
        x=rng.normal(size=(5,5))+1j*rng.normal(size=(5,5))
        return (x+x.T)*.02
    H=sym()
    D=np.diag(1.+1j*rng.normal(size=5))
    def sample(A,C):
        R=np.linalg.solve(np.eye(5)+D@A,D)
        G=H-C@R@C.T
        return NS(A=A,C=C,H=H,Q=R,closed=G,response=G[:,2]*1.e6,gain=norm(G[:,2])*1.e6,discrepancy=0.)
    worst=0.
    for i in range(120):
        P=sample(sym(),sym()+np.triu(sym()))
        Q=sample(sym()if i%3 else P.A,sym()if i%3!=1 else P.C)
        u,v=split(P,Q,2);r,_=split(Q,P,2)
        if i%3==0:assert u['A_um_N']==0.
        if i%3==1:assert u['C_um_N']==0.
        worst=max(worst,u['matrix_residual'],u['gain_residual'],u['vector_residual'])
        for k in ('A_um_N','C_um_N'):assert abs(u[k]+r[k])<1.e-8
    print('Complex matrix identities',worst,flush=True)

def case(task):
    home,div,h,k,d,idx,om,j,w0,freq=task
    pair=locked(home,div)
    p=params(sr.params(home,5),pair,'length')
    channels=[bc.Energy(pair.b,om,4,h,r['base'])for r in pair.paths]
    result=[];harm=[];start=tic()
    for w in freq:
        z=[];stats=[]
        for i,y in enumerate(channels):
            U,e,r,n=iterative(y,w,r=8)
            z.append(ports_at(y,w,j,p[i],U,k,d));stats.append([e,r,n])
        raw,detailed=split(*z,h)
        header=dict(target=idx,Omega=om,sector=j+1,omega=w,witness=int(w==w0),k_kNm=k,d_kNsm=d)
        result.append(dict(**header,**raw,max_residual=max(t[0]for t in stats),max_symmetry=max(t[1]for t in stats),
                       fallbacks=sum(t[2]==0 for t in stats)))
        if w==w0:harm.extend([dict(**header,**line)for line in detailed])
    print('Sweep',idx,len(result),'elapsed',round(tic()-start,2),flush=True)
    return result,harm

def run(home,dest,small,workers):
    unit()
    div,h=(8,6)if small else (12,8)
    folder=home/'anchor_results'/'locked'/('primary'if small else'refined')
    table0=[r for r in records(folder/'transfer.csv')if int(r['owner'])==2 and int(r['method'])==0]
    assert len(table0)==2
    tasks=[]
    for r in table0:
        k,d,om,w=[float(r[t])for t in ('k_kNm','d_kNsm','Omega','omega')]
        j=int(r['sector'])-1;idx=int(r['receiver'])
        freq=np.unique(np.r_[np.linspace(5.,9.,3 if small else 161),w])
        for group in np.array_split(freq,1 if small else 4):tasks.append((home,div,h,k,d,idx,om,j,w,group))
    if workers==1:out=list(map(case,tasks))
    else:
        with ProcessPoolExecutor(max_workers=min(len(tasks),workers))as pool:out=list(pool.map(case,tasks))
    trace=sum((s[0]for s in out),[])
    anchors=[r for r in trace if r['witness']==1]
    parts=sum((s[1]for s in out),[])
    assert len(parts)==(2*h+1)*2
    for line,r in zip(anchors,table0):
        key='P_um_N'if int(r['receiver'])==0 else 'Q_um_N'
        assert float(r['gain_low'])-1e-8<=line[key]<=float(r['gain_high'])+1e-8
        print('Contributions',*[line[q]for q in ('target','delta_um_N','C_um_N','A_um_N','cancellation')])
    save(dest,'port_sweep',trace);save(dest,'port_witness',anchors);save(dest,'harmonics',parts)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv,int(sys.argv[3]))


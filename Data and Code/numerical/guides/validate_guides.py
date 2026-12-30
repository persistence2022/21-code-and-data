from mechanics import np,actions,length_difference,values,protocol,product,beta,mm,basis,inverse_tests,make,eps,geo,sr
from pathlib import Path
import sys,tempfile
def elementary():


    x=np.array([0.,.4,2.3,3.5,6.])
    a=actions(x,np.ones_like(x)*.45)
    assert abs(a.M[-1]-.45)<1.e-15 and np.max(abs(a.F[:,1]))==0
    taper=.2*(6.-x);a=actions(x,taper)
    assert np.linalg.norm(a.F[1:-1])<1.e-14 and abs(a.F[-1,1]-.2/np.hypot(1.,.2))<1.e-14
    u,v=values(x,[0.,.33,1.2,2.3,5.4,6.])
    d=np.array([.0,.33,1.2,2.3,5.4,6.])
    for power in (2,3):
        Y=np.stack([x**power,power*x**(power-1)],axis=1).ravel()[2:]
        np.testing.assert_allclose(u@Y,d**power,atol=1.e-13,rtol=1.e-13)
        np.testing.assert_allclose(v@Y,power*d**(power-1),atol=1.e-13,rtol=1.e-13)


    k=np.full_like(x,3.);ones=k/3
    assert abs(product(x,6-x,6-x,k)-24)<1.e-14
    assert abs(product(x,6-x,ones,k)-6)<1.e-14
    assert abs(product(x,ones,ones,k)-2)<1.e-14
    for m,e in [([0.,0.],[0.,.1]),([0.,1.],[0.,np.inf]),([1.,0.],[1.,1.])]:
        try:actions(m,e)
        except ValueError:pass
        else:raise AssertionError('Invalid cable accepted')


    a=actions([0.,3.,7.],[3.,3.,0.])
    np.testing.assert_allclose(a.F[1],[-.2,-.6],atol=1.e-15)
    assert abs(a.M[1]-.6)<1.e-15

def fd(x,e,rng,case,role,count):
    a=actions(x,e);P=np.column_stack([x,e]);mid=.5*(P[1:]+P[:-1])
    expanded=np.empty((2*len(x)-1,2));expanded[::2]=P;expanded[1::2]=mid
    z=actions(*expanded.T)
    assert np.max(np.abs(z.F[::2]-a.F))<1.e-12
    assert np.max(np.abs(z.F[1::2]))<1.e-12
    assert np.max(abs(a.F.sum(0)))<eps
    assert abs(x@a.F[:,1]+a.M.sum())<eps
    rows=[]
    for r in range(count):
        u=rng.normal(size=len(x));theta=rng.normal(size=len(x))*.1
        if r==0:u=x;theta=np.ones(len(x))
        if r==1:u=np.ones(len(x));theta=np.zeros(len(x))
        expected=a.F[:,1]@u+a.M@theta
        if r<=1:assert abs(expected)<eps
        characteristic=max(1.,np.abs(a.F[:,1]*u).sum()+np.abs(a.M*theta).sum())
        for step in (1.e-3,1.e-4,1.e-5):
            measured=length_difference(x,e,u,theta,step)
            err=abs(measured-expected)/characteristic
            rows.append(dict(case=case,role=role,sample=r,h=step,work=expected,geometric=measured,
                scale=characteristic,scaled_error=err))
            if step==1.e-5:assert err<protocol['derivative_tolerance'],rows[-1]
    return rows

def modules(dest):
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=True)
    elementary()
    rng=np.random.default_rng(protocol['seed'])
    rows=[]
    for q in range(16):
        x=np.r_[0.,np.cumsum(rng.uniform(.5,4.,size=10))]
        e=rng.uniform(-1.3,1.3,size=len(x))
        rows.extend(fd(x,e,rng,'irregular',q,8))
    mm.dump(dest,'module_difference',rows)
    print('Uniform beam, rigid motion, guide forces, moment, inactive collinear inserts checked.')
    print('Worst scaled direct difference at 1e-5',max(z['scaled_error']for z in rows if z['h']==1e-5))
    s=basis(5,protocol['pilot'][0])
    inv=inverse_tests(s)+inverse_tests(basis(10,protocol['pilot'][0]))
    mm.dump(dest,'module_straight',inv)
    print('Positive static projection checked on both meshes with',len(inv),'inversions.')
    for name in protocol['cases']:
        pair=make(s,name)
        print(name,'beta / static pair',[(p['record']['beta'],p['record']['Caa'],p['record']['Cta'])for p in pair.paths])
if __name__=='__main__':modules(sys.argv[1])


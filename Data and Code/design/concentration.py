from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from coherent import *
from sizing import evaluate
from scipy.optimize import minimize
def unit():
    rng=np.random.default_rng(225119)
    v=rng.normal(size=(3,30))+1j*rng.normal(size=(3,30))
    v[:,:4]=np.array([[1,0,0],[0,0,0],[1,1,1],[0,1,1]]).T
    tests=[]
    for c in [1./np.sqrt(3.),.58,.60,.70,1./np.sqrt(2.),.80,.90,.975,1.]:
        best=restricted(v,c)
        for i,h in enumerate(v.T):
            w=fractions(h,c)
            b=abs(w@h)
            need(abs(b-best[i])<2.e-13 and abs(norm(w)-1)<1.e-13,'Support formula')
            if c==1.:need(abs(b-norm(h))<1.e-13,'Euclidean norm')
            if c==1./np.sqrt(3.):need(abs(b-sum(abs(h))/np.sqrt(3.))<1.e-13,'Equal amplitudes')
            if c in (.60,.70,.80,.90,.975):
                fit=minimize(lambda u:-np.dot(u,abs(h)),np.ones(3)*.55,jac=lambda u:-abs(h),method='SLSQP',bounds=[(0.,c)]*3,
                    constraints=[dict(type='ineq',fun=lambda u:1-np.dot(u,u),jac=lambda u:-2*u)],options=dict(ftol=1.e-12,maxiter=250))
                need(abs(b+fit.fun)<1.e-7 and np.dot(fit.x,fit.x)<1+1.e-7,'Allocation check')
                tests.append(abs(b+fit.fun))
    print('Support checks',len(tests),max(tests),flush=True)
def cases(small=False):
    if small:return [(576,500,[(8,'retain',i,om)for i in [0,1]for om in [.75,1.,1.27]])]
    return [(n,t,None)for n in (384,576,768)for t in (100,500)]
def worker(q):
    group,cap=q
    rows,rec=calculate((*group,cap))
    for v in rec:
        act=max(abs(v['blade'+str(i)+'_re']+1j*v['blade'+str(i)+'_im'])for i in (1,2,3))
        need(act<=cap+3.e-13,'Amplitude')
        v['largest']=act
    return rows,rec
def batch(source,small):
    unit()
    radii=[600,700,800,900,975]if not small else[600,800]
    inputs=cases(small)
    tasks=[(v,r/1000.)for r in radii for v in inputs]
    groups=defaultdict(list)
    with ProcessPoolExecutor(max_workers=min(jobs(),len(inputs)*len(radii)))as pool:
        for arg,data in zip(tasks,pool.map(worker,tasks),strict=True):
            r=round(1000*arg[1]);groups[r].append(data)
    for v,parts in groups.items():
        stem='cap'+str(v)
        records=list(itertools.chain.from_iterable(b for a,b in parts))
        leaves=list(itertools.chain.from_iterable(a for a,b in parts))
        save(stem+'_bands.csv',leaves)
        save(stem+'_peaks.csv',records)
        save(stem+'_limits.csv',summary(records,small))
        print(stem,len(records),len(leaves),max(t['upper']/t['lower']-1 for t in records),flush=True)
        if not small:evaluate(stem)
    if not small:order(radii,source)
def order(radii,source):
    earlier=None
    table=[]
    for tag,limit in [('equal',1/np.sqrt(3.))]+[('cap'+str(v),v/1.e3)for v in radii]+[('combined',1.)]:
        folder=source if tag in ('equal','combined')else D
        dataset=load(folder/(tag+'_limits.csv'))
        need(len(dataset)==98,'Load table')
        for j,r in enumerate(dataset):
            if earlier:
                a=earlier[j]
                need(all(r[k]==a[k]for k in ['case','command','external']),'Cases')
                need(all(float(r[z+'_lo'])>=float(a[z+'_hi'])for z in METRIC),'Amplitude nesting')
            row=dict(cap=limit,**r)
            table.append(row)
        earlier=dataset
    save('concentration.csv',table)
if __name__=='__main__':batch(Path(sys.argv[1]).resolve(),'--small'in sys.argv)

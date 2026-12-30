from pathlib import Path
import numpy as np,sys,csv
from cycle_check import BASE
from floquet_grid import check
def records(folder,name):
    with (folder/(name+'.csv')).open(encoding='utf8') as file:return list(csv.DictReader(file))
def run(folder,smoke=False):
    folder=Path(folder)
    params={int(p['MW']):{s:float(x) for s,x in p.items()} for p in records(folder,'rotors')}
    cases=[]
    for r in records(folder,'new_grids'):
        if int(r['N'])==8:
            cases.append([1,float(r['MW']),float(r['ratio']),float(r['id']),float(r['Omega']),float(r['k']),float(r['d']),0,0,0])
    for r in records(folder,'stationary_check'):
        cases.append([2,5,float(r['ratio']),-int(r['method']),float(r['Omega']),float(r['k']),float(r['d']),0,0,0])
    data=np.loadtxt(BASE/'input'/'candidates.csv',delimiter=',',skiprows=1)
    for r in records(folder,'amplitude'):
        if int(r['N'])!=7:continue
        j=int(r['id']);eps=float(r['epsilon'])
        change=[eps,-eps/2,-eps/2] if int(r['pattern'])==1 else [eps,0,0]
        cases.append([3,5,float(r['ratio']),j,float(r['Omega']),*data[j-1,1:],*change])
    X=np.array(cases);out=[]
    for tag,par in params.items():
        a=X[X[:,1]==tag]
        p=[par[k]for k in ['M','K','S','G','H','C']]
        for om in np.unique(a[:,4]):
            b=a[a[:,4]==om]
            for start in range(0,len(b),256):
                y=b[start:start+256];ds=np.c_[y[:,2]*par['mi'],y[:,5:7]]
                test=[check(p,om,ds,y[:,7:],n,par)for n in [256,512]]
                out.extend(np.c_[y,*test,abs(test[1]-test[0])])
    a=np.asarray(out)
    np.savetxt(folder/'more_stability.csv',a,delimiter=',',comments='',fmt='%.17g',header='family,MW,ratio,id,Omega,k,d,delta1,delta2,delta3,rho256,rho512,abs_change')
    print('Stability on additional cases',len(a),a[:,-2:].max(axis=0))
    assert np.max(a[:,-2])<1 and np.max(a[:,-1])<.0005
if __name__=='__main__':run(sys.argv[1] if len(sys.argv)>1 else BASE/'results','--smoke' in sys.argv)

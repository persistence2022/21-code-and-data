import sys,csv
from pathlib import Path
import numpy as np
from cycle_check import BASE,cycle,direct,independent_projection
def run(folder):
    folder=Path(folder)
    def table(name):return list(csv.DictReader((folder/(name+'.csv')).open(encoding='utf8')))
    x=table('grid_smoke')
    records=[]
    assert len(x)==12 and len(table('mixed_smoke'))==30
    for r in x:
        om,mi,k,d,w,ref=[float(r[key])for key in ['Omega','inertance','k','d','omega_worst','worst']]
        g=direct(independent_projection(),om,mi,k,d,w,3)[0]
        records.append([om,k,d,ref,g,abs(ref/g-1)])
    assert max(r[-1]for r in records)<1e-9
    np.savetxt(folder/'smoke_check.csv',records,delimiter=',',header='Omega,k,d,sector,direct,error',fmt='%.17g',comments='')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(4,2.8),layout='constrained')
    ax.plot(np.arange(len(x))+1,[r[-3]for r in records],marker='o',mfc='none')
    ax.set(xlabel='Diagnostic combination',ylabel='Gain (µm/N)')
    fig.savefig(folder/'smoke.pdf',metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'});plt.close(fig)
    for key in ['new_grids','gravity_beam','ports_grid','modal_response','stationary_check','amplitude','library_demand','more_stability']:
        assert len(table(key))>0
    print('Reduced end-to-end check passed, 12 spectral comparisons and vector PDF')
if __name__=='__main__':run(sys.argv[1])

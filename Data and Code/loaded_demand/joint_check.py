from pathlib import Path
import argparse
import tempfile
import math
from demands import DATA,HERE,SCALE,CORNERS,load,output,policy,need,delivered,systems,N,np,norm,TENSION
from demand_check import one,compare
from port_basis import solve_physical

def replay(root,tuning,folder):
    cmds=policy(tuning/'commands.csv')
    flags=load(tuning/'loaded_boxes.csv')
    limit=load(root/'limits.csv')
    with tempfile.TemporaryDirectory()as temp:
        g,z,rv=systems(N,Path(temp),576,500,(8,))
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
                           test_N=beyond,test_elastic_N=beyond*abs(elastic)))
    for family in ('sector','combined'):
        lead=max((r for r in result if r['family']==family),key=lambda x:x['test_elastic_N'])
        print(family,lead)
        need(lead['test_elastic_N']>18000,'Input exceeds elastic allowance')
    folder.mkdir(parents=True,exist_ok=True)
    output(folder,'joint_response',result)
    print('Squared gain residual',max(r['energy_relative']for r in result))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--source',type=Path,default=HERE/'results')
    parser.add_argument('--tuning',type=Path,default=DATA/'loaded_tuning')
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    if args.output.resolve().is_relative_to(DATA):raise ValueError('Use a separate destination')
    replay(args.source,args.tuning,args.output)


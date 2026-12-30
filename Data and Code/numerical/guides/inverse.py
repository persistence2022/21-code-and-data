from mechanics import basis,inverse_tests,np,protocol as c,beta,make,mm,line,actions,values
from solve_pair import readouts
from pathlib import Path
import sys

def calculate(out):
    data=[];theory=[];controls=[]
    for mw in [5,10]:
        for n in [2,4,c['primary'][0],c['refine'][0]]:
            s=basis(mw,n)
            data.extend(inverse_tests(s))
            for kind,triple in [('FE',s.FE),('integral',s.integral)]:
                tt,tz,zz=triple
                theory.append(dict(MW=mw,div=n,model=kind,span=s.L,rho=s.rho,
                    static_slope_over_tip=s.rho+tz/tt,contrast=tz/tt,tt=tt,tz=tz,zz=zz,
                    minimum_derivative=2*beta*tz,
                    dimensionless_margin=tz*s.L/tt))
            if mw==5:
                for tip in [0.,beta/s.rho]:
                    for count in [0,1,2,4,8,16,32]:
                        x=np.linspace(0.,s.L,count+2)
                        e=line(tip,s.rho,s.L,x);a=actions(x,e)
                        u,v=values(s.mesh,x)
                        v1=s.U.T@(u.T@a.F[:,1]+v.T@a.M)
                        ctrl=beta*s.t+tip*s.z
                        controls.append(dict(div=n,tip=tip,interior=count,
                           change=np.linalg.norm(v1-ctrl)/np.linalg.norm(ctrl),
                           support=float(np.max(np.linalg.norm(a.F[1:-1],axis=1),initial=0.))))
    mm.dump(out,'inversion',data)
    mm.dump(out,'slope',theory)
    mm.dump(out,'collinear',controls)
    print(len(data),'inversions. Maximum normalized error',max(v['normalized_error']for v in data))
    print(len(controls),'subdivisions. Largest relative change',max(v['change']for v in controls))
if __name__=='__main__':calculate(Path(sys.argv[2]))


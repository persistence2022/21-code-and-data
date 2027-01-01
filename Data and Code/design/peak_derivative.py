from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parent))
from information import need,save,mm,geometry,R,E,POLICIES,RADII,optimizer
from joint import load,scenario,CutSet,norm,solve_physical

def derivative(kernel,kd,u):
    k,d=kd
    x=kernel
    den=1000*(k+1j*d*x.nu)+x.c-(x.inertia*(1.+1.e-6*u)+2*x.m)*x.sq
    Z=x.un-x.coupl/den
    dz=-1.e-6*x.inertia*x.sq*x.coupl/den**2
    A=x.id+Z[:,:,None]*x.v[:,:,2:]
    f=np.linalg.solve(A,-Z[:,:,None]*x.v[:,:,:1])
    g=x.u[:,:,:1]+x.u[:,:,2:]@f
    y=x.v[:,:,:1]+x.v[:,:,2:]@f
    df=np.linalg.solve(A,-dz[:,:,None]*y)
    return np.vdot(g,x.u[:,:,2:]@df).real/norm(g)

def local(t):
    b=int(t['b'])
    path=t['policy']
    method='common' if path=='shared'else 'P'
    x=np.array([float(t[k])for k in ('proposal_k','proposal_d')])
    jets=[]
    for v,div in enumerate((12,16)):
        m=geometry(div)
        i,(om,j),(ek,ed,u)=scenario(R-b,b,method,v,E)
        w=float(t['omega'+str(v+1)])
        need(u==R-(0 if v else 2*b),'Measurement at the upper endpoint')
        p=m.p[i]
        adj=1.+np.array([ek,ed])*1.e-6
        kd=x*adj
        kernel=CutSet([(m.s[i,om,j],w)])
        g,gx=kernel.g(kd,0,True,mass=u)
        scale=1.e6/m.ref[1]
        dm=scale*derivative(kernel,kd,u)
        grad=scale*gx[0]*adj
        def at(offset):
            ans,_,_,err=solve_physical(m.y[i,om],p,p.mi*mm.rv*(1.+(u+offset)*1.e-6),kd[0]*1000.,kd[1]*1000.,j,w,external=0)
            need(max(err)<1.e-9,'Direct derivative response')
            return norm(ans[0])
        def centered(h):return scale*(at(h)-at(-h))/(2*h)
        coarse,fine=centered(1.),centered(.5)
        reference=(4*fine-coarse)/3.
        need(abs(g[0]-at(0.))<2.e-7 and abs(dm-reference)<5.e-5,'Port and direct sensitivity')
        jets.append(dict(policy=path,b=b,n=m.n,sector='CU'[v],path='PQ'[i],Omega=om,omega=w,dk=ek,dd=ed,dm=u,
                     value_ppm=scale*g[0]-1.e6,gk=grad[0],gd=grad[1],sensitivity=dm,half=fine,unit=coarse,direct=reference,
                     difference=abs(dm-reference)))
    a,z=jets
    da,dz=[np.array([q['gk'],q['gd']])for q in jets]
    w=norm(dz)/(norm(da)+norm(dz))
    defect=norm(w*da+(1-w)*dz)/max(norm(da),norm(dz))
    slope=-2.*w*a['sensitivity']
    mismatch=abs(a['value_ppm']-z['value_ppm'])
    need(defect<1.e-6 and mismatch<.001 and 0<w<1,'Equioscillation')
    ans=dict(policy=path,b=b,c=R-b,collective_share=w,gradient_residual=defect,equal_error_ppm=mismatch,
             sensitivity=a['sensitivity'],slope=slope)
    if 0<b<R:
        def val(radius):
            _,gain,_,model,_=optimizer('both',method,E,radius,R-radius)
            return gain/model.ref[1]
        h=.25
        ratio=1.e6*(val(b+h)-val(b-h))/(2*h)
        ans.update(rebalanced=ratio,error=abs(ratio-slope))
        need(abs(ratio-slope)<5.e-4,'Balanced slope')
    else:ans.update(rebalanced='',error='')
    print(path,b,'Weight',w,'Slope',slope,'Deviation',ans['error'],flush=True)
    return ans,jets

def sweep(src):
    data=load(src/'policy_ends.csv')
    cases=[t for t in data if int(t['c'])>=0 and t['path']!='Q']
    need(len(cases)==len(RADII)*len(POLICIES),'Decision cases')
    pairs=[local(t)for t in cases]
    save('control_slopes.csv',[a for a,q in pairs])
    save('control_derivatives.csv',[v for a,q in pairs for v in q])
if __name__=='__main__':sweep(Path(sys.argv[1]).resolve(strict=True))

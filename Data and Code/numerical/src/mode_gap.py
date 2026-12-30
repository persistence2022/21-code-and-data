from pathlib import Path
import sys, csv
import numpy as np
from scipy.optimize import brentq
from cycle_check import BASE,independent_projection,direct

F=np.exp(2j*np.pi/3*np.outer(np.arange(3),[0,1,-1]))/np.sqrt(3)
def run(folder):
    folder=Path(folder)
    p=independent_projection()
    opts=list(csv.DictReader((folder/'speed_sweep.csv').open(encoding='utf-8')))
    z=next(r for r in opts if float(r['ratio'])==1.07 and int(r['method'])==3 and abs(float(r['Omega'])-1.27)<1e-8)
    k,d=float(z['k']),float(z['d'])
    mi=82912.09757158830*1.07
    dh=np.array([1.,-.5,-.5])
    def calc(w,eps=0,mask=dh,om=1.27):
        T=direct(p,om,mi,k,d,w,8,hetero=eps*mask,matrix=True)@F
        return T.conj().T@T
    def diff(w,i,j):
        diag=calc(w).diagonal().real
        return diag[i]-diag[j]
    rows=[]
    points=[]
    crossings=[]
    vals=np.linspace(5.,9.,401)
    Y=np.array([calc(w).diagonal().real for w in vals])
    win=np.argmax(Y,axis=1)
    for l in np.where(np.diff(win)!=0)[0]:
        i,j=win[l],win[l+1]
        r=brentq(diff,vals[l],vals[l+1],args=(i,j),xtol=1e-13)
        e=calc(r).diagonal().real
        crossings.append([r,i+1,j+1,*np.sqrt(e)])
    assert crossings
    np.savetxt(folder/'mode_crossings.csv',crossings,fmt='%.17g',delimiter=',',comments='',header='omega,from,to,collective,lower,upper')
    top=max(crossings,key=lambda z:max(z[3:]))
    w0=float(z['omega_worst'])
    for case,w in enumerate((w0,top[0],top[0]+.01),1):
        H,der=direct(p,1.27,mi,k,d,w,8,derivative=dh)
        H=H@F;der=der@F
        Q=H.conj().T@H
        B=der.conj().T@H+H.conj().T@der
        q=Q.diagonal().real
        u=np.argsort(q)[::-1]
        a,b,c=u
        gap=(q[a]-q[b])/q[a]
        if case==2:
            assert gap<1e-8
            order=1
            J=B[np.ix_(u[:2],u[:2])]
            coefficient=(np.linalg.eigvalsh(J)[-1]-max(J.diagonal().real))/(2*q[a])
        else:
            order=2
            coefficient=sum(abs(B[j,a])**2/(q[a]-q[j]) for j in u[1:])/(2*q[a])
        points.append([case,w,gap,order,coefficient,max(abs(B.diagonal()))/q[a],*np.sqrt(q)])
        for e in (1e-6,2e-6,5e-6,1e-5,2e-5,5e-5,.0001,.0002,.0005,.001,.002,.005,.01,.02,.05):
            Qm=calc(w,e)
            diag=Qm.diagonal().real
            jm=np.sqrt(np.linalg.eigvalsh(Qm)[-1])
            jj=np.sqrt(max(diag))
            bound=np.sqrt(np.max(abs(Qm).sum(axis=1)))
            predicted=coefficient*e**order
            rows.append([case,w,e,jm,jj,bound,jm/jj-1,predicted,(jm/jj-1)/predicted])
    np.savetxt(folder/'split_points.csv',points,fmt='%.17g',delimiter=',',comments='',header='case_id,omega,relative_gap,exponent,coefficient,max_relative_diag_derivative,collective,lower,upper')
    np.savetxt(folder/'split_scaling.csv',rows,fmt='%.17g',delimiter=',',comments='',header='case_id,omega,epsilon,operator,diag_max,bound,relative_gap,prediction,ratio')
    print('crossings',len(crossings),'points',np.array(points)[:,:5])
    print('asymptotic ratios',np.array(rows)[::15,-1])
    assert np.max(abs(np.array(rows)[::15,-1]-1))<.02

if __name__=='__main__':
    run(sys.argv[1] if len(sys.argv)>1 else BASE/'results')

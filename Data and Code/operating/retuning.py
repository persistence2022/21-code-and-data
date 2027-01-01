from decisions import *
from scipy.optimize import root
from itertools import product
from collections import defaultdict
def high(y):return max(a[1]for a in y)
def scenario(bias,radius,policy,i,e=1000):
    u=-1 if i==1 else 1
    route=1-i if policy=='common' else 'PQ'.index(policy)
    return route,((.75,0),(1.27,2))[i],(u*e,-u*e,bias-u*radius)
class Model:
    def __init__(self,div=12,H=8,keep=6):
        self.y,self.p,pt=unloaded(div,H,SPEEDS,keep)
        self.pt=pt
        self.div=div;self.H=H
        self.n=div*48
        self.s={(i,om,j):Speed(Trial(self.y[i,om],self.p[i],mm.rv,*pt,nm=10),j)
                for i in (0,1)for om in SPEEDS for j in range(3)}
        self.den,self.sep,self.com=denoms()
        self.ref=self.den.max(axis=0)
    def propose(self,bias,radius,policy,e=1000,other=None):
        data=[scenario(bias,radius,policy,i,e)for i in (0,1)]
        centres=[6.529,7.328]
        init=self.com.copy()if policy=='common'else self.sep['PQ'.index(policy)].copy()
        init[0]+=self.p[0].mi*mm.rv*(6.93**2)*bias*1.e-9
        def point(a,w,j):
            i,(om,s),(ek,ed,em)=data[j]
            model=self if j==0 or other is None else other
            u=model.s[i,om,s]
            mult=1+np.asarray([ek,ed])*1.e-6
            gains,dg=CutSet([(u,w)]).g(a[:2]*mult,0,True,mass=em)
            scale=1. if other is None else self.ref[1]/model.ref[1]
            return gains[0]*scale,dg[0]*mult*scale
        def equations(a):
            (g,du),(h,dv)=[point(a,a[j+2],j)for j in (0,1)]
            dw=1.e-5
            d=[(point(a,a[t+2]+dw,t)[0]-point(a,a[t+2]-dw,t)[0])/(2*dw)for t in range(2)]
            return [g-h,du[0]*dv[1]-du[1]*dv[0],*d]
        sol=root(equations,[*init,*centres],method='hybr',options={'xtol':1.e-10,'maxfev':120})
        x=sol.x
        residual=max(abs(z)for z in equations(x))
        (g,du),(h,dv)=[point(x,x[j+2],j)for j in range(2)]
        need(residual<2.e-6 and np.dot(du,dv)<0 and 0<x[0]<2000 and 80<x[1]<210 and 5<x[2]<7<x[3]<9,('Optimality',policy,bias,radius,x,residual))
        return x[:2],max(g,h),[(i,om,j,w,*err,1.)for (i,(om,j),err),w in zip(data,x[2:])],residual

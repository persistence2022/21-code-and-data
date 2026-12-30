from branch import *
from mpmath import iv
import math
iv.dps=30

def dot(x,y):
    return sum(u*v for u,v in zip(x,y,strict=True))
def row(x):
    return [iv.mpf(float(u))for u in x]
def upper(x):return np.nextafter(float(x.b),np.inf)
def lower(x):return np.nextafter(float(x.a),-np.inf)
def vecmax(x):return max(abs(w).b for w in x)
def cols(x):return list(zip(*x))
def multiply(M,x):return [dot(line,x)for line in M]

class Enclosure:
    def __init__(self,M):
        self.M=M
        self.x=row(M.x);self.step=[v-u for u,v in zip(self.x,self.x[1:])]
        self.B=row(M.B);self.R=row(M.R);self.J=row(M.J)
        self.K=[row(v)for v in M.K];self.sc=row(M.sc)
        self.target=iv.mpf(float(M.target))
        self.tip=iv.mpf(float(TIP))
        self.blank=[iv.mpf(0)]*5
        self.one=iv.mpf(1)
        self.width=row(M.chord);self.stations=row(M.cut)
        self.candidates=[max(0,min(6,int(np.searchsorted(M.x,x))-1))for x in M.cut]

        self.bar=[[iv.mpf(int(i!=7 and k==0))for k in range(5)]for i in range(8)]
        self.node=[[iv.mpf(int(k>0 and i==k+1))for k in range(5)]for i in range(8)]
    def values(self,y,a,jac=True):
        h=y[0];u=y[1:]
        m=[h]*7+[self.tip];v=[0,0,*u,0,0]
        wm=[];rv=[];dm=[];dv=[]
        angles=[]
        for i,L in enumerate(self.step):
            t=((m[i+1]-m[i])if i==6 else a*(v[i+1]-v[i]))/L
            c=1/iv.sqrt(1+t*t)
            angles.append(t)
            if jac:
                dt=[(self.bar[i+1][k]-self.bar[i][k]+a*(self.node[i+1][k]-self.node[i][k]))/L for k in range(5)]
                dc=[(-t*c**3)*w for w in dt]
            for b in (i,i+1):
                wm.append(c*m[b]);rv.append(c*v[b])
                if jac:
                    dm.append([c*z+m[b]*e for z,e in zip(self.bar[b],dc)])
                    dv.append([c*z+v[b]*e for z,e in zip(self.node[b],dc)])
        gv=multiply(self.K,rv)
        F=[dot(self.B,wm)-self.target,dot(self.B,rv),dot(self.R,rv),dot(wm,gv),dot(u,u)-1]
        F=[w*s for w,s in zip(F,self.sc)]
        if not jac:return F
        gm=multiply(self.K,wm)
        U=cols(dm);V=cols(dv)
        D=[multiply(U,self.B),multiply(V,self.B),multiply(V,self.R),
           [dot(p,gv)+dot(q,gm)for p,q in zip(U,V)],[0,*(2*w for w in u)]]
        D=[[w*s for w in z]for z,s in zip(D,self.sc)]

        dJ=2*dot(self.J,rv)*10**9
        return F,D,dJ,m,v,angles
    def test(self,a0,a1,rad):
        s=self.M.point(float((a0+a1).mid*.5))
        mat=np.linalg.inv(s.j)
        B=[row(rr)for rr in mat]
        y=row(s.y)
        a=iv.mpf([a0.a,a1.b])
        e=iv.mpf([-1,1])*rad
        box=[v+e for v in y]
        val=self.values(y,a,False)
        r=[-z for z in multiply(B,val)]
        _,D,jhat,m,v,angles=self.values(box,a)


        E=[[int(k==j)-dot(b,d)for j,d in enumerate(cols(D))]for k,b in enumerate(B)]
        norms=[sum(abs(w)for w in arow)for arow in E]
        images=[yi+ri+sum(w*e for w in z)for yi,ri,z in zip(y,r,E)]
        movement=[abs(rr)+rad*t for rr,t in zip(r,norms)]
        alpha=vecmax(norms)
        ratio=vecmax(movement)/rad
        if not (alpha<1 and ratio<1):raise ArithmeticError(('inclusion',a0,a1,alpha,ratio))
        if not jhat>0:raise ArithmeticError(('moment',a0,a1,jhat))


        frac=[];small=[]
        for sign in [1,-1]:
            offset=[mi+sign*a*vi for mi,vi in zip(m,v)]
            small.extend(w.a for w in offset)
            for z,g,i in zip(self.stations,self.width,self.candidates):
                w=(z-self.x[i])/self.step[i]
                frac.append((offset[i]*(1-w)+offset[i+1]*w)/g)
        smallest=min(small);greatest=vecmax(frac)
        angle=iv.atan2(vecmax(angles),self.one)*180/iv.pi
        if not (smallest>0 and greatest<.5 and angle<15 and box[2]>0):
            raise ArithmeticError(('geometry',a0,a1,smallest,greatest,angle,box[2]))

        rec=dict(metric=self.M.tag,lower_m=lower(a0) if a0 else 0.,upper_m=upper(a1),
            box_radius=upper(rad),residual_bound=upper(vecmax(r)),contraction=upper(alpha),
            image_radius_ratio=upper(ratio),inertia_low=lower(jhat),inertia_high=upper(jhat),
            offset_min=lower(smallest),chord_max=upper(greatest),angle_max_deg=upper(angle),
            **{'center_'+str(k):float(u)for k,u in enumerate(s.y)},
            **{'B%d%d'%(i,j):float(mat[i,j])for i in range(5)for j in range(5)})
        return rec,box,images

def coefficients(M,dest):
    terms={'B':M.B,'R':M.R,'K':M.K,'J':M.J,'X':M.x,'Cut':M.cut,'Chord':M.chord,
        'Scale':M.sc,'Target':np.array([M.target]),'Tip':np.array([TIP])}
    values=[]
    for name,data in terms.items():
        for (i,j),v in np.ndenumerate(np.atleast_2d(data)):
            values.append(dict(parameter=name,row=i,col=j,value=float(v),binary64=float(v).hex()))
    save(dest,'coefficients_'+M.tag,values)

def sweep(home,dest,n,count=128,radius='0.0008',test=False):
    full=[];dense=[];roll=[]
    s=basis(5,n);rad=iv.mpf(radius);length=iv.mpf('1.2')
    for metric in [True,False]:
        M=Family(home,n,metric,s)
        coeff=Enclosure(M)
        coefficients(M,dest)
        last=None;checks=[]
        for i in (sorted(set([0,count//2,count-1]))if test else range(count)):
            a0=length*i/count;a1=length*(i+1)/count
            stat,box,image=coeff.test(a0,a1,rad)


            margin=rad
            if last is not None and not test:
                margin=min(min(x.a-b.a,b.b-x.b)for x,b in zip(last,box))
                if not margin>0:raise ArithmeticError(('glue',i,margin))
            last=image
            if i==0:stat['lower_m']=0.
            stat.update(index=i,divisions=count,connect_margin=lower(margin))
            full.append(stat);checks.append(stat)
        for a in np.linspace(0.,1.2,13 if test else 121):
            r=M.point(a)

            b=checks[min(count-1,int(a*count/1.2))]if not test else None
            if b is not None:
                assert b['inertia_low']<=r.stat['moment_per_m_nm_s2_per_N_m']<=b['inertia_high']
                assert max(abs(r.y[i]-b['center_'+str(i)])for i in range(5))<float(radius)
            dense.append(r.stat)
        best=lambda k:max(r[k]for r in checks)
        minimum=lambda k:min(r[k]for r in checks)
        out=dict(metric=M.tag,n_el=48*n,slabs=len(checks),dps=iv.dps,
                 connected=int(not test),radius=radius,contraction=best('contraction'),
                 ratio=best('image_radius_ratio'),min_margin=minimum('connect_margin'),
                 inertia_low=minimum('inertia_low'),inertia_high=best('inertia_high'),
                 min_offset=minimum('offset_min'),max_chord=best('chord_max'),max_angle=best('angle_max_deg'))
        print('Interval verification',out,flush=True);roll.append(out)
    save(dest,'inclusion',full)
    save(dest,'path',dense)
    save(dest,'summary',roll)
if __name__=='__main__':
    if sys.flags.optimize:raise ValueError('Keep assertions enabled')
    sweep(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5],'--test'in sys.argv)

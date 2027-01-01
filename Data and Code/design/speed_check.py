from pathlib import Path
import sys
from itertools import product
from policy_check import read,index,lookup,require,close,ppm,BASE,N,ORDER
def check(folder=BASE,inputs=None,small=False):
    if inputs is None:inputs=folder
    bases=lookup(read(inputs,'policy_ends'),'policy path b c')
    refs={}
    for n,label in ((576,'C'),(768,'F')):
        root=N/'cross_results/n576_H8_load0'/label
        rec,=read(root,'reference')
        masses=[q['mi_kg']for q in read(root,'device')]
        require(len(masses)==2 and abs(masses[0]-masses[1])<1.e-7,'Matched inertance')
        refs[n]=rec['lower'],rec['upper'],masses
    key='n Omega path sector mode'
    ch=lookup(read(folder,'speed_channels'),key)
    corners=index(read(folder,'speed_vertices'),key.split())
    bands=index(read(folder,'speed_segments'),key.split())
    require(set(ch)==set(corners)==set(bands),'Tables')
    speeds=sorted({k[1]for k in ch})
    target=[.75+(.52/64.)*n for n in ([1,32,63]if small else range(1,64))]
    for v,s in zip(speeds,target,strict=True):close(v,s,5.e-14)
    main=set(product(refs,speeds,'PQ','CLU'))
    require(main=={k[:4]for k in ch}=={k[:4]for k in ch if k[-1]=='outer'},'Cases')
    maxima=[]
    for ky,q in ch.items():
        n,om,path,sector,mode=ky
        lo,hi,mass=refs[n]
        close(q['ref_lo'],lo)
        close(q['ref_hi'],hi)
        close(q['mhalf'],mass['PQ'.index(path)]*1.e-4)
        A=mode=='outer'
        require(A or mode in (25,53),'Reading')
        ends=[bases['identified',path,b,c]for b in ((25,53)if A else [mode])for c in (b-100,100-b)]
        for v,t,dr in [('k','k0','dk'),('d','d0','dd')]:
            a=min(r[v]for r in ends)
            b=max(r[v]for r in ends)
            if A:
                close(q[t]-q[dr],a*.999)
                close(q[t]+q[dr],b*1.001)
            else:
                close(q[t],(a+b)/2.)
                close(q[dr],(b-a)/2.+b*.001)
        previous=5.
        require(q['H']==ORDER[n] and q['slabs']==len(bands[ky]),'Orders')
        for z in bands[ky]:
            require(previous==z['left']<z['right'] and z['H']==ORDER[n] and z['gamma']<.95 and
                    z['schur']>0 and 0<z['h_norm']<1,'Frequency slab')
            close(z['increment'],1.e6*z['h_norm']*z['z_norm']*z['input_norm']/(1-z['h_norm'])**3,2.e-15)
            close(z['right']-z['left'],.25/2.**z['depth'])
            previous=z['right']
        require(previous==9.,'Band endpoint')
        vs=corners[ky]
        patterns=set()
        for t in vs:
            p1,p2,dm=t['sk'],t['sd'],t['dm']
            require(t['H']==ORDER[n] and abs(p1)==abs(p2)==1000. and t['low']<=t['high'] and
                    5.<=t['omega']<=9. and t['segments']>=1,'Vertex')
            if A:
                require(t['c']==t['residual_ppm']==0 and abs(dm)==100.,'Outer mass')
                close(t['k'],q['k0']+p1*q['dk']/1000.)
                close(t['d'],q['d0']+p2*q['dd']/1000.)
            else:
                require(abs(t['c'])==100.-mode and abs(t['residual_ppm'])==mode and
                        t['c']+t['residual_ppm']==dm,'Joint error')
                cmd=bases['identified',path,mode,t['c']]
                close(t['k'],cmd['k']*(1.+1.e-6*p1))
                close(t['d'],cmd['d']*(1.+1.e-6*p2))
            patterns.add((t['c'],p1,p2,dm))
        require(len(vs)==len(patterns)==(8 if A else 16),'Unique corners')
        inc=max(t['increment']for t in bands[ky])
        close(q['remainder'],inc)
        lead=max(vs,key=lambda z:z['low'])
        close(q['lower'],lead['low'])
        close(q['omega'],lead['omega'])
        require(lead['low']-1.e-7<=q['direct']<=lead['high']+1.e-7 and q['residual']<1.e-9,'Direct peak')
        close(q['upper'],max(t['high']for t in vs)+inc)
        close(q['excess_hi'],ppm(q['upper'],lo),1.e-8)
    for case in sorted(main):
        outer=ch[case+('outer',)]
        refine=outer['excess_hi']>896.
        for b in [25,53]:
            require((case+(b,) in ch)==refine,'Additional detail')
            q=ch[case+(b,)] if refine else outer
            maxima.append((b,q))
    top=[max(q['excess_hi']for t,q in maxima if b==t)for b in (25,53)]
    summary=dict(speeds=len(speeds),channels=len(main),refined=(len(ch)-len(main))//2,vertices=sum(map(len,corners.values())),
                 intervals=sum(map(len,bands.values())),residual=max(q['residual']for q in ch.values()),at25=top[0],at53=top[1])
    print('Fixed reference over additional speeds',summary)
    return summary
if __name__=='__main__':check(Path(sys.argv[1]).resolve(strict=True) if len(sys.argv)>1 else BASE)
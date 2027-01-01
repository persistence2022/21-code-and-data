from pathlib import Path
from collections import defaultdict,Counter
from itertools import product
from math import isfinite,isclose,sqrt
from decimal import Decimal as D
import csv,sys

BASE=Path(__file__).resolve().parent/'results'
N=BASE.parents[1]/'numerical'
B=(0,10,17,18,25,50,53,54,75,100)
H=(0,17,18,25,53,54,100)
ORDER={576:8,768:10,960:12,1152:14}
SPEED=(.75,1.,1.27)
def require(q,*args):
    if not q:raise ValueError(args)
def close(a,b,t=1.e-10):
    require(isclose(float(a),float(b),rel_tol=1.e-12,abs_tol=t),a,b)
def read(path,name):
    with (path/(name+'.csv')).open(encoding='utf-8-sig',newline='')as f:
        for r in csv.DictReader(f,strict=True):
            require(None not in r and None not in r.values(),name,'Data width')
            for k,t in r.items():
                try:x=float(t)
                except ValueError:continue
                require(isfinite(x),name,k)
                r[k]=x
            yield r
def index(rows,fields):
    z=defaultdict(list)
    for r in rows:z[tuple(r[key]for key in fields)].append(r)
    return z
def lookup(items,fields):
    data=index(items,fields.split())
    require(all(len(g)==1 for g in data.values()),fields,'Duplicates')
    return {k:v[0]for k,v in data.items()}
def ppm(a,b):
    return float((D(str(a))/D(str(b))-1)*D(1000000))
def states(b):
    return set(product({b-100,100-b},{-b,b},{-1000,1000},{-1000,1000}))

def cover(folder,label,ends,ref,mass,small=False):
    def get(v):return read(folder,label+'_'+v)
    boxes=lookup(get('boxes'),'policy b path n')
    keys='policy b path n Omega sector'
    channels=lookup(get('channels'),keys)
    v=index(get('vertices'),keys.split())
    slabs=index(get('segments'),keys.split())
    if not small:
        radii=H if label=='transfer'else (25,) if label=='control'else B
        methods=('pivot','intercept','spring') if label=='control'else ('shared','identified')
        grids=(960,1152)if label=='transfer'else (576,768)
        require(set(boxes)==set(product(methods,radii,'PQ',grids)),label,'Box coverage')
    expected={k+(om,j) for k in boxes for om in SPEED for j in 'CLU'}
    require(expected==set(channels)==set(v)==set(slabs),label,'Channel coverage')
    prec=lookup((r for r in read(BASE,'precision_settings')if r['id']=='measured'),'n path')
    for k,ss in slabs.items():
        m,b,i,n,om,j=k
        box=boxes[k[:4]]
        require(box['H']==ORDER[n]==channels[k]['H'],'Orders')
        require(len(ss)==channels[k]['slabs'] and ss[0]['left']==5 and ss[-1]['right']==9,'Partition')
        prev=5.
        for s in ss:
            require(prev==s['left']<s['right']and s['H']==ORDER[n] and s['gamma']<.95 and s['schur']>0 and 0<s['h_norm']<1,'Slab')
            close(s['right']-prev,2.**(-2-s['depth']),1.e-14)
            prev=s['right']
            close(s['increment'],1.e6*s['h_norm']*s['z_norm']*s['input_norm']/(1.-s['h_norm'])**3,2.e-15)
        inc=max(r['increment']for r in ss)
        vs=v[k]
        actual={(t['c'],t['residual_ppm'],t['dk'],t['dd'])for t in vs}
        require(actual==states(b) and len(actual)==len(vs),'Vertex set')
        for t in vs:
            c=t['c']
            path='shared' if m=='shared' else i
            method='identified'if label=='control'else m
            p=ends[method,b,path,c]
            dk,dd=p['k'],p['d']
            if label=='control':
                center=lambda key:.5*sum(ends[method,b,path,s][key]for s in (-75,75))
                if m=='pivot':dk,dd=prec[n,i]['k'],prec[n,i]['d']
                elif m=='intercept':dk,dd=center('k'),center('d')
                elif m=='spring':dd=center('d')
                if m!='spring':dk+=mass*49*c*1.e-9
            close(t['k_control'],dk);close(t['d_control'],dd)
            close(t['actual_k'],dk*(1.+t['dk']*1.e-6));close(t['actual_d'],dd*(1.+t['dd']*1.e-6))
            close(t['dm'],c+t['residual_ppm'])
            close(t['actual_m'],mass*(1.+t['dm']*1.e-6))
            require(562<=t['actual_k']<=573 and 114<=t['actual_d']<=116 and abs(t['dm'])<=100,'Stability range')
            require(0<t['lower']<=t['upper'] and 5<=t['midpoint']<=9 and t['H']==ORDER[n],'Vertex bounds')
            close(box['kp' if c>0 else 'km'],dk);close(box['dpl' if c>0 else 'dmn'],dd)
        best=max(vs,key=lambda z:z['lower'])
        gap=best['lower']-max(t['upper']for t in vs if t is not best)
        unique=gap>4.*inc
        upper=best['upper']if unique else max(t['upper']for t in vs)+inc
        ch=channels[k]
        close(gap,ch['gap'])
        close(inc,ch['remainder'])
        close(best['lower'],ch['lower']);close(upper,ch['upper'])
        require(int(unique)==ch['dominant']and all(best[key]==ch[key]for key in ('c','dm','dk','dd')),'Leading vertex')
    for k,t in boxes.items():
        n=k[-1]
        m1,m2=ref[n]
        close(m1,t['ref_lo']);close(m2,t['ref_hi'])
        for a,b,r in (('km','kp','dk_max'),('dmn','dpl','dd_max')):
            mid=(t[a]+t[b])/2.
            close(max(abs(mid-t[q]*(1+e*.001))for q,e in product((a,b),(-1,1))),t[r])
        close(t['dm_max'],mass*1.e-4)
        cells=[channels[k+(om,j)]for om in SPEED for j in 'CLU']
        a=max(z['lower']for z in cells)
        z=max(cells,key=lambda s:s['upper'])
        h=z['upper']
        close(a,t['gain_lower']);close(h,t['gain_upper'])
        close(ppm(a,m2),t['lower_at_policy'],1.e-8);close(ppm(h,m1),t['upper_ppm'],1.e-8)
        require(all(z[v]==t[v]for v in ('Omega','sector','carrier','c')),'Leading channel')
    print(label,len(boxes),len(channels),sum(map(len,v.values())),sum(map(len,slabs.values())))
    return boxes


def rectangle(t):
    close(t['area'],2000*130,1.e-6)
    require(t['visited']==2*t['leaves']-1 and t['leaves']>0 and t['depth']>=0 and t['tests']>=t['leaves'],'Cover')

def data():
    orig={}
    mass=[]
    for path,n in zip('CF',(576,768)):
        v=N/'cross_results/n576_H8_load0'/path
        t,=read(v,'reference')
        orig[n]=(t['lower'],t['upper'])
        mass.extend(q['mi_kg']for q in read(v,'device'))
    require(len(mass)==4 and mass[0]>0,'Inertance')
    for m in mass:close(m,mass[0])
    return orig,mass[0]

def admissible(folder,small=False):
    es=lookup(read(folder,'policy_ends'),'policy b path c')
    radii=(25,)if small else B
    methods=('shared','identified')
    require(set(es)=={(method,b,p,c)for method,b in product(methods,radii)
      for p in (('shared',)if method=='shared'else ('P','Q'))for c in {b-100,100-b}},'Settings')
    for (method,b,p,c),t in es.items():
        require(0<t['k']<2000 and 80<t['d']<210 and 5<t['omega1']<7<t['omega2']<9,'Nominal setting')
        for a in ('k','d'):close(t[a],float(format(t['proposal_'+a],'.4f')))
        require(max(c-b,-100)==c-b and min(c+b,100)==c+b,'Consistent observation')
    return es

def evaluate(folder,small=False):
    ref,mass=data()
    ends=admissible(folder,small)
    cuts=lookup(read(folder,'policy_cuts'),'policy b c sector')
    sup=lookup(read(folder,'policy_support'),'policy b c')
    require(set(sup)=={(a,b,c)for a,b,p,c in ends if p!='Q'} and
            set(cuts)=={k+(i,)for k in sup for i in 'CU'},'Minimax lower support')
    for (m,b,c),t in sup.items():
        p=ends[m,b,'shared'if m=='shared'else 'P',c]
        rectangle(t)
        close(ppm(t['lower'],1.),t['lower_ppm'],1.e-8)
        require(0<=p['indicator']-t['lower']<1.e-7,'Lower bracket')
        for j,i in enumerate('CU'):
            u=cuts[m,b,c,i]
            n=(576,768)[j]
            sign=1.-2.*j
            require(u['H']==ORDER[n] and u['dk']==1000*sign and u['dd']==-u['dk'] and u['dm']==c-b*sign,'Opposed errors')
            require(u['path']==('Q'if j==0 and m=='shared'else 'P')and u['Omega']==SPEED[2*j],'Governing path')
            close(u['reference'],ref[n][1])
            close(u['omega'],p['omega'+str(j+1)])
            close(u['gain']/u['reference'],p['indicator'],5.e-9)
            require(max(u['relative'],u['residual'])<1.e-9,'Frequency residual')
    primary=cover(folder,'policy',ends,ref,mass,small)
    tab=lookup(read(folder,'information'),'policy b')
    require(set(tab)=={k[:2]for k in sup},'Decision rows')
    for k,r in tab.items():
        bounds=max((t for h,t in sup.items()if h[:2]==k),key=lambda t:t['lower_ppm'])
        trial=max((t for h,t in primary.items()if h[:2]==k),key=lambda t:t['upper_ppm'])
        l,u=r['lower_ppm'],r['upper_ppm']
        close(l,bounds['lower_ppm']);close(u,trial['upper_ppm']);close(r['width_ppm'],u-l)
        require(r['prior']==100 and r['tuning']==1000 and r['support_c']==bounds['c']==100-k[1] and
                all(trial[a]==r[b]for a,b in [('path','route'),('c','upper_c'),('n','n'),('sector','sector'),('Omega','Omega')]),'Leading cases')
        require(0<=l<=u and (l>1000)==r['excluded'] and (u<=1000)==r['possible'] and
                r['excluded']+r['possible']==1,'Decisions')
        print(k,format(l,'.6f'),format(u,'.6f'))
    if small:return
    low=lambda k,b:tab[k,b]['lower_ppm']
    high=lambda k,b:tab[k,b]['upper_ppm']
    require(all(high(k,b)<low(k,d)for k in ('shared','identified') for b,d in zip(B,B[1:])),'Order')
    require(all(high('identified',b)<low('shared',b)for b in B),'Information')
    require(low('shared',0)>1000 and low('identified',100)>1000 and high('identified',53)<=1000<low('identified',54),'Allowance')
    require(high('shared',17)<low('identified',100) and high('identified',100)<low('shared',18),'Priority')
    return primary,ends,ref,mass

def derivatives(folder,ends):
    jets=lookup(read(folder,'control_derivatives'),'policy b sector')
    slopes=lookup(read(folder,'control_slopes'),'policy b')
    require(set(slopes)=={k[:2]for k in ends}and set(jets)=={k+(i,)for k in slopes for i in 'CU'},'Jet coverage')
    def length(t):return sqrt(t['gk']**2+t['gd']**2)
    for (m,b),t in slopes.items():
        a,z=(jets[m,b,i]for i in 'CU')
        p=ends[m,b,'shared'if m=='shared'else 'P',100-b]
        for j,r in enumerate((a,z)):
            require(r['sector']=='CU'[j]and r['n']==(576,768)[j]and r['Omega']==SPEED[2*j]and
                r['dk']==(1000,-1000)[j]and r['dd']==-r['dk']and r['dm']==(100-2*b,100)[j]and
                r['path']==('Q'if j==0 and m=='shared'else 'P'),'Jet case')
            close(r['omega'],p['omega'+str(j+1)])
            close(r['direct'],(4*r['half']-r['unit'])/3)
            close(r['difference'],abs(r['direct']-r['sensitivity']))
            close(r['value_ppm'],ppm(p['indicator'],1.),.001)
            require(r['difference']<5.e-5,'Sensitivity comparison')
        w=length(z)/(length(a)+length(z))
        close(t['collective_share'],w)
        close(t['gradient_residual'],sqrt(sum((w*a[q]+(1-w)*z[q])**2 for q in ('gk','gd')))/max(length(a),length(z)))
        close(t['equal_error_ppm'],abs(a['value_ppm']-z['value_ppm']))
        require(a['sensitivity']<0<z['sensitivity']and t['c']==100-b and t['gradient_residual']<1.e-6 and t['equal_error_ppm']<.001,'Active pair')
        close(t['sensitivity'],a['sensitivity']);close(t['slope'],-2*w*a['sensitivity'])
        if 0<b<100:
            close(abs(t['slope']-t['rebalanced']),t['error'])
            require(t['error']<5.e-4,'Rebalanced sensitivity')
        else:require(t['rebalanced']==t['error']=='','Endpoint')
    print('Local slopes',len(slopes),max(r['difference']for r in jets.values()))

def controls(folder,primary,ends,ref,mass):
    controls=cover(folder,'control',ends,ref,mass)
    actual=lookup(read(folder,'control_interior'),'policy b path n Omega sector c residual_ppm dk dd')
    require(len(actual)==12*len(primary),'Interior count')
    samples=Counter()
    for key,t in actual.items():
        k=key[:4]
        a=primary[k]
        b=k[1]
        vk=(t['Omega'],t['sector'],t['omega'])
        require(vk in ((.75,'C',6.528724),(1.27,'U',7.327291),(1.,'L',8.816357)),'Interior case')
        samples[k+vk]+=1
        require(abs(t['c'])<=100-b and abs(t['residual_ppm'])<=b and max(abs(t['dk']),abs(t['dd']))<=1000,'Admissible point')
        s=.5+.5*t['c']/(100-b)if b<100 else .5
        close(t['k'],((1-s)*a['km']+s*a['kp'])*(1.+t['dk']*1.e-6))
        close(t['d'],((1-s)*a['dmn']+s*a['dpl'])*(1.+t['dd']*1.e-6))
        require(0<t['peak']<=a['gain_upper'] and 0<=t['balance']<1.e-9 and 0<=t['defect']<t['bound'],'Direct check')
        close(t['fraction'],t['defect']/t['bound'])
    require(set(samples.values())=={4}and len(samples)==3*len(primary),'Probe count')
    for name in ('pivot','intercept','spring','identified'):
        rows=[v for k,v in (controls if name!='identified'else primary).items()if k[:2]==(name,25)]
        print(name,max(v['lower_at_policy']for v in rows),max(v['upper_ppm']for v in rows))
    derivatives(folder,ends)

def transfer(folder,ends,mass):
    kb=lookup(read(folder,'transfer_references'),'n')
    ew=lookup(read(folder,'transfer_witness'),'n sector')
    nr=lookup(read(folder,'transfer_nominal'),'n path Omega sector')
    st=lookup(read(folder,'transfer_stability'),'n path Omega modes')
    nets=(960,1152)
    require(set(kb)==set(product(nets))and set(ew)==set(product(nets,'CU'))and set(nr)==set(product(nets,'PQ',SPEED,'CLU')),'Receiving models')
    require(set(st)==set(product(nets,'PQ',SPEED,(24,48))),'Stability cases')
    ref={}
    for (n,),row in kb.items():
        rectangle(row)
        ref[n]=(row['lower'],row['upper'])
        close(row['width_ppm'],ppm(row['upper'],row['lower']),1.e-8)
        require(0<row['width_ppm']<.1 and row['upper_Q']<row['lower'] and row['H']==ORDER[n],'Finer reference')
        for p in 'PQ':
            cells=[r for k,r in nr.items()if k[:2]==(n,p)]
            for c in cells:
                close(c['actual_k'],row['k_'+p]);close(c['actual_d'],row['d_'+p]);close(c['actual_m'],mass)
                require(c['H']==ORDER[n]and c['dk']==c['dd']==c['dm']==0 and 0<c['lower']<=c['upper'],'Finer channels')
            close(max(c['upper']for c in cells),row['upper'if p=='P'else 'upper_Q'])
        for j,q in enumerate('CU'):
            witness=ew[n,q]
            require(witness['path']=='P' and witness['dk']==witness['dd']==witness['dm']==0 and witness['Omega']==SPEED[2*j]and
                    witness['H']==ORDER[n]and 5<witness['omega']<9 and max(witness['relative'],witness['residual'])<1.e-9 and
                    row['lower']<=witness['gain']<=row['upper'],'Nominal support')
    for k,r in st.items():
        require([r[t]for t in ('k_min','k_max','d_min','d_max','ppm')]==[562,573,114,116,250] and
                 0<r['storage']<=r['storage_max'] and r['mass_min']>0 and r['decay']>0 and
                 0<r['rho256']<r['ceiling']<1 and r['rank']==3 and r['dim']==6*(k[-1]+r['rank']+1)+2,'Metric')
    print('Upper multiplier bound',max(t['ceiling']for t in st.values()))
    boxes=cover(folder,'transfer',ends,ref,mass)
    for b,m in product(H,('shared','identified')):
        z=[r for k,r in boxes.items()if k[:2]==(m,b)]
        print(m,b,max(t['lower_at_policy']for t in z),max(t['upper_ppm']for t in z))

def check(folder=BASE):
    primary,ends,ref,mass=evaluate(folder)
    controls(folder,primary,ends,ref,mass)
    transfer(folder,ends,mass)

if __name__=='__main__':
    check(Path(sys.argv[1]).resolve(strict=True)if len(sys.argv)>1 else BASE)

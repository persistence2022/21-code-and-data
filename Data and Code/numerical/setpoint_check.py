from pathlib import Path
from decimal import Decimal as D, ROUND_HALF_UP,localcontext
from fractions import Fraction as F
from itertools import product
import csv,sys,datetime,time,hashlib
ROOT=Path(__file__).resolve().parent
Q=F(1001,1000)
FORMAL=('n576_H8_load0','n576_H8_load100','n576_H8_load500')
METHODS=(20,22,23)
GLABELS={20:'individual',22:'common',23:'transition'}
COLUMNS='method owner receiver k_kNm d_kNsm scan gain_low gain_high best_lo best_hi loss_low_pct loss_high_pct omega Omega sector'.split()
def need(value,reason):
    if not value:raise ValueError(reason)

def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
def read(p):
    with p.open('r',encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
def sha(p):
    with p.open("rb")as f:return hashlib.file_digest(f,"sha256").hexdigest()
def write(p,data):
    need(len(data)>0,"empty "+str(p))
    p.parent.mkdir(exist_ok=True,parents=True)
    with p.open("w",encoding="utf-8",newline="")as fp:
        w=csv.DictWriter(fp,fieldnames=list(data[0]),lineterminator='\n')
        w.writeheader();w.writerows(data)
def disp(x):
    with localcontext()as c:
        c.prec=35
        return format(D(x.numerator)/D(x.denominator),"f")
def nearest(value,digits):
    return D(value).quantize(D(1).scaleb(-digits),rounding=ROUND_HALF_UP)
def decision(lo,hi):
    need(0<lo<=hi,"Invalid peak ratio bounds")
    return 'pass'if hi<=Q else 'exceeds'if lo>Q else 'open'
def ratios(p,q,left,right,t):


    need(left[0]>right[1]>0 and 0<=t<=1,"Reference order or share")
    return tuple(max(p[k]/left[1-k],q[k]/(t*left[1-k]+(1-t)*right[1-k])) for k in (0,1))
def forcing(plan):

    out=[];index={}
    def add(m,op,k,d,u,v):
        point=float(k),float(d)
        need(0<=point[0]<=2000 and 80<=point[1]<=210,"Out of design domain")
        tag=index.setdefault(point,100+len(index))
        out.append(dict(setting=tag,source_method=m,criterion=GLABELS[m],operation=op,
                 perturb_k_permille=u,perturb_d_permille=v,k_kNm=format(k,'f'),d_kNsm=format(d,'f')))
    for m in METHODS:
        a,b=[D(plan[m][n])for n in ('k_kNm','d_kNsm')]
        add(m,'original',a,b,0,0)
        for precision in (4,1,0):
            add(m,'q'+str(precision),nearest(a,precision),nearest(b,precision),0,0)
        if m!=22:continue
        for i,j in product((-1,0,1),repeat=2):
            if i==j==0:continue
            add(m,'offset',nearest(a,4)*(1000+i)/1000,nearest(b,4)*(1000+j)/1000,i,j)
    return out,index

def unit():
    need(nearest('20.00125',4)==D('20.0013') and nearest('11.5',0)==12,"Ties")
    need(nearest('568.000049',4)==D('568.0000'),"Round down")
    need([decision(a,b)for a,b in [(Q,Q),(Q,Q+1),(Q+1,Q+2)]]==['pass','open','exceeds'],"Closed target")
    p=(F(2002),F(2002));q=(F(1800),F(1800));a=(F(2000),F(2000));b=(F(1600),F(1600))
    need(ratios(p,q,a,b,F(0))==(F(9,8),)*2,"Own references")
    need(ratios(p,q,a,b,F(1))==(Q,Q),"Common reference")
    need(ratios(p,q,a,b,F(1,2))==(Q,Q),"Interior")
    low,high=ratios(p,q,(F(1998),F(2001)),b,F(1))
    need(low<Q<high and decision(low,high)=='open',"Straddling interval")
    plan={m:dict(k_kNm='568',d_kNsm='114')for m in METHODS}
    entries,idx=forcing(plan)
    need(len(entries)==20 and len(idx)==9,"Duplicate parameter control")
    print('Passed rounding, boundary, ratio, interpolation, bracket and repeated-point checks')

def sources(d):
    transfer=read(d/'transfer.csv')
    uses={}
    for m in METHODS:
        rows=[q for q in transfer if int(q['method'])==m]
        need(len(rows)==2 and {r['receiver']for r in rows}=={'0','1'},str(m))
        need(all(rows[0][k]==rows[1][k]for k in ('k_kNm','d_kNsm')),str(m))
        uses[m]=rows[0]
    return uses

def solve(w,label):
    archive=w/'run'
    import peak_budget as design
    src=w/'peak_results'/label
    dest=w/'setpoint_results'/label
    dest.mkdir(exist_ok=True,parents=True)
    spec=design.PILOT if label=='pilot'else (12,8,int(label.split('load')[-1]))
    frozen=read(src/'denominators.csv')
    entries,idx=forcing(sources(src))
    write(dest/'requested.csv',entries)
    obj=design.build(archive,w,dest,spec)
    z=obj.rotor
    for r in frozen:z.estimates[int(r['path'])]=tuple(float(r[k])for k in ('low','high'))
    start=time.perf_counter()
    for point,tag in idx.items():
        for route in (0,1):
            z.register(tag,2,route,point)
            row=dict(zip(COLUMNS,z.records[-1],strict=True))
            z.anchor(route,float(row['omega']),float(row['Omega']),int(row['sector'])-1,
                     point,float(row['gain_low']),float(row['gain_high']))
        print(stamp(),label,tag,point,format(time.perf_counter()-start,'.3f'),flush=True)
    write(dest/'transfer.csv',[dict(zip(COLUMNS,r,strict=True))for r in z.records])
    write(dest/'bands.csv',z.bands)
    write(dest/'device.csv',[dict(role=i,kc_Nm=p.kc,mc_kg=p.mc,mi_kg=p.mi*design.mm.rv)for i,p in enumerate(z.sets)])
    write(dest/'iterations.csv',z.count)
    design.periodic(z,dest,1,1,obj.model.alternative)
    report=analyze(w,label)
    write(dest/'comparison.csv',report)
    print(stamp(),label,'Checked',len(entries),'rows and',len(idx),'distinct settings',flush=True)


def analyze(w,label):
    source=w/'peak_results'/label
    path=w/'setpoint_results'/label
    specs,idx=forcing(sources(source))
    request=read(path/'requested.csv')
    need(request==[{k:str(v)for k,v in row.items()}for row in specs],label+' design')
    ref={int(x['path']):tuple(F(x[k])for k in ('low','high'))for x in read(source/'denominators.csv')}
    share=F(read(source/'switch.csv')[0]['share_high'])
    nom={int(x['method']):{}for x in read(source/'transfer.csv')}
    for r in read(source/'transfer.csv'):
        nom[int(r['method'])][r['receiver']]=r
    for fname,fields in [('geometry','x_m e_m'),('device','role kc_Nm mc_kg mi_kg')]:
        for a,b in zip(read(source/(fname+'.csv')),read(path/(fname+'.csv')),strict=True):
            for k in fields.split():
                need(abs(float(a[k])-float(b[k]))<=max(1.,abs(float(a[k])))*1e-12,label+' input '+k)
    use=read(path/'transfer.csv');sweeps=read(path/'bands.csv')
    accepted=[r for r in read(path/'periodic.csv')if r['accepted']=='1']
    need(len(use)==2*len(idx) and len(accepted)==3*len(use) and len(sweeps)==9*len(use),label+' design accounting')
    need(len(set(v['scan']for v in use))==len(use),label+' scan numbers')
    bypair={}
    for row in use:
        setting=int(row['method']);i=int(row['receiver'])
        pt=tuple(float(row[k])for k in ['k_kNm','d_kNsm'])
        need(idx[pt]==setting and row['owner']=='2',label+' point')
        bands=[b for b in sweeps if b['run']==row['scan']]
        need(len(bands)==9 and {(float(b['Omega']),int(b['sector']))for b in bands}==
              set(product((.75,1.,1.27),(1,2,3))),label+' frequency cases')
        for b in bands:
            need(int(b['route'])==i and float(b['left'])==5 and float(b['right'])==9 and
                 all(float(b[k])==float(row[k])for k in ['k_kNm','d_kNsm']),label+' spectrum')
        low,high=map(F,(row['gain_low'],row['gain_high']))
        need(low<=high and abs(low-max(F(r['lo'])for r in bands))<F('1e-8')
             and abs(high-max(F(r['hi'])for r in bands))<F('1e-8'),label+' response')
        checks=[v for v in accepted if v['method']==row['method']and v['receiver']==row['receiver']]
        need(len(checks)==3 and {float(r['Omega'])for r in checks}=={.75,1.,1.27},label+' stability')
        for r in checks:
            for k in ['k_kNm','d_kNsm']:need(float(r[k])==float(row[k]),label+' parameter')
            dx,dt=float(r['mode_change']),float(r['step_change'])
            need(dx<=.0005 and dt<=.00005 and float(r['rho'])+dx+dt<1.,label+' multiplier')
        u,=[u for u in checks if int(u['frequency_checked'])]
        need(all(float(u[k])==float(row[k])for k in ('Omega','omega','sector')),label+' carrier')
        y=F(u['point_um_N'])
        need(low-F('1e-8')<=y<=high+F('1e-8')and abs(F(u['mbc_um_N'])/y-1)<=F('0.00002'),label+' gain')
        need((setting,i)not in bypair,label+' repeated setting')
        bypair[setting,i]=(low,high)
    results=[]
    for v in request:
        n=int(v['setting']);m=int(v['source_method'])
        p,q=bypair[n,0],bypair[n,1]
        if v['operation']=='original':
            for i,t in enumerate((p,q)):
                expect=nom[m][str(i)]
                need(max(F(expect['gain_low']),t[0])<=min(F(expect['gain_high']),t[1]),label+' original bracket')
        rec=dict(case=label,**v,P_low=disp(p[0]),P_high=disp(p[1]),Q_low=disp(q[0]),Q_high=disp(q[1]),
                 feasible_share=disp(share))
        for name,limit in [('individual',F(0)),('common',F(1)),('transition',share)]:
            lo,hi=ratios(p,q,ref[0],ref[1],limit)
            rec[name+'_low_pct']=disp((lo-1)*100)
            rec[name+'_high_pct']=disp((hi-1)*100)
            rec[name+'_decision']=decision(lo,hi)
        results.append(rec)
    return results


def align(w,label):
    comp=analyze(w,label)
    need(read(w/'setpoint_results'/label/'comparison.csv')==comp,label+' exact totals')
    return comp
def verify(w):
    align(w,'pilot')
    out=[v for name in FORMAL for v in align(w,name)]
    need(out==read(w/'setpoint_results/cases.csv'),"Aggregated settings")
    print('Checked',len(out),'uses and',len({(x["case"],x["setting"])for x in out}),'distinct paired settings')
def inventory(d):return {q.relative_to(d).as_posix():sha(q)for q in sorted(d.rglob("*.csv"))}

if __name__=='__main__':
    from setting_runs import run
    run(sys.modules[__name__],'setpoint')

from fractions import Fraction as Q
from pathlib import Path
from collections import defaultdict
import argparse, subprocess, sys, csv, math, io, os
from locations import SOURCE

HERE=Path(__file__).resolve().parent
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as stream:
        return list(csv.DictReader(stream))
def need(ok,msg):
    if not ok:raise ValueError(msg)
def fstr(t):return format(float(t),'.17g')
def integral(weights,x,values):


    total=Q(0)
    for a,b,r,t in zip(x[:-1],x[1:],values[:-1],values[1:],strict=True):
        slope=(t-r)/(b-a)
        intercept=r-a*slope
        for i,ai in enumerate(weights):
            for j,aj in enumerate(weights):
                m=i+j+1
                total+=ai*aj*(intercept*(b**m-a**m)/m + slope*(b**(m+1)-a**(m+1))/(m+1))
    return total

def exact():
    w=read(SOURCE/'input'/'tower5.csv')
    p=read(HERE/'tower_stiffness.csv')
    need(len(w)==len(p)==11,'Tower stations')
    x=[Q(r['height_fraction'])for r in p]
    length=Q('87.6')
    need(x==[Q(i,10)for i in range(11)],'Station grid')
    for z,a,b in zip(x,w,p,strict=True):
        need(abs(Q(a['elevation_m'])-length*z)<Q(1,10**12),'Station input')
        need(float(a['mass_kgpm'])==float(b['mass_kgpm']),'Tower mass')
        need(abs(Q(a['side_Nm2'])-Q(b['side_Nm2']))<=5*10**6,'Rounding')
    mode=list(map(Q,['0','0','1.385','-1.7684','3.0871','-2.2395','0.5357']))
    mode=[c/sum(mode)for c in mode]
    curv=[c*i*(i-1) for i,c in enumerate(mode)if i>=2]
    blade=read(SOURCE/'input'/'blade5.csv')
    mb=sum((Q(t['radius_m'])-Q(r['radius_m']))*(Q(t['mass_kgpm'])+Q(r['mass_kgpm']))/2
           for r,t in zip(blade,blade[1:]))*Q('1.04536')
    need(0<mb<20000,'Blade mass')
    mt=length*integral(mode,x,[Q(r['mass_kgpm'])for r in p])
    ma=mt+240000+56780+3*mb
    vals=[]
    for item in (w,p):
        kt=integral(curv,x,[Q(r['side_Nm2'])for r in item])/length**3
        vals.append(list(map(float,[mt,ma,kt,math.sqrt(ma*kt)*.02,math.sqrt(kt/ma)/(2*math.pi),mb])))
    return vals
def build(mx,out):
    out=out.resolve()
    need(not out.is_relative_to(HERE.parent),'Use a separate study directory')
    out.mkdir(exist_ok=True,parents=True)
    quote=lambda x:"'"+str(x).replace("'","''")+"'"
    flags=subprocess.CREATE_NO_WINDOW if sys.platform=='win32' else 0
    args=[mx]+(['-wait'] if os.name=='nt'else[])+['-singleCompThread','-batch',
          'addpath('+quote(HERE)+'); tower_sensitivity('+quote(out)+')']
    exact()
    subprocess.run(args,cwd=out,check=True,creationflags=flags)
def analyse(out,root,write=False):
    pars=read(out/'tower_parameters.csv')
    need(len(pars)==2,'Tower rows')
    err=0.
    for i,(par,ideal)in enumerate(zip(pars,exact(),strict=True),1):
        need(int(par['input'])==i,'Tower order')
        err=max(err,*[abs(float(x)/y-1)for x,y in zip(list(par.values())[1:],ideal,strict=True)])
    need(err<1e-12,'Exact tower integration')
    peak=read(out/'tower_peaks.csv')
    key=lambda k:(float(k['ratio']),float(k['Omega']),int(k['id']))
    dirs=[{key(q):q for q in peak if int(q['input'])==i}for i in [1,2]]
    x,y=dirs
    keys={(r,f,z) for r in (.95,1.,1.07,1.14)for f in (.75,1.,1.27)for z in range(1,65)}
    need(set(x)==set(y)==keys and len(peak)==1536,'Tower pairs')
    if root:
        main={key(r):r for r in read(root/'results'/'variants.csv')if int(r['case_id'])==16}
        need(set(main)==keys,'Projection comparison set')
        for k,a in x.items():
            for f in ['k','d','collective','lower','upper','worst','freq','mode']:
                need(math.isclose(float(main[k][f]),float(a[f]),rel_tol=3.e-11,abs_tol=1.e-12),'Tower '+f)
        print('Case 16 matched the worksheet projection',len(main))
    v=lambda d,k:float(d[k]['worst'])
    groups=defaultdict(list)
    for k in sorted(keys):
        a,b=x[k],y[k]
        for f in ('k','d'):need(a[f]==b[f],'Design alignment')
        for d in (x,y):
            c=[float(d[k][f])for f in ('collective','lower','upper')]
            need(all(0<t<math.inf for t in c) and v(d,k)==max(c) and int(d[k]['mode'])==1+c.index(max(c)),'Sector')
            need(5<=float(d[k]['freq'])<=9,'Carrier')
        groups[k[:2]].append(k)
    rows=[]
    for label,kk in groups.items():
        order=lambda a:sorted(kk,key=lambda k:(v(a,k),k[-1]))
        u,l=map(order,(x,y))
        gap=lambda a: (v(a,order(a)[1])/v(a,order(a)[0])-1)*1.e6
        worst=max(abs(v(y,k)/v(x,k)-1)*1.e6 for k in kk)
        rows.append([*label,len(kk),u[0][-1],l[0][-1],fstr(v(x,u[0])),fstr(v(y,l[0])),fstr(worst),
           fstr(gap(x)),fstr(gap(y)),sum(x[k]['mode']!=y[k]['mode']for k in kk),sum(a!=b for a,b in zip(u,l))])
    data=io.StringIO(newline='')
    w=csv.writer(data,lineterminator='\n')
    w.writerow('ratio speed_rad_s candidates worksheet_id report_id worksheet_um_per_N report_um_per_N max_change_ppm worksheet_gap_ppm report_gap_ppm changed_sectors changed_rank_positions'.split())
    w.writerows(rows)
    payload=data.getvalue().encode('utf8')
    f=out/'tower_effect.csv'
    if write:f.write_bytes(payload)
    need(f.read_bytes()==payload,'Derived table')
    print('Maximum relative deviation from rational integration',err)
    print('Max change in worst gain ppm',max(float(r[7])for r in rows),
          'smallest runner-up gap ppm',min(min(float(r[8]),float(r[9]))for r in rows))
    print('Changed minimizers',sum(r[3]!=r[4]for r in rows),'changed sectors',sum(r[10]for r in rows),
          'rank positions changed',sum(r[11]for r in rows))
    return rows
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--matlab',required=True)
    p.add_argument('--work',type=Path,required=True)
    x=p.parse_args()
    out=x.work/'controls'/'tower'
    build(x.matlab,out)
    analyse(out,x.work/'run' if (x.work/'run/results/variants.csv').is_file()else None,True)

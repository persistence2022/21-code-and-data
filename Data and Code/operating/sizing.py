from port_basis import *
from pure import recalc
def direct(cfg):
    n,t,best,raw=cfg
    rows=[a for a in raw if int(a['n'])==n and int(a['case'].split('_T')[-1])==t]
    with tempfile.TemporaryDirectory(dir=D)as work:
        _,model,ratio=systems(N,Path(work),n,t,(6,8,10))
    out=[]
    for a in rows:
        e=int(a['external'])
        i='PQ'.index(a['path'])
        om,w,psi,k,d=(float(a[h])for h in ('Omega','omega','azimuth','k_kNm','d_kNsm'))
        y=change_order(model.system[i][om],int(a['H']))
        p=model.sets[i];t0=psi/om
        q={'elastic':1,'stroke':2}[a['quantity']]
        choose=a['id']==best[a['case'],a['command'],e,a['quantity']]
        v=np.array([float(a['blade'+str(j)+'_re'])+1j*float(a['blade'+str(j)+'_im'])for j in (1,2,3)])
        carrier=np.exp(1j*w*t0)
        actual=v/carrier
        z,_,_,err=solve_physical(y,p,p.mi*ratio,k*1000,d*1000,0,w,external=e,amplitudes=actual)
        values=z[q]@np.exp(1j*(w+om*y.orders)*t0)
        rel=abs(values[0]/float(a['amplitude'])-1)
        need(abs(norm(actual)-1)<1.e-12 and rel<1.e-9 and max(err)<1.e-10,'Physical carrier')
        need(float(a['lower'])*(1.-1.e-9)<=values[0].real<=float(a['upper'])*(1.+1.e-9),'Reached demand')
        line=dict(id=a['id'],quantity=a['quantity'],governing=int(choose),t_s=t0,omega=w,amplitude=values[0].real,
                  imaginary=values[0].imag,difference=rel,balance=max(err))
        for j,V in enumerate(actual):
            line['f'+str(j+1)+'_re']=V.real
            line['f'+str(j+1)+'_im']=V.imag
        parts=[]
        for lab in ('C','L','U'):
            num=abs(float(a['sector_'+lab+'_re'])+1j*float(a['sector_'+lab+'_im']))**2
            parts.append(num)
            line[lab+'_share']=num
        need(abs(sum(parts)-1.)<1e-11,'Unit allocation')
        out.append(line)
    return out
def compare(base,combined):
    out=[]
    for v in base:
        a=next(r for r in combined if r['case']==v['case']and r['command']==v['command']and r['external']=='0')
        row={k:v[k]for k in ['case','command','tension_N','k_kNm','d_kNsm','tip_channels','verdict']}
        for key,other in (('lo','hi'),('hi','lo')):
            F=v['band_force_'+key];U=v['band_travel_'+key]
            F2=float(a['elastic_'+key]);U2=float(a['stroke_'+key])
            row['F_raise_pct_'+key]=100*(F2/v['band_force_'+other]-1.)
            row['U_raise_pct_'+key]=100*(U2/v['band_travel_'+other]-1.)
            A=min(3.60/v['band_force_'+other],1/v['band_travel_'+other])
            B=float(a['input_'+key])
            row['single_'+key]=A
            row['combined_'+key]=B
            row['single_switch_'+key]=F/v['band_travel_'+other]
            row['combined_switch_'+key]=float(a['switch_'+key])
        for key,other in (('lo','hi'),('hi','lo')):
            row['reduction_pct_'+key]=100*(1.-row['combined_'+other]/row['single_'+key])
            row['overprediction_pct_'+key]=100*(row['single_'+key]/row['combined_'+other]-1.)
        need(row['single_lo']>row['combined_hi']and row['single_switch_lo']>row['combined_switch_hi']>3.60,'Coherent comparison')
        out.append(row)
    return out
def evaluate(family):
    c=load(D/(family+'_limits.csv'))
    data=load(D/(family+'_peaks.csv'))
    best={(r['case'],r['command'],int(r['external']),q):r[q+'_id']for r in c for q in ('elastic','stroke')}
    with ProcessPoolExecutor(max_workers=min(jobs(),6))as pool:
        out=list(itertools.chain.from_iterable(pool.map(direct,[(n,t,best,data)for n in (384,576,768)for t in (100,500)])))
    need(len(out)==1176 and sum(a['governing']for a in out)==196,'Demands')
    save(family+'_realization.csv',out)
    print(family,'recovery',max(a['difference']for a in out),max(a['balance']for a in out))
    return c,out
def controls(pure,cases,tests):
    data=[]
    for r in pure:
        for b in (0,1):
            key=(r['case'],r['command'],b)
            x={fam:cases[fam][key]for fam in cases}
            p=dict(case=key[0],command=key[1],external=b,pretension_N=x['sector']['pretension_N'])
            for fam,t in x.items():
                for q in ['elastic','stroke']:
                    h=tests[fam][t[q+'_id'],q]
                    need(h['governing']==1 and float(t[q+'_margin'])>0,'Resolved maximum')
                    shares=np.array([h['f'+str(i)+'_re']**2+h['f'+str(i)+'_im']**2 for i in range(1,4)])
                    axes=np.array([h[c+'_share']for c in ['C','L','U']])
                    if fam in ('sector','equal'):need(max(abs(shares-1/3))<1.e-12,'Uniform amplitude')
                    if fam=='sector':need(max(axes)>1-1.e-12,'One sector')
                    if fam=='local':need(max(shares)>1.-1.e-12 and max(abs(axes-1/3))<1.e-12,'One blade')
                    if fam=='combined':p[q+'_share']=shares[0]
                for v in ['elastic','stroke','switch','input']:
                    for a in ['lo','hi']:p[fam+'_'+v+'_'+a]=float(t[v+'_'+a])
            for q in ['elastic','stroke']:
                S,E,L,M=[(p[f+'_'+q+'_lo'],p[f+'_'+q+'_hi'])for f in ('sector','equal','local','combined')]
                need(S[1]<E[0]and E[1]<L[0]and L[1]<M[0]and M[1]<np.sqrt(3.)*S[0],'Load classes')
                if b==0:
                    label={'elastic':'force','stroke':'travel'}[q]
                    need(r['band_'+label+'_lo']<=S[1]and r['band_'+label+'_hi']>=S[0],'Separate sector comparison')
            for a,c in [('lo','hi'),('hi','lo')]:
                for u,v,lab in [('sector','equal','phase'),('sector','local','one_blade'),('local','combined','free_from_local'),('sector','combined','total'),('equal','combined','free_from_equal')]:
                    p[lab+'_pct_'+a]=100*(1.-p[v+'_input_'+c]/p[u+'_input_'+a])
            data.append(p)
    save('allocation.csv',data)
    print('Matched comparisons',len(data))
def run():
    pure=recalc()
    cases={};tests={}
    for fam in ['sector','equal','local','combined']:
        c,e=evaluate(fam)
        cases[fam]={(v['case'],v['command'],int(v['external'])):v for v in c}
        tests[fam]={(v['id'],v['quantity']):v for v in e}
    tab=compare(pure,list(cases['combined'].values()))
    controls(pure,cases,tests)
    save('sizing.csv',tab)
    print('Allowance reductions',min(a['reduction_pct_lo']for a in tab),max(a['reduction_pct_hi']for a in tab))
if __name__=='__main__':run()

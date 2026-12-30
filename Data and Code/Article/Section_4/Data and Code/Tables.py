from pathlib import Path
import csv
from decimal import Decimal as D, ROUND_FLOOR, ROUND_CEILING, getcontext
from io import StringIO
getcontext().prec=64
home=Path(__file__).resolve().parent
root=home.parent
dest=home/'Rendered'/'Tables'
dest.mkdir(parents=True,exist_ok=True)
def rows(file):
    with file.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f,strict=True))
def source(file):
    return rows(root/'Tables'/'data'/file)
def write(n,names,data):
    buf=StringIO(newline='')
    w=csv.writer(buf)
    w.writerow(names.split()); w.writerows(data)
    raw=buf.getvalue().encode('utf-8-sig')
    f=dest/f'Table_{n}.csv'
    f.write_bytes(raw)
    if raw!=(root/'Tables'/f.name).read_bytes():
        raise ValueError(f'Check the calculation inputs for Table {n}')
    print(f'Table {n} matches all {len(data)} data rows.')
def fixed(x,k):
    return f'{D(x):.{k}f}' if D(x)!=0 else '0'
def sci(x):
    m,e=f'{D(x):.4e}'.split('e')
    return f'{m}e{int(e)}'
def bounds(lo,hi,digits):
    t=D(1).scaleb(-digits)
    if D(lo)>D(hi):raise ValueError('Inverted interval')
    return [str(D(x).quantize(t,rounding=op)) for x,op in ((lo,ROUND_FLOOR),(hi,ROUND_CEILING))]
geo=rows(root/'Figures'/'Figure_7'/'data'/'geometry.csv')
a=[]
for j,(p,q) in enumerate(zip(geo[:8],geo[8:],strict=True)):
    assert p['x_m']==q['x_m'] and p['profile']=='0' and q['profile']=='1'
    assert int(p['node'])==int(q['node'])==j
    a.append([{0:'Root',7:'Tip'}.get(j,str(j)),fixed(p['x_m'],4)]+
             [fixed(r[k],6)for k in ('e_m','fy','M_m')for r in (p,q)])
write(2,'Point x_m offset_P_m offset_Q_m transverse_P_per_tension transverse_Q_per_tension arm_P_m arm_Q_m',a)
b=[]
for r in source('Matched_settings.csv'):
    mismatch=max(abs(D(r[key+'_P'])/D(r[key+'_Q'])-1)for key in ('beta','A_FE_m_N','R_FE_m_N'))
    joint=bounds((D(r['minimax_ratio_lower'])-1)*100,(D(r['minimax_ratio_upper'])-1)*100,4)
    assert all(D(r['printed_upper_'+name+'_pct'])<=D(joint[1])for name in 'PQ')
    b.append([r['calibration'],r['elements'],r['H'],sci(mismatch),
              fixed(r['k_kN_m'],6),fixed(r['d_kNs_m'],6)]+joint)
write(3,'Calibration Elements H max_relative_mismatch k_kN_m d_kNs_m joint_lower_pct joint_upper_pct',b)
c=[]
for r in source('Grid_comparison.csv'):
    joint=bounds(r['lower_pct'],r['upper_pct'],5)
    given=bounds(r['retained_low_pct'],r['retained_high_pct'],5)
    c.append([r['amplitude_m'],r['n_el'],r['H'],{'fixed':'Frozen','refit':'Refit'}[r['geometry']],
              sci(r['rel_beta'])]+joint+given)
write(4,'a_m Elements H Path modal_relative_mismatch joint_lower_pct joint_upper_pct retained_lower_pct retained_upper_pct',c)

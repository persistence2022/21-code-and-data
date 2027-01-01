from pathlib import Path
import csv,sys
from decimal import Decimal,ROUND_FLOOR,ROUND_CEILING
def stable(v,n=4):return format(float(v),'.'+str(n)+'f')
def limit(v,up,n=4,factor=1,base=0):
 q=(Decimal(str(v))-Decimal(base))*Decimal(factor)
 z=q.quantize(Decimal(1).scaleb(-n),rounding=ROUND_CEILING if up else ROUND_FLOOR)
 return format(z,'f')
dc=Path(__file__).resolve().parents[1]
ze=dc/'operating'
def rows(p):
    with p.open(encoding='utf-8-sig',newline='')as f:
        return list(csv.DictReader(f))
def datatable(d,n,title,labels,content,widths,note):
    latex={'$ω_!F$':'ω_F','$ω_!U$':'ω_U'}
    def code(t):
        for k,s in latex.items():t=t.replace(k,s)
        return t.replace('$','').replace('|','\n')
    keys=list(map(code,labels))
    if len(set(keys))!=len(keys):raise ValueError('Ambiguous column name')
    d.mkdir(parents=True,exist_ok=True)
    fn=d/('Table_S'+str(n)+'.csv')
    with fn.open('w',encoding='utf-8-sig',newline='')as fp:
        out=csv.writer(fp)
        out.writerow(keys)
        for row in content:
            if len(row)!=len(keys):raise ValueError('Table width')
            out.writerow(row)
def fixedtable(d):
 results=rows(ze/'results/targets.csv')
 contents=[]
 for r in results:
  scalar=r['objective']in ('P','Q')
  typ={'relative':'Relative','common':'Common'}.get(r['objective'],r['objective'])
  val=[limit(r[key],k,4,1 if scalar else 100,0 if scalar else 1)for k,key in enumerate(['lower','upper'])]
  contents.append([['Paired','Tip only'][int(r['external'])],typ,stable(r['k']),stable(r['d']),*val, str(int(r['leaves']))])
 datatable(d,18,'Individual optima and shared tuning under the two force systems',
           ['Loading','Objective','$k$|(kN/m)','$d$|(kN s/m)','Lower','Upper','Boxes'],contents,[16,16,15,15,14,14,12],
           'The 5 MW rotor uses 576 elements per blade, eight sidebands per side, 1.20 m reflection amplitude and zero pretension. Paired includes hub reactions. Tip only omits them. P and Q give minima in μm/N. Relative and Common give excesses in percent above the individual optima and the larger optimum, respectively. Bounds are rounded outwards. The settings locate the upper-bound candidates to four decimals. The final column counts terminal rectangles in the lower-bound search.')
def printtable(d):
 q=dc/'design/results/precision_settings.csv'
 results=rows(q)
 table=[]
 names=[('separate_coarse','576','Separate'),('separate_fine','768','Separate'),('separate_joint','Both','Separate'),
        ('separate_tight','Both','Separate'),('common_tight','Both','Shared'),('measured','Both','Adjusted')]
 for lab,grid,rule in names:
  a=[u for u in results if u['id']==lab]
  digs=max(int(r['decimals'])for r in a)
  a=[u for u in a if int(u['decimals'])==digs]
  assert all(int(u['feasible'])for u in a)
  v=a[0]
  table.append([grid,rule,v['spring_radius'].split('.')[0],v['mass_radius'].split('.')[0],*[stable(a[side][t],digs)for side in (0,-1)for t in ('k','d')],limit(max(float(p['excess_U'])for p in a),True)])
 datatable(d,19,'Feasible commands at the displayed precision',
      ['Grid','Rule','Tune','Inertia','$k$ on P','$d$ on P','$k$ on Q','$d$ on Q','Upper'],table,[9,13,8,8,15,15,15,15,15],
      'Tune gives the common half-width for stiffness and damping errors in ppm. Inertia gives the inertance half-width in ppm, or the residual half-width after adjustment for readings within 100 ppm. Stiffness is in kN/m and damping in kN s/m. The adjusted row lists the baselines in Eq. (41) of the main article. The last column bounds the excess over the larger nominal optimum in ppm using the displayed commands. Rows labelled Both apply the same commands on both grids.')
def limits_table(d):
 rr=[]
 for e in ('0','1'):
  for family,lab in zip(('sector','equal','local','combined'),('Cyclic','Equal','One blade','Free'),strict=True):
   a,=[a for a in rows(ze/'results'/(family+'_limits.csv'))if a['case']=='n576_H8_T500'and a['command']=='retain'and a['external']==e]
   def mid(s):return stable((float(a[s+'_lo'])+float(a[s+'_hi']))/2)
   rr.append([['Paired','Tip only'][int(e)],lab,mid('elastic'),stable(a['elastic_omega']),mid('stroke'),stable(a['stroke_omega']),mid('switch'),mid('input')])
 datatable(d,20,'Single-device gains and admissible input at 131.9469 kN',
      ['Loading','Pattern','Force|(N/N)','$ω_!F$|(rad/s)','Travel|(μm/N)','$ω_!U$|(rad/s)','Switch|(MN/m)','Input|(N/μm)'],rr,[13,15,13,13,13,13,13,13],
      'The 5 MW rotor retains the unloaded command at 1.20 m with 576 elements and eight orders per side. Force is the elastic increment. The carriers $ω_!F$ and $ω_!U$ give near-peak force and travel, respectively. All force peaks occur on P at 1.27 rad/s and travel peaks on Q at 0.75 rad/s. Switch is their ratio. Input is per unit travel allowance at 3.60 MN/m. Gains, switch ratios and input limits are interval midpoints. Cyclic admits one sector. Equal fixes equal amplitudes with free phases. One blade selects a single loaded blade. Free admits any complex distribution of unit norm.')

if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    if out.is_relative_to(dc.parent):raise ValueError('Use an external directory')
    for operation in (fixedtable,printtable,limits_table):operation(out)

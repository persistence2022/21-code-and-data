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

def reading_table(d,emit=datatable):
 data=rows(dc/'design/results/distance_information.csv')
 res={(int(r['grids']),r['policy'],int(float(r['b']))):r for r in data}
 body=[]
 for b in sorted({k[2]for k in res}):
  a=[res[2,m,b]for m in ('shared','identified')]
  row=[str(b)]
  for r in a:
   row.extend([limit(r['lower_ppm'],False),limit(r['upper_ppm'],True)])
  body.append(row)
 emit(d,21,'Minimum peak excess as a function of inertance measurement accuracy',
      ['Reading|error','Unknown|lower','Unknown|upper','Known|lower','Known|upper'],body,[18,20,20,20,20],
      'All entries are in ppm. Unknown and Known refer to overlapping and disjoint sets of stationary readings. The first column bounds the absolute error in the reported inertance deviation. The true deviation is within 100 ppm and both tuning errors are within 1000 ppm. Lower bounds apply to every rule. Upper bounds use the interpolated commands on the two design grids. Both use the larger nominal optimum of each grid and round outwards.')
def endpoints_table(d,emit=datatable):
 data=rows(dc/'design/results/policy_ends.csv')
 extra=rows(dc/'design/results/transfer_boxes.csv')
 body=[]
 for b in sorted({int(r['b'])for r in extra}):
  for path in ('shared','P','Q'):
   subset=sorted([r for r in data if r['path']==path and int(r['b'])==b],key=lambda r:int(r['c']))
   if len(subset)==1 and b==100:subset*=2
   assert len(subset)==2 and [int(r['c'])for r in subset]==[b-100,100-b]
   line=[str(b),'Both'if path=='shared'else path,str(100-b)]
   line.extend(stable(u[p])for u in subset for p in ('k','d'))
   for n in (960,1152):
    a=[float(p['upper_ppm'])for p in extra if int(p['b'])==b and int(p['n'])==n and
        (p['policy']=='shared' if path=='shared'else p['policy']=='identified'and p['path']==path)]
    assert len(a)==(2 if path=='shared'else 1)
    line.append(limit(max(a),True))
   body.append(line)
 emit(d,22,'Endpoint commands and upper bounds on two finer grids',
      ['Error','Path','Span','$k_-$','$d_-$','$k_+$','$d_+$','960','1152'],body,[8,8,8,13,13,13,13,15,15],
      'Error and Span give the maximum reading error and the largest possible centre of the clipped interval, respectively, in ppm. The two command pairs give stiffness in kN/m and damping in kN s/m at the negative and positive endpoints. Rows marked Both apply one command to either path. The last columns bound the excess in ppm over the larger nominal optimum on the indicated grid. The number of elements per blade is 960 or 1152 with 12 or 14 orders per side, respectively. Negative entries place the peak below the reference. The true deviation and tuning errors follow Table S21. The commands remain fixed across grids.')

def recalibrated_table(d,emit=datatable):
 folder=dc/'design'
 old=[q for base in ('policy','transfer')for q in rows(folder/'results'/(base+'_boxes.csv'))]
 alt=folder/'independent/calibrated'
 data=rows(alt/'calibrated_boxes.csv')
 refs=rows(alt/'calibrated_references.csv')
 stab=rows(alt/'calibrated_stability.csv')
 body=[]
 for ref in sorted(refs,key=lambda q:int(q['n'])):
  n=ref['n']
  initial,={q['ref_hi']for q in old if q['n']==n}
  part=[q for q in data if q['n']==n]
  assert len(part)==8 and all(q['ref_lo']==ref['lower'] and q['ref_hi']==ref['upper'] for q in part)
  def larger(b,key):
   both=[float(q[key])for q in part if float(q['b'])==b]
   assert len(both)==2
   return max(both)
  factor=1.e6*(float(ref['alpha'])/float(ref['alpha_before'])-1.)
  mixed=1.e6*(larger(53,'gain_lower')/float(initial)-1.)
  dyn=1.e6*(1.-max(float(q['ceiling'])for q in stab if q['n']==n))
  row=[n,stable(factor),limit(mixed,False)]
  row.extend(limit(larger(b,'upper_ppm'),True)for b in (53,25,17,100))
  row.append(limit(dyn,False))
  body.append(row)
 assert len(body)==4
 emit(d,23,'Effect of recalibrating structural damping on four tuning decisions',
      ['Grid','Change','Fixed|53','Both|53','Both|25','Reading|17','Path|only','Decay'],body,[10,11,14,14,14,15,15,12],
      'Grid gives elements per blade. Change is the relative shift in the mass-proportional damping coefficient in ppm. The next five columns give peak excess in ppm for the commands in Table S22. Fixed gives a lower bound at 53 ppm using the original reference. The next four columns use the recalibrated reference and give upper bounds for the two measurements together, the inertance reading alone or the path alone. Numbers in the headings give the reading error bound in ppm. Decay is a lower bound in ppm on the distance of the reduced multiplier modulus below unity. Bounds round outwards.')

if __name__=='__main__':
    out=Path(sys.argv[1]).resolve()
    if out.is_relative_to(dc.parent):raise ValueError('Use an external directory')
    for operation in (fixedtable,printtable,limits_table,reading_table,endpoints_table,recalibrated_table):operation(out)

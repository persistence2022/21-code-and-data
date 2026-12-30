from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import csv,json,hashlib,collections,math

I=Path(__file__).resolve().parent
from locations import NUMERICAL as C, OBS
P=10**6
CAP=Q(1001,1000)
GUARD=Q(2,10**10)
FORMAL=tuple('n576_H8_load'+m for m in ('0','100','500'))
LABELS=('pilot',)+FORMAL
BOTH={'coarse':'CC','fine':'FF','joint':'FC'}
DIRECTION=((-1,1),(1,-1))
CHANNEL=set(product((Q('.75'),Q(1),Q('1.27')),(1,2,3)))
def need(b,msg):
    if not b:raise ValueError(msg)
def rows(p):
    with p.open('r',encoding='utf-8-sig',newline='')as fp:return list(csv.DictReader(fp))
def one(seq,s):
    a=list(seq);need(len(a)==1,s)
    return a[0]
def onefile(p):return one(rows(p),'Singleton '+str(p.name))
def hashfile(p):
    with p.open('rb')as inp:return hashlib.file_digest(inp,'sha256').hexdigest()
def at(r,*fields):return tuple(Q(r[k])for k in fields)
def cmd(r):return at(r,'k_kNm','d_kNsm')
def close(x,y,tol=Q('1e-24')):return abs(x-y)<=tol
def apply(pt,signs,r):return tuple(v*(P+u*r)/P for v,u in zip(pt,signs,strict=True))
def match(kd,key):return all(close(x,y,Q('1e-12'))for x,y in zip(kd,key,strict=True))
def scale(lo,hi,ref):
    need(0<lo<=hi and 0<ref[0]<=ref[1],'Gain interval')
    return (lo/ref[1]-CAP)*P,(hi/ref[0]-CAP)*P
def choose(a,b):
    return 'exceeds'if a>0 else 'below or equal'if b<=0 else 'open'
def refread(f):
    x=onefile(f/'reference.csv')
    a,b=at(x,'lower','upper')
    need(a==max(at(x,'old_low','fresh_low'))and b==min(at(x,'old_high','fresh_high'))
         and Q(x['Q_upper'])<a<=b and b/a<=1+Q('4.0001e-8'),'Reference intersection')
    return a,b

def tree(f,h,pair,refs,summary,replay):
    terminal=onefile(f/'domains.csv')
    need(int(terminal['ppm'])==h+1==int(summary['excluded_ppm'])and
         terminal['pending']=='0'and terminal['excluded']=='1'and
         at(terminal,'threshold','guard_ppm')==(CAP+GUARD,GUARD*P),'Guarded next integer')
    proposal=rows(f/'proposal.csv')
    w=rows(f/'witnesses.csv')
    need(len(proposal)==len(w)==2,'Two lower witnesses')
    for k,(a,b)in enumerate(zip(w,proposal,strict=True)):
        need(a['mesh']==b['grid']==pair[k] and int(a['route'])==int(b['route'])==k
             and int(a['ppm'])==h+1 and at(a,'u','v')==DIRECTION[k]
             and Q(a['reference'])==refs[pair[k]][1]and
             at(a,'Omega','sector')==((Q('1.27'),3),(Q('.75'),1))[k]and
             all(Q(a[key])==Q(b[key])for key in ('u','v','omega','k_kNm','d_kNsm')),
             'Witness grid or denominator')
    s=rows(f/'leaves.csv')
    dep=max(int(a['level'])for a in s)
    need(0<dep<=18 and dep==int(terminal['max_depth'])==int(summary['depth'])
         and len(s)==len(replay)==int(terminal['leaves'])==int(summary['leaves']),'Tree size')

    intervals=[]
    for a in s:
        d,i=int(a['level']),int(a['key'])
        need(0<=d<=dep and 0<=i<4**d,'Quadtree key')
        units=4**(dep-d)
        intervals.append((units*i,units*(i+1)))
    end=0
    for l,r in sorted(intervals):
        need(l==end and r>l,'Quadtree overlap or gap');end=r
    need(end==4**dep,'Quadtree boundary')
    gap=min(Q(u['minimum'])for u in s)
    need(gap==Q(terminal['minimum']) and gap>=CAP+GUARD
         and close((gap-CAP)*P,Q(summary['least_lower_minus_cap_ppm'])),'Minimum support')
    for a,b in zip(s,replay,strict=True):
        need(all(a[v]==b[v]for v in ('key','level','weight'))and 0<=Q(a['weight'])<=1
             and Q(b['combined'])>=CAP+GUARD and close(Q(a['minimum']),Q(b['combined']),Q('1e-10'))
             and all(0<=Q(b[v])<Q('1e-10')for v in ('support_difference','centre_difference','contraction_difference')),
             'Reconstructed support')
    return len(s)

def nested(c,path,label,grid,z,h,base):
    t=onefile(path/'parent.csv')
    parent=at(t,'parent_k','parent_d')
    def reach(initial):
        return tuple(max(abs((v*(P+j*h))/orig-P)for j in(-1,1))for v,orig in zip(z,initial,strict=True))
    old=reach(base);current=reach(parent)
    use=max(old)<=1000
    need(int(t['reused'])==int(use)and parent==(base if use else z)and max(current)<=1000
         and all(close(x,y)for x,y in zip(old+current,at(t,'old_k_ppm','old_d_ppm','k_ppm','d_ppm'),strict=True))
         and (label=='pilot'or use),'Translated rectangle')
    domain=(c/('radius_results'if grid=='C'else'mesh_results')/label)if use else path
    slab=[a for a in rows(domain/'slabs.csv')if a.get('policy','1')=='1']
    inc=tuple(max(Q(x['increment'])for x in slab if int(x['route'])==i)for i in range(2))
    need(all(cmd(x)==parent for x in slab)and inc==at(t,'increment_P','increment_Q')and min(inc)>0,'Slab remainder')
    return inc

def box(folder,grid,z,h,ref,inc,diagnostic):
    transfer=rows(folder/'transfer.csv');audit=rows(folder/'decision.csv')
    points=rows(folder/'points.csv');bands=rows(folder/'bands.csv')
    need(len(transfer)==len(points)==8 and len(bands)==72 and len(audit)==2,'Corner rows')
    for route,s in enumerate(audit):
        branch=[row for row in transfer if int(row['receiver'])==route]
        need(len(branch)==4,'Four realized corners')
        data={}
        for key in product((-1,1),repeat=2):
            r=one((u for u in branch if match(cmd(u),apply(z,key,h))),'Realized setting')
            value=at(r,'gain_low','gain_high')
            data[key]=value
            which=r['scan']
            p=one((x for x in points if x['run']==which),'Scan key')
            b=[v for v in bands if v['run']==which]
            need(len(b)==9 and {(Q(k['Omega']),int(k['sector']))for k in b}==CHANNEL
                 and all(at(k,'left','right','gap')==(5,9,0)and cmd(k)==cmd(r)and
                         int(k['route'])==route and 0<Q(k['lo'])<=Q(k['hi'])for k in b),'Nine channel intervals')
            need(value==tuple(max(Q(u[name])for u in b)for name in ('lo','hi'))==at(p,'lower','upper')
                 and value[1]/value[0]<=1+Q('1.0002e-8')and at(r,'common_low','common_high')==ref
                 and int(p['screened_evals'])==sum(int(u['evals'])for u in b),'Peak and reference')
            diagnostic[(route,which)]=(r,p,b)
        u=DIRECTION[route]
        lo,hi=data[u]
        delta=lo-max(v[1]for k,v in data.items()if k!=u)
        need(at(s,'u','v')==u and s['grid']==grid and cmd(s)==z and int(s['ppm'])==h
             and s['strict']=='1'and int(s['route'])==route and delta>4*inc[route]
             and at(s,'gap','four_remainders','gain_low','gain_high')==(delta,4*inc[route],lo,hi),'Strict corner check')
        lower,upper=scale(lo,hi,ref)
        need(close(lower,Q(s['lower_ppm']))and close(upper,Q(s['upper_ppm']))and
             s['decision']=='pass'and upper<=0,'Ratio and sign')
    return audit

def slicecheck(base,label,s,refs):
    lines=rows(base/'section.csv');pts=rows(base/'zeros.csv')
    need((len(lines),len(pts))==(964,4),'Number of slices')
    h=int(s['feasible_ppm'])
    spots={}
    for z in pts:
        i,r=int(z['route']),int(z['ppm'])
        g=BOTH['joint'][i]
        need(z['case']==label and r in (h,h+1)and z['grid']==g and at(z,'u','v')==DIRECTION[i]
             and at(z,'k_print','d_print')==cmd(s)and Q(z['reference'])==refs[g][1]
             and abs(Q(z['residual_ppm']))<Q('1e-7'),'Section denominator or units')
        grid=[a for a in lines if a['route']==str(i)and a['ppm']==str(r)]
        need([Q(a['offset_Nm'])for a in grid]==[Q(j,100)for j in range(-120,121)]
             and all(all(a[k]==z[k]for k in z if k not in ('crossing_Nm','residual_ppm'))for a in grid),'Section displacement')
        x=Q(z['crossing_Nm']);y=[Q(t['excess_ppm'])for t in grid]
        need(all((b-a)*(2*i-1)>0 for a,b in zip(y,y[1:])),'Section monotonicity')
        j=math.floor(100*x)+120
        need(0<=j<240 and y[j]*y[j+1]<=0 and
             abs(y[j]+(x*100+120-j)*(y[j+1]-y[j]))<Q('5e-6'),'Crossing at a fixed carrier')
        spots[r,i]=x
    need(len(spots)==4 and spots[h,0]<0<spots[h,1] and spots[h+1,0]>spots[h+1,1],'Crossing order')

def tabrow(tension,name,coord,left,right,pct):
    upper=Q(math.ceil(pct*P),P)
    need(0<upper<Q('.1')and left+1==right,'Printed pass and fail')
    return [Q(round(tension/1000,4)),name,*coord,left,right,upper]
def audit(c,labels=LABELS):
    x=c/'cross_results'
    meta=json.loads((x/('dependencies.json' if c.resolve()==I.parent/'numerical' else 'inputs.json')).read_text('utf8'))
    key='anchor_results/selection/winner.csv'
    need(meta['upstream'][key]==hashfile(c/key),'Selection dependency')
    all_rows=rows(x/'comparison.csv');observed=rows(x/'corners.csv')
    cells=[];counts=collections.Counter()
    evidence={}
    for label in labels:
        g=x/label
        refs={k:refread(g/k)for k in 'CF'}
        old=rows(c/'border_results'/label/'comparison.csv')
        route=old[0];kept=cmd(route)
        fixed=int(route['pass_ppm'])
        if label!='pilot':
            coarse=[r for r in rows(c/'radius_results/cases.csv')if r['case']==label and r['policy']=='retuned']
            residual=max([Q(v['upper_pct'])for v in coarse]+[Q(v['effective_high_pct'])for v in old])
            tension=Q(rows(c/'radius_results'/label/'reassembled.csv')[0]['tension_N'])
            need(len(coarse)==len(old)==2 and all(cmd(r)==kept for r in coarse+old),'Prior common command')
            cells.append(tabrow(tension,'Fixed',kept,fixed,int(route['fixed_out_ppm']),residual))
        pp=rows(g/'support.csv')
        pool={r['policy']:r for r in all_rows if r['case']==label}
        need(set(pool)==set(BOTH)and len(pp)==sum(int(r['leaves'])for r in pool.values()),'Policy count')
        for name,entry in pool.items():
            pair=BOTH[name];folder=g/name
            t=onefile(folder/'trials.csv')
            h=int(t['ppm']);z=cmd(t)
            need(entry['P_grid']+entry['Q_grid']==pair and cmd(entry)==z and t['decision']=='pass'
                 and entry['feasible_ppm']==str(h)and entry['integer_resolved']=='1'and
                 int(entry['fixed'])==fixed and int(entry['attempts'])==1 and
                 Q(entry['min_guard_ppm'])==GUARD*P,'Integer end points')
            counts['leaf']+=tree(folder,h,pair,refs,entry,[r for r in pp if r['policy']==name])
            group=[]
            for grid in sorted(set(pair)):
                f=folder/'test0'/grid
                inc=nested(c,f,label,grid,z,h,kept)
                diag={};dec=box(f,grid,z,h,refs[grid],inc,diag)
                for u in dec:
                    q=one((row for row in observed if row['case']==label and row['policy']==name and
                           row['grid']==grid and row['route']==u['route']),'Corner summary')
                    need(all(u[key]==q[key]for key in u),'Corner evidence link')
                group+=dec
                counts['corner_actions']+=len(diag)
                evidence[label,name,grid]=(refs,t,diag,inc)
            l,r=(max(Q(a[v])for a in group)for v in ('lower_ppm','upper_ppm'))
            need((l,r)==at(t,'worst_low','worst_high')and r==Q(entry['upper_minus_cap_ppm'])<0,'Common upper end')
            if label!='pilot':
                cells.append(tabrow(tension,{'coarse':'576','fine':'768','joint':'Joint'}[name],z,h,h+1,Q(1,10)+r/10000))
        rho=[int(pool[k]['feasible_ppm'])for k in BOTH]
        need(fixed<rho[2]<rho[0]==rho[1],'Retuning comparison')
        slicecheck(g,label,pool['joint'],refs)
    if tuple(labels)==LABELS:
        paper=rows(c/'paper_tables/Table_6.csv')
        need(len(paper)==len(cells)==12 and len(all_rows)==12 and len(observed)==32 and
             counts=={'leaf':1956,'corner_actions':128},'Number of model and table records')
        for r,b in zip(paper,cells,strict=True):
            a=[Q(u)if j!=1 else u for j,u in enumerate(r.values())]
            need(a==b,'Outward rounding or table order')
        for col,f in [('upstream',c),('files',x)]:
            need(all(hashfile(f/key)==sha for key,sha in meta[col].items()),'Input record '+col)
    print('Trees, leaves, gain evaluations and printed rows',len(labels)*3,counts['leaf'],counts['corner_actions'],len(cells))
    return evidence

def paired(c,evidence,home,label):

    directory=home/label
    xm=c/'cross_results'
    times=rows(directory/'cost.csv');peaks=rows(directory/'peaks.csv')
    bands=rows(directory/'all_sectors.csv')
    need(len(peaks)==len(times)==32 and len(bands)==288,'Paired peak inventory')
    totals=collections.Counter()
    seen=set();trials=collections.defaultdict(dict)
    tags=['case','command','grid','route','scan']
    for t,b in zip(peaks,times,strict=True):
        name,g=t['command'],t['grid']
        i,run=int(t['route']),t['scan']
        key=tuple(t[k]for k in tags)
        need(key not in seen and label==t['case']and list(key)==[b[k]for k in tags]and
             0<Q(b['seconds'])and (label,name,g)in evidence,'Paired setting')
        seen.add(key)
        ref,trial,detail,inc=evidence[label,name,g]
        need((i,run)in detail,'Ordered scan')
        entry,p,fast=detail[i,run]
        need(cmd(t)==cmd(entry)and at(t,'fast_low','fast_high')==at(entry,'gain_low','gain_high')
             and at(t,'fast_calls','local_calls','earlier_control')==at(p,'screened_evals','search_evals','checked')
             and t['residual_checks']=='1','Original scan pair')
        first,last=at(t,'base_low','base_high')
        a,z=at(t,'fast_low','fast_high')
        shared=(max(a,first),min(z,last))
        need(shared[0]<=shared[1]and shared==at(t,'intersection_low','intersection_high')and
             0<first<=last and last/first<=1+Q('1.0002e-8'),'Paired intersection')
        if p['checked']=='1':
            need((first,last,Q(t['base_calls']))==at(p,'original_lower','original_upper','original_evals'),'Recorded control')
        lo,hi=scale(first,last,ref[g])
        need(all(close(x,y)for x,y in zip((lo,hi),at(t,'base_low_ppm','base_high_ppm'),strict=True))and
             choose(lo,hi)==t['decision']==choose(*scale(a,z,ref[g]))=='below or equal','Baseline decision')
        trials[name,g,i][cmd(t)]=(first,last)
        part=[r for r in bands if key==tuple(r[k]for k in tags)]
        need(len(part)==9 and {(Q(r['Omega']),int(r['sector']))for r in part}==CHANNEL,'Paired channels')
        for u in part:
            y=one((q for q in fast if at(q,'Omega','sector')==at(u,'Omega','sector')),'Frequency channel')
            need(at(y,'lo','hi','evals')==at(u,'fast_low','fast_high','fast_calls')and
                 max(at(u,'base_low','fast_low'))<=min(at(u,'base_high','fast_high'))and
                 int(u['base_calls'])>0,'Channel overlap')
        need((first,last)==tuple(max(Q(y['base_'+k])for y in part)for k in ('low','high'))and
             all(sum(int(y[v])for y in part)==int(t[v])for v in ('base_calls','fast_calls')),'Peak totals')
        for k in ('base_calls','fast_calls','local_calls','residual_checks','earlier_control'):totals[k]+=int(t[k])
    need(len(trials)==8 and all(len(block)==4 for block in trials.values()),'Complete paired boxes')
    for (name,g,i),p in trials.items():
        ref,t,detail,inc=evidence[label,name,g]
        tag=apply(cmd(t),DIRECTION[i],int(t['ppm']))
        best=one((key for key in p if match(key,tag)),'Expected adverse corner')
        need(p[best][0]-max(value[1]for k,value in p.items()if k!=best)>4*inc[i],'Baseline dominant corner')
    witness=rows(xm/label/'joint/witnesses.csv')
    probes=rows(directory/'fixed_frequency.csv');stats=collections.Counter()
    need(len(probes)==36,'Point probes')
    ref=evidence[label,'joint','C'][0]
    for name,g,i,role in product(BOTH,'CF',range(2),('nominal','adverse','reverse')):
        r=one((q for q in probes if (q['command'],q['grid'],int(q['route']),q['signs'])==(name,g,i,role)),'Point key')
        t=evidence[label,name,BOTH[name][0]][1]
        direct={'nominal':(0,0),'adverse':DIRECTION[i],'reverse':DIRECTION[1-i]}[role]
        need(label==r['case']and r['radius']==t['ppm']and
             match(cmd(r),apply(cmd(t),direct,int(t['ppm'])))and
             at(r,'Omega','omega','sector')==at(witness[i],'Omega','omega','sector'),'Physical setting swap')
        y,z=at(r,'low_um_per_N','high_um_per_N')
        gain,loc,err=at(r,'direct_um_per_N','retained_um_per_N','omitted_um_per_N')
        need(y<=gain<=z and y<=loc<=z and err>=0 and close(y,loc-err-gain/Q(10**10),Q('1e-21'))and
             z>=loc+err and z/y<1+Q('1e-7'),'Point enclosure')
        for j,n in enumerate((g,'F'if g=='C'else'C')):
            l,u=scale(y,z,ref[n])
            a,b=at(r,*[('other_reference_'if j else'')+k+'_ppm'for k in ('low','high')])
            need(close(a,l,Q('1e-20'))and close(b,u,Q('1e-20'))and
                 choose(l,u)==r['other_reference_decision'if j else'decision_at_point'],'Swapped denominator')
        if name=='joint'or BOTH[name][0]==g:need(r['decision_at_point']!='exceeds','Contradicted feasible command')
        if r['decision_at_point']=='exceeds':stats[name,g,i,role]+=1
    if directory.resolve().is_relative_to(I.parent/'observations'):
        with (I.parent/'Files.csv').open(encoding='utf-8-sig',newline='') as fp:
            hashes={r['File']:r['SHA256'] for r in csv.DictReader(fp)}
        need(all(hashfile(f)==hashes[f.relative_to(I.parent.parent).as_posix()] for f in directory.glob('*.csv')),'Paired source data')
    else:
        rec=json.loads((directory/'run.json').read_text('utf8'))
        need(rec['source']==hashfile(I/'full_scan_check.py'),'Full scan source')
        need(rec['environment']==json.loads((xm/'inputs.json').read_text('utf8'))['versions'],'Environment')
        need(rec['cross']==hashfile(xm/'inputs.json')and rec['start']<rec['finish'] and
             rec['csv']=={p.name:hashfile(p)for p in directory.glob('*.csv')},'Scan receipt')
    print(label,'baseline, accelerated, local, residual and previously checked',
          *(totals[k]for k in ('base_calls','fast_calls','local_calls','residual_checks','earlier_control')),
          'point violations',dict(stats))
    return totals,stats

def verify(c=C,home=None,mode='all'):
    if home is None:home=OBS/'scans'
    observations=audit(c)
    if mode=='decision':return
    labels=('pilot',)if mode=='pilot'else LABELS
    for tag in labels:paired(c,observations,home,tag)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Independent decision arithmetic for the discretization comparison.')
    p.add_argument('--mode',choices=['decision','pilot','all'],default='all')
    p.add_argument('--directory',type=Path,help='Optional external paired replay folder')
    x=p.parse_args()
    verify(C,x.directory,x.mode)

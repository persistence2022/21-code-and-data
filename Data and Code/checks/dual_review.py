from pathlib import Path
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from collections import Counter, defaultdict
from itertools import combinations, product
from statistics import median
import hashlib, csv, math
BASE=Path(__file__).resolve().parents[1]
STRAT=('single','equal','slope','envelope')
GROUPS=('implementation','radius','mesh')
CASES=('n576_H8_load0','n576_H8_load100','n576_H8_load500')
V=('k_center','d_center','half_k','half_d')

def check(test,msg):
    if not test:
        raise ValueError(msg)

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as fp:
        yield from csv.DictReader(fp)

def digest(path):
    with path.open('rb') as fp:
        return hashlib.file_digest(fp,'sha256').hexdigest()

def keys(arr,labels):
    out={}
    for r in arr:
        k=tuple(r[t] for t in labels.split())
        check(k not in out,'Duplicate record '+repr(k))
        out[k]=r
    return out

def hull_min(points):






    costs=[max(x,y)for x,y in points]
    for (p,q),(a,b) in combinations(points,2):
        u=p-q
        v=a-b
        if u*v<0:
            t=F(u,u-v)
            z=(1-t)*p+t*a
            check(z==(1-t)*q+t*b,'Diagonal intersection')
            costs.append(z)
    return min(costs)

def value(points,w):
    return min(w*x+(1-w)*y for x,y in points)

def slopes(a,b):
    weights={F(0),F(1)}
    for p,q in zip(a,b,strict=True):
        if p==q:weights.add(F(1,2))
        elif p*q<=0:weights.add(F(q,q-p))
    return weights

def affine():

    total=0
    for a,x,y,b,t,u in product((-1,0,1),repeat=6):
        pairs=[(a+i*x+j*y,b+i*t+j*u)for i,j in product((-1,0,1),repeat=2)]
        lens=slopes([x,y],[t,u])
        best=max(value(pairs,w)for w in lens)
        true=hull_min(pairs)
        check(best==true,'Affine slope cancellation')
        for w in lens:
            c=w*a+(1-w)*b
            check(value(pairs,w)==c-abs(w*x+(1-w)*t)-abs(w*y+(1-w)*u),'Affine identity')
        total+=1
    check(total==729,'Signed stencil size')
    return total

def box(level,num):

    x,y,h,v=map(F,[1000,145,1000,65])
    for digit in reversed(range(level)):
        h/=2;v/=2
        quadrant=(num//4**digit)%4
        x+=h if quadrant in (1,3)else -h
        y+=v if quadrant>=2 else -v
    return [x,y,h,v]

def power(control):

    def change(a,b,c):
        return ((a+b+b+c)/4,(c-a)/2,(a-b-b+c)/4)
    v=[change(*control[t:t+3])for t in (0,3,6)]
    return {(i,j):s for j,column in enumerate(zip(*v,strict=True))
                       for i,s in enumerate(change(*column))}

def local_case(folder,terminal=None):

    q=list(rows(folder/'terms.csv'))
    check([r['path']for r in q]==['P','Q'],'Cell order')
    p,q1=q
    l,n=int(p['level']),int(p['key'])
    geom=box(l,n)
    for a in q:
        check([F(a[v])for v in V]==geom and int(a['level'])==l and int(a['key'])==n,'Command rectangle')
    coeff=[[F(a['b'+str(i)])for i in range(9)]for a in q]
    mat=list(zip(*coeff,strict=True))
    fn=list(map(power,coeff))
    for a,r in zip(fn,q,strict=True):
        check(all(abs(e)<=F(4,10**15)for k,e in a.items()if sum(k)>2),'Unexpected tensor terms')
        check(all(abs(a[k]-F(r[v]))<=F(2,10**15)for k,v in [((1,0),'dx'),((0,1),'dy')]),'Gradient or tensor order')
        check(a[0,0]<=F(r['gain']) and F(r['ratio'])<F(98,100),'Cell tail')
    target=F('1.0010000003')
    def marked(flag):
        v=[a for a in samples if a['is_'+flag]=='1']
        check(len(v)==1,'Marked '+flag)
        return F(v[0]['weight'])
    samples=list(rows(folder/'weights.csv'))
    vals=list(map(lambda a:F(a['weight']),samples))
    check(len(vals)==1003 and vals==sorted(set(vals)) and vals[0]==0 and vals[-1]==1,'Distinct weights')
    for a,w in zip(samples,vals,strict=True):
        check(F(a['target'])==target and abs(F(a['minimum'])-value(mat,w))<F(8,10**16),'Nine line minimum')
    best=hull_min(mat)
    cuts=slopes(*[[F(a[v])for v in ('dx','dy')]for a in q])
    slope=max(cuts,key=lambda w:value(mat,w))
    check(abs(marked('slope')-slope)<F(2,10**15),'Weight cancelling the slope')
    check(abs(value(mat,marked('envelope'))-best)<F(8,10**16),'Hull against envelope')
    single=max(value(mat,F(0)),value(mat,F(1)))
    check(value(mat,marked('single'))==single and marked('equal')==F(1,2),'Endpoint and midpoint')
    equal=value(mat,F(1,2))
    cheap=value(mat,slope)
    check(single<equal<target<cheap<best,'Quadratic counterexample')
    if terminal is not None:
        check((l,n)==(int(terminal['level']),int(terminal['key'])),'Least closed cell')
        check(abs(F(terminal['weight'])-slope)<F(3,10**15) and
              abs(F(terminal['minimum'])-cheap)<F(1,10**15),'Cell lower bound')
    dx,dy=[F(p[z])-F(q1[z])for z in ('dx','dy')]
    scale=max(abs(dx),abs(dy))
    arr=list(rows(folder/'slice.csv'))
    check(len(arr)==201,'Command cut size')
    for j,r in enumerate(arr):
        t=F(r['position'])
        check(abs(t-F(j-100,100))<=F(2,10**16)and
              (int(r['level']),int(r['key']))==(l,n) and F(r['target'])==target and
              abs(F(r['slope'])-slope)<F(3,10**15),'Line coordinate')
        u,v=t*dx/scale,t*dy/scale
        check(abs(F(r['k_kNm'])-geom[0]-geom[2]*u)<F(2,10**13) and
              abs(F(r['d_kNsm'])-geom[1]-geom[3]*v)<F(2,10**13),'Physical cut')
        for label,a in zip('PQ',fn,strict=True):
            lower=sum(c*u**i*v**m for (i,m),c in a.items())
            check(abs(lower-F(r['lower_'+label]))<F(2,10**15) and lower<F(r[label]),'Polynomial support')
            if j:check((F(r[label])-F(arr[j-1][label]))*(1 if label=='P'else -1)>0,'Opposite trends')
    check([F(r['gain'])for r in [p,q1]]==[F(arr[100][k])for k in 'PQ'] or
          max(abs(F(a['gain'])-F(arr[100][k]))for a,k in zip(q,'PQ'))<F(2,10**15),'Cut centre')
    excess=[float((x-target)*10**6)for x in (equal,cheap,best)]
    check([format(e,'.4f')for e in excess]==['-337.8034','0.1407','1.8771'],'Published margins')
    return [l,n,float(slope),float(marked('envelope')),*excess]

def inputs(root,path,labels):
    req={'source/'+p.relative_to(root).as_posix() for p in root.rglob('*.py')
         if p.parent!=root/'plots' and p!=root/'run_all.py'}
    req.update('source/'+p.relative_to(root).as_posix() for folder in ('config','input')for p in (root/folder).rglob('*') if p.is_file())
    req.add('tables/results/rotors.csv')
    for tag,lab in product(GROUPS,labels):
        docs=['geometry','device','comparison','reassembled','witnesses'if tag!='implementation'else'constraints']
        req.update('tables/'+tag+'_results/'+lab+'/'+doc+'.csv'for doc in docs)
    st=list(rows(path/'inputs.csv'))
    check(len(req)==len(st)and req=={r['path']for r in st},'Two-path dependencies')
    for x in st:
        dest=root/x['path'].split('/',1)[1]
        check(digest(dest)==x['sha256'],'Two-path input '+x['path'])

def fixed(root,lab,group,rx):
    init=group=='implementation'
    loc=root/(group+'_results')/lab
    actual=list(rows(loc/('constraints.csv'if init else'witnesses.csv')))
    if init:
        ref,=[v for v in rows(loc/'comparison.csv')if (v['command'],v['group'],v['role'])==('known','all','2')]
        target=1+D(ref['robust_lower_pct'])/100
    else:target=D('1.0010000003')
    pilot=lab=='pilot'
    fine=group=='mesh'
    n,H=(((288,7) if fine else (192,5)) if pilot else ((768,10) if fine else (576,8)))
    check(len(actual)==len(rx)==2,'Adverse pair')
    def integ(r,x):
        return int(r[x])
    ppm=1000 if init else integ(actual[0],'ppm')
    if not init and not pilot:check(ppm==[926,928,931][CASES.index(lab)],'Endpoint ppm')
    for ix,k in enumerate('PQ'):
        r=rx[k]
        point,=[x for x in actual if int(x['route'])==ix]
        check((int(r['n_el']),int(r['H']),int(r['mode_count']))==(n,H,2*n),'Bending space')
        check((D(r['Omega']),integ(r,'sector'))==[(D('1.27'),3),(D('.75'),1)][ix],'Two carrier channels')
        check((integ(r,'sign_k'),integ(r,'sign_d'))==[(-1,1),(1,-1)][ix] and
              (D(r['sign_k']),D(r['sign_d']))==((D(point['k_permille']),D(point['d_permille']))if init else(D(point['u']),D(point['v']))),
              'Two opposite errors')
        check(integ(r,'radius')==ppm and (init or int(point['ppm'])==ppm),'Adverse radius')
        for a,b in [('reference','denominator'if init else 'reference'),('old_gain','gain'),
                     ('omega','omega'),('Omega','Omega'),('sector','sector')]:
            check(abs(D(r[a])-D(point[b]))<D('2.e-13'),'Fixed-carrier identity '+a)
        res=max(abs(D(r[v])/D(r['old_gain'])-1)for v in ('mixed_gain','reduced_gain'))
        check(abs(res-D(r['worst_relative']))<=D('4e-16') and D(r['worst_relative'])<D('5.78e-15'),
              'Two solutions and reference')
        check(all(0<=D(r[v])<D('1e-10')for v in ('free_res','reciprocity','linear_residual','mass_error','energy_error'))and
               D(r['free_res'])<D('1.80e-14'),'Mixed system residuals')
    check(rx['P']['reference']==rx['Q']['reference'],'Common scale')
    return target,max(D(r['worst_relative'])for r in rx.values()),n,H,ppm

def cover(path,rec,bydepth,guard,method):
    name='_'.join(rec[k]for k in ['group','case','rule'])+'.csv'
    check(name==rec['filename'] and digest(path/name)==rec['sha'],'Tree signature '+name)
    depths=defaultdict(set)
    smallest=mid=D('Infinity')
    count,ncut=0,0
    chosen=None
    useful=[]
    for w in rows(path/name):
        l,n=int(w['level']),int(w['key'])
        check(0<=l<=23 and 0<=n<4**l and n not in depths[l],'Leaf identity')
        depths[l].add(n)
        low,one,centre,weight,ratio1,ratio2=[D(w[j])for j in ('minimum','single','centre','weight','P_ratio','Q_ratio')]
        check(min(ratio1,ratio2)>=0 and min(ratio1,ratio2)<D('.98')and
              max(ratio1,ratio2).is_finite() and centre.is_finite() and
              guard<=low<=centre+D('3e-13') and 0<=one<=low and 0<=weight<=1,'Closed rectangle '+name)
        if method=='single':check(weight in (0,1) and one==low,'Single endpoint')
        elif method=='equal':check(weight in (0,D('.5'),1),'Midpoint or endpoint')
        if weight in (0,1):check(one==low,'Endpoint choice')
        if one<guard:useful.append(float(weight))
        if one<D(rec['target']):
            ncut+=1
            if not chosen or (low,n)<(D(chosen['minimum']),int(chosen['key'])):chosen=w
        smallest=min(smallest,low);mid=min(mid,centre);count+=1
    depth=max(depths)
    check(int(rec['levels'])==depth and D(rec['area'])==260000 and count==int(rec['leaves']) and
          smallest==D(rec['least']) and mid==D(rec['centre_min']) and
          int(rec['helped'])==len(useful) and int(rec['helped_at_target'])==ncut,'Terminal statistics')

    check(set(bydepth)==set(range(depth+1)),'Full histogram')
    carry=set()
    total=0
    for level in range(depth,-1,-1):
        bucket=depths[level]
        check(carry.isdisjoint(bucket),'Overlapping sibling sets')
        full=bucket|carry
        total+=len(full)
        check((int(bydepth[level]['closed']),int(bydepth[level]['visits']))==(len(bucket),len(full)),
              'Subdivision counts')
        if level:
            parents=Counter(n//4 for n in full)
            check(parents and set(parents.values())=={4},'Missing siblings')
            carry=set(parents)
        else:check(full=={0},'No root')
    check(3*total+1==count*4 and int(rec['boxes'])==total,'Total visits')
    return total,useful,chosen

def all_cases(code,loc,labels):
    inputs(code,loc,labels)
    key='case group rule'
    sums=keys(rows(loc/'summary.csv'),key)
    hist=keys(rows(loc/'histogram.csv'),key+' level')
    steps=keys(rows(loc/'timing.csv'),key)
    carriers=keys(rows(loc/'witness.csv'),'case group path')
    check(set(sums)==set(steps)==set(product(labels,GROUPS,STRAT)) and
          set(carriers)==set(product(labels,GROUPS,'PQ')),'Test matrix')
    check(len(hist)==sum(1+int(r['levels'])for r in sums.values()),'Histogram length')
    pooled={s:[]for s in STRAT}
    counts=Counter()
    track=[]
    for j,(lab,tag)in enumerate(product(labels,GROUPS)):
        target,worst,n,H,ppm=fixed(code,lab,tag,{k:carriers[lab,tag,k]for k in 'PQ'})
        v=[]
        for z,kind in enumerate(STRAT):
            id0=(lab,tag,kind)
            r=sums[id0]
            check(abs(D(r['target'])-target)<D('3e-16') and
                  abs(D(r['guarded'])-target-D('2e-10'))<D('4e-16')and
                  D(r['max_witness_error'])==worst,'Unrounded target')
            check((int(r['n_el']),int(r['H']),int(r['ppm']))==(n,H,ppm),'Grid assignment')
            cost=D(steps[id0]['seconds'])
            check(cost>0 and cost.is_finite()and int(steps[id0]['order'])==1+(z-j)%4,'Rotating order')
            bins={int(k[-1]):a for k,a in hist.items()if k[:3]==id0}

            size,active,chosen=cover(loc,r,bins,D(r['guarded']),kind)
            if id0==(CASES[0],'radius','slope'):
                local=local_case(loc,chosen)
            v.append(size);counts[kind]+=size
            pooled[kind].extend(active)
        check(v[0]>v[1]>v[2]>v[3],'Observed order at fixed problem')
        track.append([lab,tag,n,H,ppm,*v])
    pilot=labels==('pilot',)
    if not pilot:
        check([counts[k]for k in STRAT]==[361061,50441,2249,1721],'Study totals')
        check([len(pooled[k])for k in STRAT[-2:]]==[534,435]and
              [format(median(pooled[k]),'.4f')for k in STRAT[-2:]]==['0.5374','0.5379'],'Mixed leaf weights')
        recorded=list(rows(Path(__file__).resolve().with_name('subdivision_counts.csv')))
        check(len(recorded)==18 and {(a['case'],a['scenario'],a['method'])for a in recorded}==
              set(product(CASES,GROUPS,['single','slope'])),'Subdivision cases')
        for a in recorded:
            prior=sums[a['case'],a['scenario'],a['method']]
            check(prior['sha']==a['SHA256']and prior['boxes']==a['boxes'],'Subdivision identity')
        table=list(rows(code/'paper_tables/Table_S15.csv'))
        check(len(table)==9,'Table S15 length')
        for it,tr in zip(table,track,strict=True):
            vals=list(it.values())
            check([int(i)for i in vals[1:3]+vals[4:]]==[tr[2],tr[4],*tr[5:]],'Table S15 counts')
            check(vals[0]==['0','26.3894','131.9469'][CASES.index(tr[0])]and
                  D(vals[3])==((D(sums[tr[0],tr[1],'single']['target'])-1)*1000000).quantize(D('0.0001')),
                  'Table S15 target')
        print('Two-path comparison',list(counts.values()),'cut',local)
    return track

def verify(code):
    with localcontext() as ctx:
        ctx.prec=55
        cases=affine()
        p=all_cases(code,code/'coupling_results/pilot',('pilot',))
        z=all_cases(code,code/'coupling_results/formal',CASES)
        print('Affine controls',cases,'checked pilot and formal trees',4*len(p),4*len(z))
        return p+z

if __name__=='__main__':
    verify(BASE/'numerical')

import argparse
import csv
import itertools
import math
import json
from fractions import Fraction as Q
from pathlib import Path

UNIT = 10**38
GRID = 10**14
TAGS = ('locked/primary', 'locked/refined', 'discrete/refined')
ALL = tuple(map(''.join, itertools.product('mp', repeat=5)))
OLD = {'mpmpm', 'pmpmp'}


def need(ok, message):
    if not ok:
        raise ArithmeticError(message)


def read(path):
    with path.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open('w', encoding='utf-8', newline='') as f:
        table = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        table.writeheader()
        table.writerows(rows)


def sqrt_bounds(z):

    need(z >= 0, 'Negative radicand')
    n = math.isqrt((z.numerator * UNIT**2)//z.denominator)
    l = Q(n, UNIT)
    return l, (l if l*l == z else Q(n+1, UNIT))


def fixed(q, grid=GRID):
    k = q*grid
    need(k.denominator == 1 and k >= 0, 'Not a grid endpoint')
    a, b = divmod(k.numerator, grid)
    return str(a)+'.'+str(b).zfill(len(str(grid))-1)


def chords(path):
    r0 = Q(read(path/'blade5.csv')[0]['radius_m'])
    vals = [(Q(v['radius_m'])-r0, Q(v['chord_m'])/2) for v in read(path/'chord5.csv')]
    need(all(u[0] < v[0] and u[1] > 0 for u,v in itertools.pairwise(vals)), 'Chord knots')
    return vals


def half(z, knots):

    if z <= knots[0][0]:
        return knots[0][1]
    if z >= knots[-1][0]:
        return knots[-1][1]
    for (x, a), (y, b) in itertools.pairwise(knots):
        if x <= z <= y:
            return a+(b-a)*(z-x)/(y-x)
    raise ValueError(z)


def checks(a, b, knots):
    xs = [a]+[x for x,c in knots if a < x < b]+[b]
    return tuple(((x-a)/(b-a), half(x, knots)) for x in xs)


def project(left, change, probes, floor, roof):






    a, b = left
    u, v = change
    if a > b or u > v:
        return None
    lo, hi = a+u, b+v
    lower = [(a,0), (-v,1)]
    upper = [(b,0), (-u,1)]
    if floor:
        lo = max(Q(0), lo)
    if roof:
        for t, c in probes:
            if t == 1:
                hi = min(hi,c)
            else:
                upper.append((c/(1-t), -t/(1-t)))
    for l,s in lower:
        for h,k in upper:
            if s > k:
                hi = min(hi, (h-l)/(s-k))
            elif s < k:
                lo = max(lo, (h-l)/(s-k))
            elif l > h:
                return None
    return None if lo > hi else (lo,hi)


class Profile:
    def __init__(self, files, tag, knots):
        g = read(files/'anchor_results'/tag/'geometry.csv')
        p = sorted((v for v in g if v['profile']=='0'), key=lambda v:int(v['node']))
        self.x = tuple(Q(v['x_m']) for v in p)
        self.e = tuple(Q(v['e_m']) for v in p)
        x,e = self.x,self.e
        need(len(e)==8 and e[0]==e[1]==e[-2], 'Equal rail heights at ends')
        self.h = e[1]
        self.knots = [(x[1],half(x[1],knots))]+[(xi,v) for xi,v in knots if x[1]<xi<x[-2]]+[(x[-2],half(x[-2],knots))]
        self.q = tuple(Q(v['e_m']) for v in sorted((v for v in g if v['profile']=='1'), key=lambda v:int(v['node'])))
        need(len(self.q)==8,'Second path length')
        self.dx = [b-a for a,b in itertools.pairwise(x[1:7])]
        self.dy = [b-a for a,b in itertools.pairwise(e[1:7])]
        need(min(self.dx)>0 and ''.join('p'if z>0 else'm' for z in self.dy)=='mpmpm', 'Path signs')
        self.L = [sqrt_bounds(a*a+b*b) for a,b in zip(self.dx,self.dy)]
        self.tan = tuple(2-v for v in sqrt_bounds(Q(3))[::-1])
        self.probes = [checks(a,b,knots) for a,b in itertools.pairwise(x)]
        self.cache = {}
        for i in (0,6):
            need(abs(e[i+1]-e[i]) <= self.tan[0]*(x[i+1]-x[i]), 'Fixed end slope')
            for t,c in self.probes[i]:
                need(0 <= (1-t)*e[i]+t*e[i+1] <= c, 'Fixed end envelope')

    def intervals(self, r, outer, tilt):
        key = r,outer,tilt
        if key in self.cache:
            return self.cache[key]
        need(r>=0, 'Error radius')
        spans = []
        for dx,dy,(ll,hh) in zip(self.dx,self.dy,self.L):
            if r==0:
                a=b=abs(dy)
            else:
                small,big = (ll,hh) if outer else (hh,ll)
                need(r < ll, 'Fixed positive lengths')
                a = sqrt_bounds(max(Q(0),(small-r)**2-dx*dx))[int(not outer)]
                b = sqrt_bounds((big+r)**2-dx*dx)[int(outer)]
            if tilt:
                b = min(b,self.tan[int(outer)]*dx)
            spans.append((a,b))
        self.cache[key] = tuple(spans)
        return self.cache[key]

    def can(self, word, r, outer, rule):
        floor,roof,tilt = rule
        bounds = self.intervals(r,outer,tilt)
        got = (self.h,self.h)
        for i,sign in enumerate(word):
            a,b = bounds[i]
            signed = (a,b) if sign=='p' else (-b,-a)
            got = project(got, signed, self.probes[i+1], floor, roof)
            if got is None:
                return False
        return got[0] <= self.h <= got[1]

    def residual(self, r, which, floor=Q(0)):

        low = self.intervals(r,True,False)
        high = self.intervals(r,False,False)
        if which == 'closure':
            def gap(b):
                return b[0][0]+b[1][0]+b[4][0]-b[2][1]-b[3][1]
        else:
            def gap(b):
                return b[3][0]+b[4][0]-self.h+floor
        return gap(low), gap(high)

    def bracket(self, which, floor=Q(0)):
        a,b = 0,23*GRID//1000
        need(self.residual(Q(a,GRID),which,floor)[0]>0 and self.residual(Q(b,GRID),which,floor)[1]<0, 'Root bracket')
        while b-a>1:
            k = (a+b)//2
            l,h = self.residual(Q(k,GRID),which,floor)
            if l>0:
                a=k
            elif h<0:
                b=k
            else:
                raise ArithmeticError('Increase square-root resolution')
        return Q(a,GRID),Q(b,GRID)

    def witness(self, low, high, mask):




        wide = self.intervals(high,True,False)
        narrow = self.intervals(low,False,False)
        h = self.h
        if mask == 'mpmpp':


            y = [(h,h),(Q(1,10),)*2,(Q(6,5),)*2,(Q(0),)*2,(wide[3][0],narrow[3][0]),(h,h)]
            for j in range(3):
                d = y[j+1][0]-y[j][0]
                need(narrow[j][0] < abs(d) < narrow[j][1] and (d>0)==(mask[j]=='p'), 'Interior length')
        else:


            y=[(h,h)]
            for i,sign in enumerate(mask[:4]):
                a,b = (wide[i][0],narrow[i][0]) if i in (0,1) else (narrow[i][1],wide[i][1])
                a,b = (a,b) if sign=='p' else (-b,-a)
                y.append((y[-1][0]+a,y[-1][1]+b))
            y.append((h,h))
        floor_slack=min(a for a,b in y)
        roof_slack=min(c-((1-t)*y[j][1]+t*y[j+1][1])
                       for j in range(5) for t,c in self.probes[j+1])
        slope_slack=min(self.tan[0]*a-b for a,(_,b) in zip(self.dx,wide))
        need(slope_slack>0 and min(a for a,b in wide)>0, 'Slope or zero signed increment')
        if mask=='mpmpp':
            need(floor_slack==0 and roof_slack>0, 'One active lower constraint')
        elif mask=='mmppm':
            need(max(y[2])<0 and floor_slack<0 and roof_slack>0, 'Opposite lower crossing')
        else:
            need(min(y[2])>self.probes[2][-1][1] and floor_slack>0 and roof_slack<0, 'Opposite upper crossing')
        return y, (floor_slack,roof_slack,slope_slack)

    def floor_range(self, low, high, limit):





        need(0 < limit < Q(1,10), 'Floor range')
        narrow=self.intervals(low,False,False)
        wide=self.intervals(high,True,False)
        need(min(a for a,b in wide)>0, 'No vanishing increments')
        need(all(b < dx*self.tan[0] for dx,(a,b) in zip(self.dx,wide)), '15 degree test')
        h=self.h
        y=[(h,h),(Q(1,10),)*2,(Q(6,5),)*2,(Q(0),limit),
           (wide[3][0],limit+narrow[3][0]),(h,h)]
        need(min(a for j,(a,b)in enumerate(y)if j!=3)>limit and min(self.e[0],self.e[-1])>limit,
            'Nonactive lower constraints')
        for j,sg in enumerate((-1,1,-1)):
            vals=[sg*(p-q) for p in y[j+1] for q in y[j]]
            need(narrow[j][0]<min(vals)<=max(vals)<narrow[j][1],'First three increments at all floors')
        for j in range(5):
            for t,c in self.probes[j+1]:
                need((1-t)*y[j][1]+t*y[j+1][1] < c, 'Chord for the complete range')
        allowed={s for s in ALL if self.can(s,high,True,(1,1,1))}
        need(allowed==OLD|{'mpmpp'}, 'Other signs can enter before maximum floor')
        return min(c-(1-t)*y[j][1]-t*y[j+1][1]
                   for j in range(5) for t,c in self.probes[j+1])

    def clearance(self, tag, data, roots):

        h=self.h
        refl=(self.e[0],)+tuple(2*h-v for v in self.e[1:7])+(self.e[-1],)
        diff=max(abs(a-b)for a,b in zip(self.q,refl))
        need(diff<Q(1,10**14),'Archive Q is not the reflected reference')
        cap=min(self.e+refl)
        for row in (self.e,refl):
            for j in range(7):
                for t,c in self.probes[j]:
                    need(cap <= (1-t)*row[j]+t*row[j+1] <= c, 'Both original routes must remain feasible')
        lo,hi=self.bracket('screen',cap)
        need(roots['screen'][1]<lo and hi<Q(23,1000),'Floor sensitivity')
        slack=self.floor_range(roots['screen'][0],hi,cap)
        data['floor_range'].append(dict(calibration=tag,maximum_floor_m=float(cap),
            floor_num=cap.numerator,floor_den=cap.denominator,rounding_Q_m=float(diff),
            low_m=fixed(lo),high_m=fixed(hi),minimum_roof_slack_m=float(slack),excluded_others=29))

        for i in range(33):
            f=cap*i/32
            lower,upper=self.bracket('screen',f)


            bot=self.intervals(upper,True,False)
            top=self.intervals(lower,False,False)
            slow=1/sum((self.L[j][1]-lower)/bot[j][0]for j in (3,4))
            fast=1/sum((self.L[j][0]-upper)/top[j][0]for j in (3,4))
            need(0<slow<=fast and (i==0 or (last<lower and last_slope>fast)), 'Slope of threshold')
            last,last_slope=upper,slow
            data['floor_curve'].append(dict(calibration=tag,point=i,minimum_m=float(f),
               low_m=fixed(lower),high_m=fixed(upper),slope_mid=float((slow+fast)/2)))
        for i in range(93):
            r=Q(i,4000)
            al,au=self.residual(r,'closure')
            bl,bu=self.residual(r,'screen')
            data['gaps'].append(dict(calibration=tag,radius_m=float(r),
                closure_m=float((al+au)/2),last_two_m=float((bl+bu)/2)))
        for j,(x,half_c) in enumerate(self.knots):
            data['envelope'].append(dict(calibration=tag,knot=j,x_m=float(x),roof_m=float(half_c)))


def unit():
    for z in (Q(0), Q(4,9), Q(1,10**80), Q(2), Q(10201,10000)):
        a,b = sqrt_bounds(z)
        need(a*a<=z<=b*b and (b-a)*UNIT<=1 and a>=0, 'Square-root bound')
    need(project((Q(0),Q(2)),(Q(-1),Q(1)),[],False,False)==(Q(-1),Q(3)), 'Free interval')
    need(project((Q(0),Q(2)),(Q(-1),Q(1)),[],True,False)==(Q(0),Q(3)), 'Floor')
    need(project((Q(1),Q(1)),(Q(1),Q(2)),[(Q(1,2),Q(4,3))],False,True) is None, 'Chord knot')
    need(project((Q(0),Q(1)),(Q(0),Q(2)),[(Q(1,2),Q(2,3))],True,True)==(0,Q(4,3)), 'Roof')
    need(project((Q(2),Q(2)),(Q(1),Q(1)),[(Q(1),Q(3))],True,True)==(3,3),'Singleton')
    need(project((Q(1),Q(2)),(Q(2),Q(1)),[],False,False) is None,'Empty increment')
    print('Integer roots and interval projections passed')


def calculate(root, home, results, pilot=False):
    rules=json.loads((root/'fixed_anchors/settings.json').read_text('utf8'))
    need(rules['chord_fraction']==0.5 and rules['max_deg']==15,'Material or angular assumption changed')
    knots=chords(root/'input')
    data={key:[] for key in ('radii','patterns','witnesses','lp_check','floor_range','floor_curve','gaps','envelope')}
    for name in (TAGS[:1] if pilot else TAGS):
        model=Profile(home,name,knots)
        orig=read(results/'geometry'/name/'sign_cases.csv')
        need(len(orig)==32 and {z['signs']for z in orig}==set(ALL), 'Original sign table')
        zero={s for s in ALL if model.can(s,Q(0),True,(True,True,True))}
        need(zero==OLD, 'Exact nominal signs')
        roots={k:model.bracket(k) for k in ('closure','screen')}
        need(roots['closure'][1]<roots['screen'][0], 'Separated thresholds')


        for floor,roof,tilt in itertools.product((0,1),repeat=3):
            rule=floor,roof,tilt
            which='screen' if floor and roof else 'closure'
            low,high=roots[which]
            alt = {'mpmpp'} if which=='screen' else set()
            if not floor:
                alt.add('mmppm')
            if not roof:
                alt.add('ppmmp')
            found=set()
            for mask in ALL:
                below=model.can(mask,low,True,rule)
                above=model.can(mask,high,False,rule)
                top=model.can(mask,high,True,rule)
                need(below==(mask in OLD) and above==top and above==(mask in OLD|alt),
                     (name,rule,mask,below,above,top))
                if above and not below:
                    found.add(mask)
                data['patterns'].append(dict(calibration=name,floor=floor,roof=roof,tilt=tilt,signs=mask,
                    lower_outer=int(below),upper_inner=int(above),upper_outer=int(top)))
            data['radii'].append(dict(calibration=name,floor=floor,roof=roof,tilt=tilt,boundary=which,
                low_m=fixed(low),high_m=fixed(high),new_signs=' '.join(sorted(found)),n_before=2,n_after=2+len(found)))
        for mask in ('mmppm','ppmmp','mpmpp'):
            which='screen' if mask=='mpmpp' else 'closure'
            y,slack=model.witness(*roots[which],mask)
            for n,(a,b) in enumerate(y,1):
                data['witnesses'].append(dict(calibration=name,signs=mask,station=n,x_m=float(model.x[n]),
                    lower_num=a.numerator,lower_den=a.denominator,upper_num=b.numerator,upper_den=b.denominator,
                    offset_mid_m=float((a+b)/2),floor_slack_m=float(slack[0]),roof_slack_m=float(slack[1]),
                    slope_slack_m=float(slack[2])))


        for rec in orig:
            s=rec['signs']
            for col,flag in [('closure_radius_m',False),('geometric_radius_m',True)]:
                rule=(flag,flag,flag)
                r=Q(rec[col])
                if s in OLD:
                    need(r==0,'Zero-threshold control')
                    continue
                step=Q(1,10**8)
                need(r>step,'Very small tolerance')
                below=model.can(s,r-step,True,rule)
                above=model.can(s,r+step,False,rule)
                need(not below and above,(name,s,col,r))
                data['lp_check'].append(dict(calibration=name,signs=s,reference=col,estimate_m=rec[col],
                   step_m='0.00000001',lower_outer=int(below),upper_inner=int(above)))
        model.clearance(name,data,roots)
        print(name, {k:(fixed(a),fixed(b))for k,(a,b)in roots.items()})
    return data


def validate(saved,values):
    for k,items in values.items():
        seen=read(saved/(k+'.csv'))
        as_text=[{a:str(b)for a,b in row.items()}for row in items]
        need(seen==as_text,'Independent geometric audit '+k)


def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('test','pilot','run','audit'))
    p.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
    p.add_argument('--home',type=Path)
    p.add_argument('--resolution',type=Path)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    unit()
    if a.mode=='test':
        return
    root=a.root.resolve()
    home=(a.home or root).resolve()
    reference=(a.resolution or root/'resolution_results').resolve()
    values=calculate(root,home,reference,a.mode=='pilot')
    if a.mode=='audit':
        validate((a.out or root/'closure_checks').resolve(),values)
    else:
        if not a.out or a.out.resolve().is_relative_to(root):
            p.error('Choose a fresh output directory outside the input archive')
        for key,v in values.items():
            write(a.out/(key+'.csv'),v)
        validate(a.out,values)
    print('Verified', {k:len(v)for k,v in values.items()})


if __name__=='__main__':
    main()


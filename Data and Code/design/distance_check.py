from pathlib import Path
from collections import defaultdict
from policy_check import read,index,lookup,require,close,ppm,BASE
import sys
KEY='policy b path n Omega sector'
DIR='c residual_ppm dk dd'
SETS=('policy','control','transfer')

def decision_tests(stage,frontier,controls):
    from decimal import Decimal as D
    from itertools import product
    from policy_check import B,H
    t=lookup(read(stage,'distance_information'),'grids policy b')
    v=lookup(read(stage,'distance_benefit'),'grids b')
    require(set(v)=={(2,b)for b in B}|{(4,b)for b in H}and set(t)=={(j,s,b)for j,b in v for s in ('identified','shared')},'Information coverage')
    def endpoints(k):
        a=t[k]
        return a['lower_ppm'],a['upper_ppm']
    for k,r in t.items():
        j,p,b=k
        l,u=endpoints(k)
        A=frontier[p,b]
        close(l,A['lower_ppm'])
        highs=[A['upper_ppm']]
        if j==4:highs.append(controls['transfer',p,b]['upper_ppm'])
        close(u,max(highs))
        close(l+r['margin_hi'],1000.)
        close(u+r['margin_lo'],1000.)
        e,f=r['pass_accuracy']/1.e6,r['fail_accuracy']/1.e6
        require(0<=e<1 and 0<=f<1 and (e>0)==(u<1000.)and(f>0)==(l>1000.),'Uncertainty signs')
        if e:close((1.+u/1.e6)*(1.+e)/(1.-e),1.001,1.e-13)
        if f:close((1.+l/1.e6)*(1.-f)/(1.+f),1.001,1.e-13)
    for k,r in v.items():
        j,b=k
        w,x,y,z=(endpoints((j,p,radius))for p,radius in [('shared',100),('identified',100),('shared',b),('identified',b)])
        m=[float(D(str(c))-D(str(a)))for a,c in product(x,y)]
        close(min(m),r['difference_lo'])
        close(max(m),r['difference_hi'])
        expected='path' if min(m)>0 else 'inertance' if max(m)<0 else 'undecided'
        require(r['priority']==expected,'Priority')
        if expected!='undecided':
            num,den=(y[0],x[1])if min(m)>0 else(x[0],y[1])
            e=r['priority_accuracy']/1.e6
            close((1.e6+num)/(1.e6+den),((1.+e)/(1.-e))**2,1.e-13)
        close(r['window_from'],z[1])
        close(r['window_to'],min(x[0],y[0]))
        require(r['certified']==int(z[1]<min(x[0],y[0])),'Complementary interval')
        values=[yr-zr for yr,zr in product(y,z)]
        gains=[yr-zr-wr+xr for yr,zr,wr,xr in product(y,z,w,x)]if b!=100 else [0.]
        for name,arr in [('path_saving',values),('interaction',gains)]:
            close(min(arr),r[name+'_lo'])
            close(max(arr),r[name+'_hi'])
    print('Information sets',len(t),'comparisons',len(v))

def check(folder=BASE,stage=None,groups=SETS):
    if stage is None:stage=folder
    lead=lookup(read(stage,'distance_channels'),'family '+KEY)
    contrasts=lookup(read(stage,'distance_pairs'),'family '+KEY+' '+DIR)
    controls=lookup(read(stage,'distance_outcomes'),'family policy b')
    frontier=lookup(read(stage,'distance_decisions'),'policy b')if 'policy'in groups else {}
    raw=lookup(read(folder,'information'),'policy b')if 'policy'in groups else {}
    hits=lookup(read(stage,'distance_interior'),'family '+KEY)if 'policy'in groups else {}
    fields=KEY.split()
    dirs=DIR.split()
    nchecks=0
    ncontrast=0
    most=0.
    tables=[]
    bymethod=defaultdict(list)
    for group in groups:
        src=lambda file:read(folder,group+'_'+file)
        boxes=lookup(src('boxes'),'policy b path n')
        channels=lookup(src('channels'),KEY)
        legs=index(src('segments'),fields)
        corners=index(src('vertices'),fields)
        require(set(channels)==set(corners)==set(legs),'Channel index')
        for key,rr in corners.items():
            where=(group,)+key
            tables.append(where)
            box=boxes[key[:4]]
            ch=channels[key]
            winner=lead[where]
            order=int(box['H'])
            om=ch['Omega']
            dz=ch['remainder']
            first=next(v for v in rr if all(v[t]==winner[t]for t in dirs))
            others=[t for t in rr if t is not first]
            close(first['lower'],winner['lower'])
            close(winner['omega'],first['midpoint'])
            close(winner['nominal_upper'],ch['upper'])
            close(winner['uniform_ratio'],ch['gap']/(4.*dz),1.e-10)
            require(ch['dominant']==winner['uniform']==int(winner['uniform_ratio']>1),'Uniform test')
            kval,dval,mval=[max(abs(v['actual_'+u]-v0['actual_'+u])for v in rr for v0 in rr)*.5 for u in 'kdm']
            for name,x in zip('kdm',(kval,dval,mval)):require(x<=box['d'+name+'_max']+1.e-8,'Radius')
            K=1000*box['dk_max']
            D=1000*box['dd_max']
            M=box['dm_max']
            edges=[]
            for t in legs[key]:
                for j in range(-order,order+1):
                    a,b=t['left']+j*om,t['right']+j*om
                    x,y=(0. if a<=0<=b else min(a*a,b*b)),max(a*a,b*b)
                    denom=(K+M*y)**2+D*D*y
                    edges.append((x,y,denom))
            logits=[]
            meters=[]
            for r in others:
                q=contrasts[where+tuple(r[f]for f in dirs)]
                ncontrast+=1
                step=1000*(r['actual_k']-first['actual_k'])
                loss=1000*(r['actual_d']-first['actual_d'])
                mass=r['actual_m']-first['actual_m']
                d=max(abs(step)/K,abs(loss)/D,abs(mass)/M)
                close(q['distance'],d,1.e-10)
                weight=q['factor']
                close(min(2.,d+5.e-10)**2,weight,1.e-10)
                require(d*d<=weight+2.e-10 and weight<=4.,'Corner distance')
                peak=0.
                for x,y,denom in edges:
                    low=(step-mass*x)**2+loss*loss*x
                    high=(step-mass*y)**2+loss*loss*y
                    peak=max(peak,max(low,high)/denom)
                nchecks+=len(edges)
                require(peak<=weight*(1+1.e-10),'Order range',key,peak,weight)
                most=max(peak/weight,most)
                adv=first['lower']-r['upper']
                close(adv,q['lead'])
                close(adv/dz/weight,q['ratio'],1.e-8)
                logits.append((adv-dz*weight,r['upper']+dz*weight,q['ratio'],r))
                meters.append(q['critical'])
            margin=min(z[0]for z in logits)
            least=min(z[2]for z in logits)
            nominal=max(r['upper']for r in rr)+dz
            top=min(nominal,max(first['upper'],max(z[1]for z in logits)))
            close(winner['weighted_ratio'],least)
            close(winner['min_margin'],margin)
            close(winner['tight_upper'],top)
            close(winner['reference'],box['ref_lo'])
            require(winner['weighted']==int(margin>0)and sum(meters)==1 and
                logits[meters.index(1)][2]==least and winner['uniform']<=winner['weighted'],'Improved test')
            needed=group=='policy'and winner['weighted']and not winner['uniform']
            require(bool(needed)==(where in hits),'Direct cases')
            if needed:
                h=hits[where]
                close(h['carrier'],first['midpoint'])
                alt=logits[meters.index(1)][3]
                for v in dirs:close((first[v]+alt[v])*.5,h[v])
                dist=0.
                average=0.
                count=0
                for t in rr:
                    if any(h[v]!=0 and t[v]!=h[v]for v in dirs):continue
                    count+=1
                    average+=t['upper']
                    dist+=max(abs((t['actual_'+a]-first['actual_'+a])/box['d'+a+'_max'])for a in 'kdm')**2
                close(h['weighted_upper'],average/count)
                close(h['variance'],dist/count)
                close(h['error_bound'],dz*dist/count)
                close(h['fraction'],h['error']/h['error_bound'])
                close(h['lead_gap'],first['lower']-average/count-dz*dist/count)
                require(count==h['active'] and h['lead_gap']>0 and
                    0<=h['fraction']<1 and h['peak']<first['lower'] and
                    max(h['residual'],h['parameter_mismatch'])<1.e-9,'Direct solution')
            bymethod[where[:3]].append((winner,box))
    require(set(tables)==set(lead)and ncontrast==len(contrasts)and set(hits)<=set(tables)and set(controls)==set(bymethod),'Accounts')
    require(set(frontier)==set(raw),'Policy brackets')
    for k,items in bymethod.items():
        q=controls[k]
        group,method,b=k
        require(len(items)==q['retained_channels'] and
            sum(t['uniform']for t,z in items)==q['simple']and
            sum(t['weighted']for t,z in items)==q['weighted'],'Method summaries')
        close(q['weakest'],min(t['weighted_ratio']for t,z in items))
        close(q['lower_at_policy'],max(z['lower_at_policy']for t,z in items))
        close(q['uniform_upper'],max(z['upper_ppm']for t,z in items))
        best,box=max(items,key=lambda pair:pair[0]['tight_upper']/pair[1]['ref_lo'])
        upper=ppm(best['tight_upper'],box['ref_lo'])
        close(q['upper_ppm'],upper,1.e-8)
        require(q['lower_at_policy']<=upper<=q['uniform_upper']+1.e-8,'Tightening')
        require(all(q[z]==best[z] for z in ('path','n','sector','Omega')),'Outcome labels')
        if group!='policy':continue
        p=frontier[method,b]
        baseline=raw[method,b]
        lower=baseline['lower_ppm']
        for z,v in (('lower_ppm',lower),('upper_ppm',upper),('width',upper-lower),('uniform_width',baseline['width_ppm'])):close(p[z],v,1.e-8)
        require(upper>=lower and all(p['peak_'+z]==best[z]for z in ('path','n','sector')),'Printed thresholds')
        if upper<=1000:
            r=p['kappa_slack']/1.e6
            close((1+upper/1.e6)*(1+r)/(1-r),1.001,1.e-12)
            require(p['kappa_exclusion']==0 and 0<=r<1,'Feasible margin')
        else:
            r=p['kappa_exclusion']/1.e6
            close((1+lower/1.e6)*(1-r)/(1+r),1.001,1.e-12)
            require(p['kappa_slack']==0 and 0<r<1,'Exclusion margin')
    if tuple(groups)==SETS:decision_tests(stage,frontier,controls)
    stats=dict(terms=nchecks,comparisons=ncontrast,largest=most,settings=len(controls),channels=len(tables),midpoints=len(hits))
    print('Terminal perturbation comparisons',stats,flush=True)
    return stats
if __name__=='__main__':check(Path(sys.argv[1]).resolve(strict=True)if len(sys.argv)>1 else BASE)

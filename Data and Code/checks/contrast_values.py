from decimal import Decimal as D, localcontext
import csv
from claim_values import single, select, require

def calculate(data):
    with localcontext() as ctx:
        ctx.prec=72
        return contrasts(data)

def contrasts(data):
    record=[]
    def load(tag,name):
        with (data/name).open(encoding='utf-8-sig',newline='')as fp:
            rows=list(csv.DictReader(fp))
        for j,r in enumerate(rows,1):r['_index']=j
        def store(metric,subset,fields,operation,unit,a,b=None):
            a=D(a)
            b=a if b is None else D(b)
            require(a.is_finite() and b.is_finite() and a<=b,metric)
            rr=sorted(x['_index'] for x in subset)
            require(len(rr)>0 and len(set(rr))==len(rr),metric)
            text=','.join(map(str,rr))
            if len(rr)>1 and rr[-1]-rr[0]+1==len(rr):text=str(rr[0])+'-'+str(rr[-1])
            record.append(dict(claim=tag,metric=metric,source='numerical/'+name,rows_from_one=text,
                  n=len(rr),fields=fields,operation=operation,lower_or_value=a,upper_or_value=b,unit=unit))
        return rows,store
    def close(a,b,e='2e-11'):
        require(abs(D(a)-D(b))<=D(e),(a,b,e))
    def pct(x,y):return 100*(D(x)/D(y)-1)

    rows,add=load('C21','results/projection.csv')
    for case,scale,ref in ((1,'1.04536','-178.2517'),(3,'1','5.6018')):
        s=single(rows,case_id=case,Omega='1.27')
        close(s['scale'],scale,'2e-15')
        k=D(s['spring_star'])/1000
        close(k,ref,'5e-5')
        add('spring at mass factor '+scale,[s],'case_id Omega scale spring_star','divide by 1000','kN/m',k)
    rows,add=load('C21','tables/branch_points.csv')
    r=[single(rows,method=k,transition=j)for k in (2,1)for j in (1,2)]
    require(D(r[0]['ratio'])<D(r[1]['ratio'])<D(r[3]['ratio']),'Different transitions')
    for i,(row,name) in enumerate(zip(r,('coupled second contact','coupled release','single second contact','single release'))):
        add(name,[row],'method transition ratio','inertance ratio','1',row['ratio'])

    rows,add=load('C22','tables/continuous.csv')
    for r in rows:
        close(pct(r['gain'],r['best']),r['loss_point_pct'])
        require(D(r['loss_lower_pct'])<=max(D(0),D(r['loss_point_pct']))<=D(r['loss_upper_pct']),'Enclosure for proposal')
    for ratio in ('1.07','1.14'):
        r,=[x for x in rows if x['method']=='1' and abs(D(x['ratio'])-D(ratio))<D('1e-14')]
        add('isolated proposal '+ratio,[r],'gain best','relative to the periodic reference optimum','%',pct(r['gain'],r['best']))
        add('isolated interval '+ratio,[r],'loss_lower_pct loss_upper_pct','reported enclosure at the same setting','%',r['loss_lower_pct'],r['loss_upper_pct'])
    rows,add=load('C22','tables/new_choices.csv')
    for method,expected in [('tower',13),('isolated',7)]:
        r=select(rows,method=method)
        require(len(r)==13 and len({(x['MW'],x['ratio'])for x in r})==13,method)
        count=sum(x['chosen']==x['best']for x in r)
        require(count==expected and sum(x['MW']=='5'for x in r)==9,method)
        add(method+' settings retained',r,'chosen best','count of equal identifiers on the shared grid','cases',count)

    rows,add=load('C23','results/split_scaling.csv')
    for x in rows:
        close(D(x['operator'])/D(x['diag_max'])-1,x['relative_gap'],'1e-15')
    for i in range(1,4):
        a,b=[next(x for x in rows if x['case_id']==str(i) and abs(D(x['epsilon'])-q)<D('1e-17'))for q in (D('1e-5'),D('2e-5'))]
        slope=(D(b['relative_gap'])/D(a['relative_gap'])).ln()/(D(b['epsilon'])/D(a['epsilon'])).ln()
        require(abs(slope-(1 if i==2 else 2))<D('0.02'),'Local slope')
        add('local log slope '+str(i),[a,b],'omega epsilon relative_gap','log gap quotient over log step quotient','1',slope)
    r=single(rows,case_id=2,epsilon='0.02')
    ratio=D(r['relative_gap'])/D(r['prediction'])
    close(ratio,r['ratio'],'2e-13')
    require(ratio>17,'Leading term usable only locally')
    add('tie at 2 percent',[r],'relative_gap prediction','actual pointwise gap divided by first term','1',ratio)
    rows,add=load('C23','tables/load_classes.csv')
    require(len(rows)==32,'Load classes')
    for x in rows:
        op,eq,di=map(D,[x['operator'],x['equal'],x['diagonal']])
        close((op-di)*100/op,x['total_pct'])
        close((eq-di)*100/op,x['phase_only_pct'])
        close((op-eq)*100/op,x['amplitude_pct'])
    for f,u in [('total_pct','%'),('phase_only_pct','percentage points'),('amplitude_pct','percentage points')]:
        add('largest '+f,rows,'operator equal diagonal','largest assigned difference divided by unrestricted gain',u,max(D(x[f])for x in rows))
    rows,add=load('C23','tables/mistuned_gains.csv')
    require(len(rows)==512,'Mistuning grid')
    for x in rows:
        close(-pct(x['diagonal'],x['operator']),x['diag_low_pct'])
    add('largest 2 percent shortfall',rows,'diagonal operator','maximum relative to unrestricted peak','%',max(D(t['diag_low_pct'])for t in rows))
    rows,add=load('C23','tables/mistuned_choices.csv')
    r=select(rows,method='diagonal')
    flip,=[q for q in r if q['best']!=q['chosen']]
    require(len(r)==8 and (flip['chosen'],flip['best'])==('44','53'),'Changed design')
    val=pct(flip['realized'],flip['optimal'])
    close(val,flip['loss_pct'])
    add('change from design 53 to 44',[flip],'realized optimal','proposal penalty','%',val)


    contacts={}
    for m in ('common','separate'):
        rows,add=load('C24','acquisition_results/primary/'+m+'/stations/contact.csv')
        t,=rows
        require(t['kind']==m and D(t['N'])>0,m)
        contacts[m]=D(t['critical_pct'])
        add(m+' pull threshold',rows,'critical_pct','first contact with the straight family','%',contacts[m])
    require(contacts['common']>contacts['separate'],'Correlated acquisition')
    for name in ('precision_results/primary/common','precision_results/refined/common','acquisition_results/primary/separate'):
        rows,add=load('C24',name+'/stations/optimum.csv')
        z=single(rows,owner='2')
        a,b=pct(z['lower'],1),pct(z['upper'],1)
        require(D('0.1')<a<=b,'Multiple-turn penalty')
        add(name.split('/')[1]+' '+name.split('/')[2],[z],'owner lower upper','joint objective minus unity','%',a,b)
    rows,add=load('C24','anchor_results/policy/designs.csv')
    require(len(rows)==153,'Allocation designs')
    for task in ('all','integral','length'):
        r,=[t for t in rows if t['goal']==task and D(t['eps_pct'])==5]
        dt=D(r['half_gap_nmN'])
        close(dt,D(r['min_gap_nmN'])/2)
        add(task+' at 5 percent',[r],'goal eps_pct min_gap_nmN','half of the minimum separation','nm/N',dt)

    rows,add=load('C25','decision_windows/windows.csv')
    target=D('1.001')
    for name in ('anchor_results/locked/refined','focus/n576_a0760','focus/n576_a0770'):
        x=single(rows,source=name,criterion_pct='0.1')
        a,b,c=map(D,[x['lower'],x['retained_common'],x['retained_own']])
        exclude=x['rule']=='excluded'
        require((exclude and a>target and x['inequality']=='<')or (not exclude and b<=target and x['inequality']=='<='),'Strict inequality')
        t=(a-target)/(a+target) if exclude else (target-b)/(target+b)
        close(t*100,x['common_error_limit_pct'],'1e-15')
        if 'focus'in name:
            add(name,[x],'lower retained_common criterion_pct','joint cap error limit '+x['inequality'],'ppm',t*10**6)
        else:
            add('exclude sharing',[x],'lower criterion_pct','strict lower certificate boundary','%',t*100)
            q=(a/c).sqrt()
            saving=(q-1)/(q+1)
            close(saving*100,x['positive_saving_strict_limit_pct'],'1e-15')
            own=(target-c)/(target+c)
            require(t<saving<own,'Comparison of sufficient margins')
            add('positive benefit',[x],'lower retained_own','strict benefit boundary','%',saving*100)
            add('retain individual',[x],'retained_own criterion_pct','inclusive cap boundary','%',own*100)

    rows,add=load('C26','tables/design_ranges.csv')
    require(len(rows)==16 and len({(x['MW'],x['fraction'],x['ratio'])for x in rows})==16,'Range cases')
    for x in rows:
        def interval(lo,hi,bl,bu):
            return max(D(0),pct(x[lo],x[bu])),max(D(0),pct(x[hi],x[bl]))
        for a,b,tag in [('limited','wide','range'),('lib','limited','spacing'),('lib','wide','total')]:
            lo,hi=interval('lib_low' if a=='lib'else a+'_lower','lib_high'if a=='lib'else a+'_upper',b+'_lower',b+'_upper')
            close(x[tag+'_low'],lo)
            close(x[tag+'_high'],hi)
        r1=D(x['range_low'])>D(x['spacing_high'])
        r2=D(x['spacing_low'])>D(x['range_high'])
        require((r1 and not r2 and x['fraction']=='1' and x['dominant']=='1')or
                (r2 and not r1 and x['fraction']=='0' and x['dominant']=='2'),'Nonoverlapping cost components')
    for v,typ in [('1','range'),('0','spacing')]:
        r=select(rows,fraction=v)
        require(len(r)==8 and {x['MW']for x in r}=={'5','10'},typ)
        add(typ+' dominates',r,'range_low range_high spacing_low spacing_high','count of disjoint component bounds','cases',len(r))
    r,=[x for x in rows if x['MW']=='10' and x['fraction']=='1' and abs(D(x['ratio'])-D('0.95'))<D('1e-15')]
    for typ in ('range','spacing'):
        add('example '+typ,[r],typ+'_low '+typ+'_high','10 MW constant arm at 0.95','%',r[typ+'_low'],r[typ+'_high'])

    rows,add=load('C27','readout/thresholds.csv')
    for x in rows:
        h=D(x['H_nmN']).sqrt()
        l=D(x['L_nmN']).sqrt()
        derived=(h-l)*100/(h+l)
        close(derived,x['equal_pct'],'2e-14')
        add('first intersection '+x['pair'],[x],'H_nmN L_nmN','square root difference over square root sum','%',derived)
        add('joint optimum '+x['pair'],[x],'common_lo_pct common_hi_pct','loss with both paths possible','%',x['common_lo_pct'],x['common_hi_pct'])
        require(D(x['common_lo_pct'])>D('0.1'),'Two calibrated pairs')
    for key in ('apex','stations','turn'):
        prefix='guided_routes/primary/'+key+'/'
        rows,add=load('C27',prefix+'readout.csv')
        x,=[q for q in rows if D(q['tested_pct'])==1]
        h,l=D(x['larger_nmN']).sqrt(),D(x['smaller_nmN']).sqrt()
        tol=(h-l)*100/(h+l)
        close(tol,x['equal_pct'],'2e-13')
        require((tol>1)==(x['separable']=='1')==(key=='turn'),'Interval contact '+key)
        add('first intersection '+key,[x],'larger_nmN smaller_nmN','square root difference over square root sum','%',tol)
        rows,add=load('C27',prefix+'optimum.csv')
        x=single(rows,owner=2)
        lo,hi=pct(x['lower'],1),pct(x['upper'],1)
        require((key=='apex' and hi<=D('0.1'))or(key!='apex'and lo>D('0.1')),'Guided choice')
        add('joint penalty '+key,[x],'lower upper','joint optimum minus unity','%',lo,hi)
    return record


from implementation import *
from itertools import product

xt='Initial tension (kN)'
cmd=('Separate','Original','Retuned')
policies=('separate','nominal','retuned')
policy_keys=((GRN,'o'),(ORG,'s'),(INK,'^'))
def rule(a,x,q,z,col,width=1.):
    a.plot([x,x],[q,z],color=col,lw=width,solid_capstyle='butt',zorder=2)
def levels(w):
    setup(w/'run')
    sheet=Sheet('S50',h=[183,187],topspace=23,left=[40,42,43,49],
                right=[12,11,12,12],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    part=take(sheet,w,'radius_results','cases','a','dominance')
    axes(a,'Setting policy','Corner gap / remainder threshold',(-.46,2.46),(-1,86.5),
         range(3),[0,20,40,60,80],cmd)
    dash(a,1.)
    for s,pol in enumerate(policies):
        for i,(t,col,m) in enumerate(routes):
            group=part[(part.route==i)&(part.policy==pol)]
            need_count=len(group)==3 and group.unique.min()==1
            if not need_count:raise ArithmeticError((pol,i))
            xy=np.arange(-1,2)*.091+s+.178*(i*2-1)
            sign='(−, +)'if group.u.max()==-1 else '(+, −)'
            assert group.u.max()==group.u.min()==-group.v.max()==-group.v.min()
            pts(a,xy,group.factor,None,col,m,4.3,i==0)
            label(a,xy.mean(),group.factor.max()+(6 if i else -6),sign,col,'center',s=8.7)
    top(a,2,[key(t,q,'none',m,t=='P')for t,q,m in routes],handlelength=1.18)

    ops=[];inner=[]
    for j,name in enumerate(names):
        for group,p,l in [('error_results',0,'known'),('radius_results',1,'shared')]:
            for tag,pans,rows in [('metric','cd',ops),('interior','b',inner)]:
                frame=take(sheet,w,group+'/'+name,tag,pans,l+'_'+tag+'_'+str(j))
                rows.append(frame.assign(choice=(frame.policy+1 if p else 0),load=j))
    rho=pd.concat(ops,ignore_index=True)
    x=pd.concat(inner,ignore_index=True)
    if len(rho)!=108 or len(x)!=162:raise ArithmeticError('Response and stability counts')
    speeds=[.75,1.,1.27]
    axes(b,XOM,'Remainder / bound (%)',(-.54,2.54),(18.6,29.3),
         range(3),np.arange(20,29,2),['0.75','1.00','1.27'])
    for j,om in enumerate(speeds):
        for sec in range(1,4):
            for i,(t,col,m) in enumerate(routes):
                loc=j+.29*(sec-2)+.064*(2*i-1)
                sel=x[(x.route==i)&(x.sector==sec)&(x.Omega==om)]
                assert len(sel)==9
                v=100*sel.actual_remainder/sel.bound
                band_mark(b,loc,v.min(),v.max(),col,m,i==0,.038,3.3)
            label(b,j+.29*(sec-2),28.4,['C','L','U'][sec-1],GREY,'center',s=8.9)
    top(b,2,[key(t,q,'none',m,t=='P')for t,q,m in routes],handlelength=1.18)
    axes(c,XOM,'Dissipation test',(-.48,2.48),(-1.85,1.44),
         range(3),[-1.5,-1.,-.5,0,.5,1.],['0.75','1.00','1.27'])
    dash(c,0.)
    axes(d,XOM,'Margin below unit modulus',(-.48,2.48),(.00022,.29),
         range(3),xlab=['0.75','1.00','1.27'])
    d.set_yscale('log');d.set_yticks([.0005,.002,.01,.05,.2],['0.0005','0.002','0.01','0.05','0.2'])
    d.yaxis.set_minor_locator(ticker.NullLocator())
    for j,om in enumerate(speeds):
        for n,order in enumerate((24,48)):
            p=rho[(rho.Omega==om)&(rho.retained==order)]
            assert len(p)==18
            m='o'if n==0 else 's'
            pos=j+(.5-n)*(-.25)
            q,y=p.frozen_min.min(),p.decay.min()
            rule(c,pos,q,y,LIGHT)
            for value,cl in [(q,ORG),(y,GRN)]:pts(c,[pos],[value],None,cl,m,5.,n==0)
            q,y=1-p.rho_ceiling.max(),1-p.rho256.max()
            rule(d,pos,q,y,LIGHT)
            for value,cl in [(q,INK),(y,GRN)]:pts(d,[pos],[value],None,cl,m,5.,n==0)
    minima=rho.groupby(['Omega','retained'])[['frozen_min','decay']].min()
    signed=(minima.frozen_min.max()<0.<minima.decay.min())
    keys=[('Constant (<0)',ORG),('Periodic (>0)',GRN)] if signed else [('Constant',ORG),('Periodic',GRN)]
    for ax,xs in [(c,keys),(d,[('Bound',INK),('Interior',GRN)])]:
        top(ax,4,[key(t,col,'-',None,lw=2.4)for t,col in xs]+[key(t,GREY,'none',m,t=='24')
               for t,m in [('24','o'),('48','s')]],handlelength=1.2,columnspacing=.76)
    sheet.finish()


def excess(row):
    return 1.e4*row.lower_pct-1.e3,1.e4*row.upper_pct-1.e3
def brackets(w):
    setup(w/'run')
    sheet=Sheet('S49',h=[188,185],topspace=23,left=[51,43,42,40],
                right=[11,13,12,13],bottom=35)
    a,b,c,d=sheet.ax
    main=take(sheet,w,'radius_results','cases','bc','original_grid')
    mesh=take(sheet,w,'mesh_results','cases','c','finer_grid')
    safe=take(sheet,w,'border_results','cases','cd','same_commands')
    joint=take(sheet,w,'cross_results','comparison','d','common_commands')
    inner=take(sheet,w,'reserve_results','cases','c','initial_step')
    if len(main)!=18 or len(mesh)!=6 or len(safe)!=6:raise ArithmeticError('Policies')
    axes(a,'Candidate search','Absolute mismatch (ppm)',(-.51,2.51),(.000018,420),
         range(3),xlab=['Fixed','Updated','Stationary'])
    a.set_yscale('log')
    a.set_yticks([.0001,.001,.01,.1,1.,10.,100.],['0.0001','0.001','0.01','0.1','1','10','100'])
    a.yaxis.set_minor_locator(ticker.NullLocator())
    axes(b,xt,'Worst excess (ppm)',(-.47,2.47),(988,1066),
         range(3),[1000,1020,1040,1060],forces)
    dash(b,1000.)
    axes(c,xt,'Excess minus target (ppm)',(-.44,2.44),(-5.85,2.71),
         range(3),np.arange(-5,3),forces)
    dash(c,0.)
    axes(d,xt,'Maximum integer radius (ppm)',(-.47,2.47),(918.9,929.1),
         range(3),[920,922,924,926,928],forces)
    for j,name in enumerate(names):
        v=take(sheet,w,'radius_results/'+name,'local','a','proposal_'+str(j))
        for k in (1,2,3):
            for i,(t,col,m) in enumerate(routes):
                e=one(v,step=k,route=i)
                xx=k-1+.18*(2*i-1)+.095*(j-1)
                pts(a,[xx],[abs(e.after_search_ppm)],None,col,m,4.,i==0)
        r=main[(main.case==name)&(main.policy=='retuned')]
        test=mesh[mesh.case==name]
        initial=main[(main.case==name)&(main.policy=='nominal')]
        new=safe[safe.case==name]
        used=new if max(new.ppm)==max(new.pass_ppm)else inner[inner.case==name]
        assert max(used.upper_pct)==max(new.effective_high_pct)
        lo=max(initial.old_at_feasible_min_pct.astype(float))*1.e4
        hi=max(r.upper_pct)*1.e4
        assert lo>1.e3>hi and max(used.upper_pct)<.1
        rule(b,j,hi,lo,LIGHT,1.4)
        pts(b,[j],[lo],None,ORG,'^',5.9,True)
        pts(b,[j],[hi],None,GRN,'v',5.9,True)
        for i,(t,col,m) in enumerate(routes):
            u,v0=excess(one(test,route=i))
            band_mark(c,j+.205*(i*2-1),u,v0,col,m,i==0,.04,3.)
        for xx,df,col,m in [(j-.066,r,GREY,'s'),(j+.066,used,GRN,'v')]:
            u,v0=max(df.lower_pct)*1.e4-1.e3,max(df.upper_pct)*1.e4-1.e3
            band_mark(c,xx,u,v0,col,m,False,.04,3.)
        p=one(r,route=0);q=one(new,route=0)
        assert q.initial_ppm==p.radius_ppm and q.pass_ppm<p.radius_ppm
        col=joint[joint.case==name]
        e=one(col,policy='coarse');f=one(col,policy='fine');u=one(col,policy='joint')
        assert e.feasible_ppm==f.feasible_ppm and u.fixed==q.pass_ppm
        assert all(col.feasible_ppm+1==col.excluded_ppm)
        assert u.fixed<u.feasible_ppm<e.feasible_ppm
        rule(d,j,u.fixed,e.feasible_ppm,LIGHT,1.45)
        for val,color,m,filling in ((u.fixed,GREY,'s',False),(u.feasible_ppm,GRN,'o',True),
                                     (e.feasible_ppm,INK,'^',False)):
            pts(d,[j],[val],None,color,m,5.8,filling)
    top(a,2,[key(t,q,'none',m,t=='P')for t,q,m in routes],handlelength=1.12)
    top(b,2,[key('Original lower',ORG,'none','^',True),key('Retuned upper',GRN,'none','v',True)],
        handlelength=1.,columnspacing=1.12)
    top(c,4,[key(t,u,'none',m,f) for t,u,m,f in [('P',SKY,'o',True),('Q',VIO,'D',False),
             ('576',GREY,'s',False),('Inward',GRN,'v',False)]],handlelength=1.,columnspacing=.91)
    top(d,3,[key(t,y,'none',m,f)for t,y,m,f in [('Fixed',GREY,'s',False),('Joint',GRN,'o',True),
                 ('Either grid',INK,'^',False)]],handlelength=1.1,columnspacing=1.)
    sheet.finish()


def transfer(w):
    setup(w/'run')
    sheet=Sheet('S51',h=[183,188],topspace=23,left=[39,42,49,45],
                right=[10,14,13,11],bottom=35)
    a,b,c,d=sheet.ax
    mesh=take(sheet,w,'mesh_results','cases','ad','fine_peaks')
    revised=take(sheet,w,'border_results','cases','d','tightened')
    axes(a,xt,'Change on refinement (ppm)',(-.41,2.41),(-2.87,4.69),
         range(3),np.arange(-2,5),forces)
    dash(a,0.)
    axes(b,'Initial tension (kN)','Nodal difference (ppm)',(-.5,2.5),(-6.3,12.7),
         range(3),[-6,-3,0,3,6,9,12],forces)
    dash(b,0.)
    axes(c,'Retained modes','Maximum difference (ppm)',(-.48,2.48),(1.4e-9,1.e2),
         range(3),xlab=['12','24','48'])
    c.set_yscale('log')
    c.set_yticks([10.**j for j in range(-8,3,2)],['10⁻⁸','10⁻⁶','10⁻⁴','10⁻²','1','100'])
    c.yaxis.set_minor_locator(ticker.NullLocator())
    axes(d,'Reduction in half-width (ppm)','Excess minus target (ppm)',(-.45,3.55),(-1.53,2.12),
         range(4),np.arange(-1.5,2.1,.5))
    dash(d,0.)
    ordinary=[];energy=[]
    for j,name in enumerate(names):
        beam=take(sheet,w,'mesh_results/'+name,'carrier','a','carrier_'+str(j))
        base=take(sheet,w,'peak_results/'+name,'denominators','a','base_'+str(j))
        v=take(sheet,w,'mesh_results/'+name,'modes','bc','nodal_'+str(j))
        ordinary.append(v);energy.append(take(sheet,w,'mesh_results/'+name,'energy','c','energy_'+str(j)))
        test=take(sheet,w,'reserve_results/'+name,'trials','d','reserve_'+str(j))
        r=one(mesh,case=name,route=0)
        p=one(base,path=0)
        y1,y2=1.e6*(r.reference_low/p.high-1.),1.e6*(r.reference_high/p.low-1.)
        band_mark(a,j,y1,y2,INK,'s',False,.043,3.)
        for i,(t,col,m) in enumerate(routes):
            lo,hi=[one(beam,n_el=nel,route=i,H=10).gain for nel in (576,768)]
            xx=j+.185*(2*i-1)
            pts(a,[xx],[1.e6*(hi/lo-1.)],None,col,m,4.9,i==0)
            q0,q1=[one(v,n_el=nel,retained=24,route=i,layers=3).relative_ppm for nel in (576,768)]
            xpos=xx+np.array([-.064,.064])
            curve(b,xpos,[q0,q1],None,col,'-' if i==0 else (0,(2.,1.65)),lw=1.22)
            pts(b,xpos[:1],[q0],None,col,'o',4.7,False)
            pts(b,xpos[1:],[q1],None,col,'s',4.7,True)
        col,m=[(INK,'o'),(SKY,'D'),(ORG,'s')][j]
        indices=[];centers=[]
        for u in [r]+list(test[test.route==0].itertuples()):
            dx=0 if u is r else r.radius_ppm-u.ppm
            x=dx+.193*(j-1)
            lo,hi=excess(u)
            indices.append(x);centers.append(.5*(lo+hi))
            band_mark(d,x,lo,hi,col,m,j==0,.046,3.3)
        t=one(revised,case=name,route=0)
        x=r.radius_ppm-t.ppm+.193*(j-1)
        lo,hi=excess(t)
        y=x+.071
        rule(d,y,lo,hi,INK,2.5)
        d.plot(indices,centers,c=col,lw=.85,ls=['-','--','-.'][j],zorder=1.5)
    for entries,col,m,label0 in [(ordinary,ORG,'s','Nodal'),(energy,GRN,'o','Energy')]:
        frame=pd.concat(entries,ignore_index=True)
        for i,n in enumerate([576,768]):
            q=frame[frame.n_el==n]
            if entries is ordinary:q=q[q.layers==3]
            yy=[abs(q[q.retained==k].relative_ppm).max()for k in (12,24,48)]
            curve(c,np.arange(3)+.086*(2*i-1),yy,None,col,'--'if i==0 else'-',m,sz=4.5,filled=i==1)
    pk=[key(t,q,'none',m,t=='P')for t,q,m in routes]
    top(a,3,pk+[key('Reference',INK,'none','s')],handlelength=1.05)
    top(b,4,[key(t,q,'-' if t=='P' else (0,(2.,1.65)),None,lw=1.55)for t,q,m in routes]+
        [key('576',GREY,'none','o'),key('768',GREY,'none','s',True)],handlelength=1.1,columnspacing=.86)
    top(c,4,[key('Nodal',ORG,'none','s',True),key('Energy',GRN,'none','o',True),
        key('576',GREY,'--'),key('768',GREY,'-')],handlelength=1.19,columnspacing=.8)
    top(d,3,[key(t+' kN',q,ls,m,j==0) for j,(t,q,ls,m)in enumerate(zip(forces,[INK,SKY,ORG],
        ['-','--','-.'],['o','D','s']))],handlelength=1.68,columnspacing=.83)
    sheet.finish()

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if w.is_relative_to(BASE)or BASE.is_relative_to(w):raise ValueError('Use an isolated work directory')
    levels(w)
    brackets(w)
    transfer(w)

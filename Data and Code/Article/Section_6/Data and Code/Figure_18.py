from Graphics import *
routes=(('P',SKY,'o'),('Q',VIO,'D'))
xt='Initial tension (kN)'
def band_mark(ax,x,lo,hi,col,mark,filled=False,cap=.052,sz=3.):
    for xx,yy in [([x,x],[lo,hi]),([x-cap,x+cap],[lo,lo]),([x-cap,x+cap],[hi,hi])]:
        ax.plot(xx,yy,c=col,lw=1.04,zorder=3,solid_capstyle='butt')
    pts(ax,[x],[(lo+hi)/2],None,col,mark,sz,filled)
def rule(a,x,q,z,col,width=1.):
    a.plot([x,x],[q,z],color=col,lw=width,solid_capstyle='butt',zorder=2)
def excess(row):
    return 1.e4*row.lower_pct-1.e3,1.e4*row.upper_pct-1.e3
def draw():
    sheet=Sheet(18,rows=3,h=[162,170,168],topspace=23,left=[51,44,42,44,43,42],right=[11,13,12,13,12,11],bottom=34)
    a,b,c,d,ax5,ax6=sheet.ax
    main=get(sheet,'bc','original_grid')
    mesh=get(sheet,'c','finer_grid')
    safe=get(sheet,'cd','same_commands')
    joint=get(sheet,'d e','common_commands')
    inner=get(sheet,'c','initial_step')
    if len(main)!=18 or len(mesh)!=6 or len(safe)!=6:raise ArithmeticError('Policies')
    axes(a,'Candidate search','Absolute mismatch (ppm)',(-.51,2.51),(.000018,420),
         range(3),xlab=['Fixed','Updated','Stationary'])
    a.set_yscale('log')
    a.set_yticks([.0001,.001,.01,.1,1.,10.,100.],['0.0001','0.001','0.01','0.1','1','10','100'])
    a.yaxis.set_minor_locator(ticker.NullLocator())
    dash(d,922.,GREY)
    axes(b,xt,'Worst excess (ppm)',(-.47,2.47),(988,1066),
         range(3),[1000,1020,1040,1060],forces)
    dash(b,1000.)
    axes(c,xt,'Excess minus target (ppm)',(-.44,2.44),(-5.85,2.71),
         range(3),np.arange(-5,3),forces)
    dash(c,0.)
    axes(d,xt,'Maximum integer radius (ppm)',(-.47,2.47),(918.9,929.1),
         range(3),[920,922,924,926,928],forces)
    for j,name in enumerate(names):
        v=get(sheet,'a','proposal_'+str(j))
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
    outside(a,2,[key(t,q,'none',m,t=='P')for t,q,m in routes],handlelength=1.12)
    outside(b,2,[key('Original lower',ORG,'none','^',True),key('Retuned upper',GRN,'none','v',True)],
        handlelength=1.,columnspacing=1.12)
    outside(c,4,[key(t,u,'none',m,f) for t,u,m,f in [('P',SKY,'o',True),('Q',VIO,'D',False),
             ('576',GREY,'s',False),('Reduced',GRN,'v',False)]],handlelength=1.,columnspacing=.91)
    outside(d,3,[key(t,y,'none',m,f)for t,y,m,f in [('Fixed',GREY,'s',False),('Joint',GRN,'o',True),
                 ('Grid specific',INK,'^',False)]],handlelength=1.1,columnspacing=1.)
    checks=get(sheet,'e','corners')
    pairs=get(sheet,'f','exchange')
    axes(ax5,xt,'Margin to cap (ppm)',(-.47,2.47),(.0024,1.5),range(3),xlab=forces)
    ax5.set_yscale('log')
    ax5.set_yticks([.003,.01,.03,.1,.3,1],['0.003','0.01','0.03','0.1','0.3','1'])
    ax5.yaxis.set_minor_locator(ticker.NullLocator())
    for j,case in enumerate(names):
        u=one(joint,case=case,policy='joint')
        feasible=-max(pick(checks,case=case,policy='joint').upper_ppm)
        beyond=u.least_lower_minus_cap_ppm
        assert abs(feasible+u.upper_minus_cap_ppm)<1.e-12 and min(feasible,beyond)>0
        pts(ax5,[j-.085],[feasible],None,GRN,'o',5.,True)
        pts(ax5,[j+.085],[beyond],None,ORG,'D',4.6,False)
    outside(ax5,2,[key('Below at limit',GRN,'none','o',True),key('Above at next ppm',ORG,'none','D')],handlelength=1.)
    axes(ax6,'Updated quantities','Comparisons',(-.44,2.44),(-.45,7.12),range(3),[0,2,4,6],['Gain','Reference','Both'])
    truth=pairs.receiver_check=='exceeds'
    for j,var in enumerate(['hold_reference','change_reference_alone','receiver_check']):
        match=pairs[var]=='exceeds'
        for dx,co,ma,n in [(-.19,GRN,'o',sum(match&truth)),(0,ORG,'s',sum(match&~truth)),(.19,VIO,'D',sum(~match&truth))]:
            x=j+dx
            ax6.vlines(x,0,n,colors=co,lw=2.1,zorder=2)
            pts(ax6,[x],[n],None,co,ma,4.6,ma!='D')
    outside(ax6,3,[key(t,y,'none',m,m!='D')for t,y,m in [('Detected',GRN,'o'),('False',ORG,'s'),('Missed',VIO,'D')]],handlelength=1.,columnspacing=1.)
    sheet.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

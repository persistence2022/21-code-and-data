from Graphics import *
from decimal import Decimal, ROUND_CEILING
routes=(('P',SKY,'o'),('Q',VIO,'D'))
def draw():
    sheet=Sheet(17,h=[186,185],topspace=23,left=[43,41,45,43],
                right=[11,12,10,13],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    z=get(sheet,'a','references')
    v=get(sheet,'bc','settings')
    y=get(sheet,'cd','commands')
    ref=get(sheet,'c','peaks')
    base=one(ref,path=0).low
    axes(a,'Initial tension (kN)','Excess minus target (ppm)',(-.49,2.49),(-2.32,.53),
        range(3),np.arange(-2.,.51,.5),forces)
    dash(a,0.)
    for j,name in enumerate(names):
        row=one(z,case=name)
        for h,(mode,col,m) in enumerate([('before',GREY,'s'),('after',GRN,'o')]):
            left,right=(row[mode+'_'+suffix+'_pct']*1.e4-1.e3 for suffix in ('low','high'))
            bracket(a,j+(h-.5)*.26,left,right,col,None,True,.051)
            pts(a,[j+(h-.5)*.26],[right],None,col,m,4.4,True)
    top(a,2,[key(t,u,'none',p,True) for t,u,p in [('Initial',GREY,'s'),('Refined',GRN,'o')]],handlelength=1.2)


    part=v[(v.case==names[0])&(v.source_method==22)&(v.operation.isin(['offset','q4']))]
    axes(b,'Stiffness change (%)','Damping change (%)',(-1.5,1.5),(-1.5,1.5),
         [-1,0,1],[-1,0,1],['−0.1','0','+0.1'],['−0.1','0','+0.1'])
    b.grid(False)
    for sp in b.spines.values():sp.set_visible(False)
    b.tick_params(length=0,pad=3.)
    exact=pd.read_csv(sheet.source/'settings.csv',dtype=str,keep_default_na=False)
    for r in part.itertuples():
        i,j=r.perturb_k_permille,r.perturb_d_permille
        assert r.common_decision in ('pass','exceeds')
        route='P'if r.P_low>r.Q_high else'Q'if r.Q_low>r.P_high else'P / Q'
        fail=r.common_decision=='exceeds'
        rect=Rectangle((i-.49,j-.477),.98,.954,facecolor=face(ORG,.26) if fail else PALE,
                       edgecolor=ORG if fail else ICE,lw=1.4 if fail else .35,zorder=1)
        b.add_patch(rect)
        label(b,i,j+.16,route,'#8B3707' if fail else INK,'center',s=9.3,weight='bold')
        upper=Decimal(exact.loc[r.Index,'common_high_pct'])*10000
        assert abs(float(upper)-1.e4*r.common_high_pct)<1.e-8
        label(b,i,j-.17,str(upper.quantize(Decimal('0.0001'),rounding=ROUND_CEILING)),INK,'center',s=9.65)
    outside(b,3,[key('Peak excess (ppm)',INK,'none')]+[Patch(label=t,facecolor=f,edgecolor=g,lw=1.4 if g==ORG else .4)
            for t,f,g in [('Meets cap',PALE,ICE),('Exceeds cap',face(ORG,.26),ORG)]],handlelength=1.18,columnspacing=.94)


    axes(c,'Applied changes','Peak excess (ppm)',(-.46,3.46),(140,1260),
         range(4),np.arange(200,1201,200),['None','Stiffness','Damping','Both'])
    dash(c,1000.)
    for i,((lab,col,m),(x1,x2))in enumerate(zip(routes,[(-1,1),(1,-1)])):
        r=one(y,case=names[0],command='common',group='all',role=i)
        assert (r.control_u,r.control_v)==(x1,x2)
        xx=np.arange(4)+.105*(2*i-1)
        yy=[(one(part,perturb_k_permille=u,perturb_d_permille=v)[lab+'_high']/base-1)*1.e6
            for u,v in [(0,0),(x1,0),(0,x2),(x1,x2)]]
        for x,q in zip(xx,yy):c.plot([x,x],[yy[0],q],color=col,lw=1.1,zorder=3)
        pts(c,xx,yy,lab+('  (−, +)'if i==0 else'  (+, −)'),col,m,5.4,i==0)
    outside(c,2,handlelength=1.14)
    axes(d,'Initial tension (kN)','Worst excess (%)',(-.48,2.48),(.074,.119),
         range(3),np.arange(.08,.116,.01),forces)
    dash(d,.1)
    for j,name in enumerate(names):
        shared=one(y,case=name,command='common',group='all',role=2)
        fixed=one(y,case=name,command='known',group='all',role=2)
        assert shared.cover_complete==1
        bracket(d,j-.097,shared.robust_lower_pct,shared.robust_upper_pct,ORG,None,False,.055)
        bracket(d,j+.097,fixed.low_pct,fixed.high_pct,GRN,'o',True,.055)
    from matplotlib.path import Path as Stroke
    caps=Stroke([(-.42,-.5),(.42,-.5),(0.,-.5),(0.,.5),(-.42,.5),(.42,.5)], [1,2,1,2,1,2])
    outside(d,2,[key('Shared minimum',ORG,'none',caps,False,sz=8.55),
             key('Path settings',GRN,'none','o',True)],handlelength=1.,columnspacing=1.2)
    sheet.finish()


if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

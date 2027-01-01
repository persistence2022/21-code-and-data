from Graphics import *
def draw():
    s=Sheet(13,h=[179,182],topspace=26,left=[42,46,46,46],bottom=35,right=[10,15,10,15])
    a,b,c,d=s.ax
    v=get(s,'a d','profiles')
    t=get(s,'b c','tradeoff')
    u=get(s,'b c','switch').iloc[0]
    R=get(s,'d','reference')
    axes(a,'Distance from root (m)','Error threshold (nm/N)',(0.,61.5),(-.35,13.65),range(0,61,10),[0,3,6,9,12])
    for k,lab,col,ls,m in [('half0_nm_N','Exact',GRN,'-','o'),('half1_nm_N','1%',ORG,'--','s'),('half5_nm_N','5%',VIO,'-.','D')]:
        curve(a,v.x_m,v[k],lab,col,ls,m,70,1.27,3.8,col==VIO)
    leg(a,loc="upper left",handlelength=1.5)
    z=t[t.delta<=.0600000001].copy();z['x']=100*z.delta
    axes(b,'Reference error bound (%)','Branch threshold (nm/N)',(-.05,6.05),(4.,13.5),range(7),[4,6,8,10,12])
    axes(c,'Reference error bound (%)','Preferred station (m)',(-.05,6.05),(24.8,50.5),range(7),[25,30,35,40,45,50])
    border=u.delta*100.
    for k,col,ms,ls,lab in [('p',SKY,'o','-','P larger'),('q',VIO,'D','--','Q larger')]:
        curve(b,z.x,z[k+'_half_nm_N'],lab,col,ls,ms,27,1.25,3.8,k=='q')
        sub=z[z.x<=border+1e-10]if k=='p'else z[z.x>=border-1e-10]
        curve(c,sub.x,sub[k+'_position_m'],lab,col,ls,ms,13 if k=='p'else 28,1.3,3.95,k=='q')
        pts(c,[border],[u['position_'+k.upper()+'_m']],None,col,ms,5.,k=='q')
    for ax in (b,c):mark(ax,border,GREY)
    pts(b,[border],[u.threshold_nm_N],None,INK,'o',4.5,True)
    outside(b);label(c,1.30,43.4,f'{border:.4f}%',GREY,weight='bold')
    label(c,1.30,38.4,f'{u.position_P_m:.4f} m  or  {u.position_Q_m:.4f} m',INK)
    leg(c,loc="upper right",nc=2,handlelength=1.42)
    from Station import Span, level
    basis=Span()
    inner=R[R['mode']=='absent'].reference_fe_position_m.iloc[0]
    outer=R[(R['mode']=='same')&(R.eta==0)].position_m.iloc[0]
    axes(d,'Reference error bound (%)','Error threshold (nm/N)',(-.05,6.05),(4.,13.55),range(7),[4,6,8,10,12])
    for pos,co,sty,shape,idx in [(inner,ORG,'--','s',14),(outer,SKY,'-.','o',5)]:
        curve(d,z.x,[level(basis.value(pos)[0],v0)for v0 in z.delta],f'{pos:.4f} m',co,sty,shape,(idx,32),1.08,4.,False,z=4)
    curve(d,z.x,z.best_nm_N,'Optimal',GRN,'-',None,lw=2.,z=2)
    dash(d,12,GREY,(0,(1.25,2.2)),.86)
    mark(d,border,GREY)
    outside(d,3,handlelength=1.25,columnspacing=.64,handletextpad=.31)
    label(d,5.92,12.48,'12 nm/N',GREY,'right')
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

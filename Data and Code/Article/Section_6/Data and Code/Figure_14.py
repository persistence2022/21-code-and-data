from Graphics import *
def draw():
    s=Sheet(14,h=[178,180],topspace=[25,24,25,25],left=[45,49,45,47],right=[13,15,13,15],bottom=[35,35,35,35])
    a,b,c,d=s.ax
    target='anchor_results/locked/refined'
    z=get(s,'a b','scenarios')
    v=get(s,'c','limits')
    src=get(s,'a b c d','sources')
    v=v[v.branch==target].sort_values('target_pct')
    z=z[(z.branch==target)&(z.target_pct==.1)&(z.setting_error_pct<=.05001)]
    u=src[src.branch==target].iloc[0]
    L,U,B=u.low_ratio,u.upper_stored_ratio,u.own_stored_ratio
    K=np.sqrt(L/B)
    crit=100*(K-1.)/(K+1.)
    x=np.linspace(0.,.05,351)
    err=lambda a:(1+a/100)/(1-a/100)
    bounds_at=lambda x:(100*(np.maximum(1.,L/err(x))-1),100*(U*err(x)-1),100*(B*err(x)-1))
    p,q,h=bounds_at(x)
    for arr,k in zip(bounds_at(z.setting_error_pct.to_numpy()),['common_min_lower_pct','retained_common_upper_pct','retained_own_upper_pct']):
        assert max(abs(arr-z[k]))<1e-10
    assert abs(np.diff(np.array(bounds_at(crit))[[0,2]])[0])<1.e-10
    xl='Relative gain error (%)'
    xt=np.arange(6)*.01
    axes(a,xl,'Excess bound (%)',(-.001,.051),(-.01,.28),xt,[0,.05,.10,.15,.2,.25])
    dash(a,.1,GREY)
    a.fill_between(x,p,q,facecolor=face(SKY,.11),edgecolor='none',zorder=.95)
    curve(a,x,q,'Joint upper',SKY,'-',None)
    curve(a,x,p,'Joint lower',SKY,'--',None)
    curve(a,x,h,'Separate',GRN,'-.',None)
    outside(a,3,fontsize=9.0,handlelength=1.4,columnspacing=.85)
    axes(b,xl,'Lower bound on saving (pp)',(-.001,.051),(-.065,.168),xt,[-.05,0,.05,.10,.15])
    dash(b,0.,GREY)
    curve(b,x,p-h,'Envelope',VIO,'-',None)
    pts(b,z.setting_error_pct,z.signed_gain_floor_pp,'Evaluated',VIO,'o',4.)
    mark(b,crit,ORG)
    label(b,crit-.0016,-.038,format(crit,'.5f')+'%',ORG,'right',s=9.5)
    outside(b,2,handlelength=1.55)
    axes(c,'Excess criterion (%)','Error boundary (%)',(-.5,3.5),(-.018,.542),range(4),[0,.1,.2,.3,.4,.5],['0.10','0.25','0.50','1.00'])
    for shift,k,col,m,tag in [(-.085,'common_cut_pct',SKY,'s','Joint'),(.085,'own_cut_pct',GRN,'D','Separate')]:
        xx=np.arange(4)+shift
        c.vlines(xx,0,v[k],color=col,lw=1.)
        pts(c,xx,v[k],tag,col,m,4.8,m=='D')
    leg(c,loc='upper left',handlelength=1.12)


    axes(d,'Excess criterion (%)','Joint error boundary (%)',(.048,.263),(-.004,.068),[.05,.1,.15,.2,.25],[0,.02,.04,.06])
    l,r=100*(L-1),100*(U-1)
    d.axvspan(l,r,color=ICE,zorder=.4)
    for x1,x2,f,k,col,ls in [(.05,l,L,1,ORG,'--'),(r,.26,U,-1,GRN,'-')]:
        xx=np.linspace(x1,x2,150)
        y=100*k*(f-(1+xx/100))/(f+(1+xx/100))
        curve(d,xx,y,'Excluded'if k==1 else'Feasible',col,ls,None)
    for row in v.itertuples():
        if row.target_pct<=.26:
            pts(d,[row.target_pct],[row.common_cut_pct],None,ORG if row.target_pct==.1 else GRN,'o',4.6,row.target_pct!=.1)
    outside(d,2,handlelength=1.55)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

from style import *

def f4():
    f=Sheet(4,h=[175,176],left=[48,42,45,42],right=14)
    a,b,c,d=f.ax
    r=f.take('@continuation','b c d')
    z=f.take('@branch_points','a b c')
    u=f.take('@continuous','d')
    h=pick(table('projection'),case_id=1,Omega=[.75,1,1.27])
    mass=pick(table('rotors'),MW=5).mi.iloc[0]
    h['ratio']=h.threshold/mass
    f.data('thresholds',h,'projection rotors','a')

    for j,(name,color,cat) in enumerate([('Rotor',TOWER,2),('Single blade',SOUTH,1)]):
        x=pick(z,method=cat).sort_values('transition').ratio.values
        y=1-j
        a.plot(x,[y,y],color=color,lw=1.45)
        pts(a,x[0],y,'Contact',color,'o',6)
        pts(a,x[1],y,'Release',color,'s',5.3,True)
        for i,val in enumerate(x):
            label(a,val+(-.00063 if i==0 else .00063),y,f'{val:.4f}',color,'right' if i==0 else 'left',s=9.1)
    for j,row in enumerate(h.itertuples()):
        y=4-j
        pts(a,row.ratio,y,'Equal height',GRN,'D',4.8,True)
        label(a,row.ratio-.00072,y,f'{row.ratio:.4f}',GRN,'right',s=9)
    axes(a,XRT,'',(1.032,1.055),(-.54,4.47),[1.035,1.040,1.045,1.050,1.055],range(5),
        ['1.035','1.040','1.045','1.050','1.055'],['Single','Rotor','1.27 rad/s','1.00 rad/s','0.75 rad/s'])
    a.tick_params(axis='y',length=0)
    top(a,3,[key('Equal height',GRN,'none','D',True),key('Contact',GREY,'none','o'),key('Release',GREY,'none','s',True)],handlelength=.9,columnspacing=1.15)
    for ax,y,cname in [(b,'k',YSK),(c,'d',YDC)]:
        for tag,col,lab,ls in [('tower',TOWER,'Three channels','-'),('single',SOUTH,'Single blade','--')]:
            yy=r[y+'_'+tag]/1000
            v=pick(z,method=1 if tag=='single' else 2).sort_values('transition')
            curve(ax,*window(r.ratio,yy,1.034,1.055),lab,col,ls)
            for j,q in enumerate(v.itertuples()):
                val=q.k_scaled*100 if y=='k' else q.d_scaled*100
                pts(ax,q.ratio,val,'_nolegend_',col,['o','s'][j],5,j==1)
        top(ax)
        axes(ax,XRT,cname,(1.034,1.055),(-4,70) if y=='k' else (126.3,139.1),
             [1.035,1.04,1.045,1.05,1.055], [0,15,30,45,60] if y=='k' else [128,130,132,134,136,138],['1.035','1.040','1.045','1.050','1.055'])
    curve(d,r.ratio,r.loss_vs_tower_pct,'Branch comparison',TOWER)
    p=pick(u,method=1)
    pts(d,p.ratio,p.loss_point_pct,'Periodic reference',PER,'D',5,True)
    dash(d,1)
    label(d,1.135,1.23,'1% reference',GREY,'right',s=9)
    axes(d,XRT,YLS,(.943,1.147),(-.22,4.32),[.95,1,1.05,1.1,1.14],[0,1,2,3,4],['0.95','1.00','1.05','1.10','1.14'])
    top(d,handlelength=1.48)
    f.finish()

def f5():
    f=Sheet(5,h=[178,174],left=43,right=10)
    a,b,c,d=f.ax
    curves=f.take('channel_curves','a b',ratio=1.07,method=3,Omega=[.75,1.27])
    sweep=f.take('speed_sweep','c d',ratio=1.07,method=[1,3])
    for ax,om,xlim,ylim,tx in [(a,.75,(6.25,6.86),(84,125.5),[6.3,6.4,6.5,6.6,6.7,6.8]),(b,1.27,(7.10,7.699),(84,125.5),[7.1,7.2,7.3,7.4,7.5,7.6])]:
        p=pick(curves,Omega=om)
        cropped={nm:window(p.omega,p[nm],*xlim)[1]for nm in ('collective','lower','upper')}
        p=pd.DataFrame(dict(omega=window(p.omega,p.collective,*xlim)[0],**cropped))
        tracks(ax,p,'omega',me=23)
        for line in ax.lines:
            m0,ms=line.get_markevery()
            line.set_markevery([j for j in range(m0,len(p),ms) if xlim[0]+.01<p.omega.iloc[j]<xlim[1]-.01])
        axes(ax,XFR,YGN,xlim,ylim,tx,[85,95,105,115,125])
        top(ax,3,columnspacing=.9)
        label(ax,.045,.90,f'{om:.2f} rad/s',INK,relative=True,s=9.4)
    p=pick(sweep,method=3)
    tracks(c,p,'Omega',me=8)
    top(c,3,columnspacing=.9)
    axes(c,XOM,YPG,(.735,1.285),None,[.75,.85,.95,1.05,1.15,1.25])
    q=pick(sweep,method=1)
    curve(d,q.Omega,q.worst,'Single blade',SOUTH,'--','s',8)
    curve(d,p.Omega,p.worst,'Periodic rotor',PER,'-','o',8)
    axes(d,XOM,YPG,(.735,1.285),None,[.75,.85,.95,1.05,1.15,1.25])
    top(d)
    f.finish()

def f6():
    f=Sheet(6,h=[174,174],left=[46,42,46,42],right=11)
    a,b,c,d=f.ax
    t=f.take('path/span','a b',subdivision=8)
    k=f.take('ports_basis','c',subdivision=8)
    y=f.take('path/static_flexibility','d',subdivision=8)
    p=pick(t,fixed=1);q=pick(t,fixed=0)

    path_curves(a,p.fraction,p.density*1e9,q.fraction.iloc[:-1],q.density.iloc[:-1]*1e9)
    tens(a)
    axes(a,'Span fraction','Flexibility density (1/GN)',(0,1),None,np.linspace(0,1,6))
    top(a)
    path_curves(b,p.fraction,100*p.cumulative,q.fraction,100*q.cumulative)
    axes(b,'Span fraction','Accumulated flexibility (%)',(0,1),(-3,104),np.linspace(0,1,6),[0,25,50,75,100])
    top(b)
    u=pick(k,path=1);v=pick(k,path=2)
    c.set_xscale('log')
    pos=[0,1,2,4,7,14,29,59,119,239,479,767]
    path_curves(c,u.modes,100*u.fraction,v.modes,100*v.fraction,pos)
    axes(c,'Retained modes','Captured flexibility (%)',(.88,920),(-2,104),[1,3,8,20,50,125,310,768],[0,25,50,75,100],
         ['1','3','8','20','50','125','310','768'])
    c.xaxis.set_minor_locator(ticker.NullLocator())
    top(c)
    scale=y.loading.iloc[-1]/y.mesh.iloc[-1]
    curve(d,y.fraction,scale*y.polynomial,'Integral',INK)
    pts(d,y.fraction,y.loading,'Beam modes',VIO,'o',4.2)
    axes(d,XMX,'Scaled residual flexibility',(-.03,1.03),(-.012,.343),np.linspace(0,1,6),np.arange(0,.321,.08))
    top(d)
    f.finish()

def f7():
    f=Sheet(7,h=[181,169],topspace=[35,35,24,24],left=[44,45,44,45],right=10)
    a,b,c,d=f.ax
    p=f.take('ports_curves','a b c d')
    for l,x,y in [(1,a,c),(2,b,d)]:
        vals=pick(p,path=l).pivot(index='omega',columns='model',values='worst')
        for j,lab,col,ls,m in [(1,'One mode',FIRST,'--',None),(2,'Eight modes',EIGHT,'-.',None),(5,'Full beam',MESH,'-',None),(4,'First moment',MOM,'none','o')]:
            curve(x,vals.index,vals[j],lab,col,ls,'^' if j==2 else m,(9 if j==2 else 23,32),sz=3.3,lw=1.2 if j!=5 else 1.42,z=4 if j==2 else 5 if j==4 else 3)
        near=(vals.index>=5.75)&(vals.index<=8.3)
        high=vals.loc[near].max().max()
        axes(x,XFR,YGN,(4.97,9.03),(0,high*1.085),[5.,6.,7.,8.,9.])
        label(x,.045,.90,'Constant offset' if l==1 else 'Tapered offset',FIX if l==1 else TAPER,relative=True,s=9.25)
        top(x,2,handlelength=1.9,columnspacing=1.5)
        for i,(j,lab,col,ls,m) in enumerate([(3,'Static matrix',STAT,'--','D'),(4,'First moment',MOM,'-','o')]):
            err=100*(vals[j]/vals[5]-1)
            curve(y,vals.index,err,lab,col,ls,m,(20*i,52),sz=3.4)
        axes(y,XFR,'Signed gain error (%)',(4.97,9.03),None,[5.,6.,7.,8.,9.])
        label(y,.045,.90,'Constant offset' if l==1 else 'Tapered offset',FIX if l==1 else TAPER,relative=True,s=9.25)
        dash(y)
        top(y,2)
    f.finish()

def f8():
    f=Sheet(8,h=[168,183],left=[44,43,79,79],right=[10,10,6,6],topspace=[24,24,25,25])
    a,b,c,d=f.ax
    p=f.take('@wide_decisions','a b c d')
    for ax,col,yl,lim in [(a,'k_kNm',YSK,(-90,1380)),(b,'d_kNsm',YDC,(88,163))]:
        for path,lc,ls,sy,s in [(1,FIX,'-','o','Constant'),(2,TAPER,'--','s','Tapered')]:
            z=pick(p,path=path,method=7)
            curve(ax,z.ratio,z[col],s,lc,ls,sy,filled=True)
        z=pick(p,path=1,method=2)
        curve(ax,z.ratio,z[col],'One mode',FIRST,':','D',sz=3.2)
        top(ax,3,columnspacing=.75,handlelength=1.5)
        axes(ax,XRT,yl,None,lim)
        xtR(ax)
    names=['1 mode, isolated','1 mode, rotor','Cable only','Static matrix','First moment','Beam, isolated','Beam, rotor']
    for i,ax in enumerate([c,d],1):
        q=pick(p,path=i).pivot(index='method',columns='ratio',values='loss_pct')
        ax.grid(False);ax.tick_params(length=0)
        for jj,values in enumerate(q.to_numpy()):
            for ii,v in enumerate(values):
                color=INK
                if v==0:bg='#F1F5F8'
                elif v<.1:bg='#D9EEE8'
                elif v<1:bg='#FBEAC9'
                elif v<10:bg='#F3C09E'
                elif v<100:bg='#B24710';color=WHITE
                else:bg='#7C300D';color=WHITE
                ax.add_patch(Rectangle((ii-.49,jj-.48),.98,.96,facecolor=bg,edgecolor='none'))
                val='0' if v==0 else ('<0.0001' if v<.0001 else f'{v:.4f}')
                label(ax,ii,jj,val,ink_for(bg),'center',s=9.05)
        axes(ax,XRT,'',(-.5,3.5),(6.5,-.5),range(4),range(7),['0.95','1.00','1.07','1.14'],names)
        for spine in ax.spines.values():spine.set_visible(False)
        top(ax,1,[key('Constant offset, loss (%)',FIX,'-','o',True) if i==1 else key('Tapered offset, loss (%)',TAPER,'--','s',True)],dx=-10)
    f.finish()

def f9():
    f=Sheet(9,h=[174,185],left=[44,43,44,43],right=12,topspace=[33,24,25,36])
    a,b,c,d=f.ax
    s=f.take('routes/route_arms','a',subdivision=8,onset=[-1.,0.,.75,.95,1.])
    z=f.take('@route_decisions','b c d')
    for p0,lname,cl,ls in [(1.,'Constant',FIX,'-'),(0.,'Tapered',TAPER,'--'),(.75,'75%',VIO,'-.'),(.95,'95%',ORG,(0,(3,1,1,1,1,1))),(-1.,'Chord',INK,':')]:
        t=pick(s,onset=p0)
        curve(a,t.fraction,t.offset,lname,cl,ls,lw=1.19)
    top(a,3,columnspacing=1.,handlelength=1.6)
    axes(a,'Span fraction','Offset (m)',(-.015,1.018),(-.046,1.41),np.linspace(0,1,6),[0,.3,.6,.9,1.2])
    u=pick(z,method=7)
    v=u[u.onset>=0].sort_values('onset')
    r=pick(u,onset=-1)
    curve(b,v.onset,100*v.chord_fraction,'Piecewise linear',VIO,'-','o',[0,1,2,3,4,5,6,7,8,9,10,13],sz=4.1)
    dash(b,50,ORG)
    dash(b,100*r.chord_fraction.iloc[0],INK,':')
    label(b,.05,52.7,'Half chord',ORG,s=9.)
    label(b,.05,17.55,'Chord profile',INK,s=9.)
    axes(b,'Taper onset as a fraction of span','Largest offset / chord (%)',(-.03,1.03),(14,57),np.linspace(0,1,6),[20,30,40,50])
    top(b,1)
    for j,lab,cl,ls,m in [(2,'One mode',FIRST,'--','s'),(7,'Full beam',MESH,'-','o')]:
        q=pick(z,method=j)
        n=q[q.onset>=0].sort_values('onset')
        curve(c,n.onset,n.k_kNm,lab,cl,ls,m,[0,1,2,3,4,5,6,7,8,9,10,13] if j==2 else None,sz=3.7)
    axes(c,'Taper onset as a fraction of span',YSK,(-.03,1.03),(-10,1080),np.linspace(0,1,6),[0,250,500,750,1000])
    top(c,2)
    for j,lab,cl,ls,m in [(2,'One mode',FIRST,'--','s'),(4,'Static',STAT,'-.','D'),(5,'Moment',MOM,'-','o')]:
        q=pick(z,method=j)
        n=q[q.onset>=0].sort_values('loading')
        curve(d,n.loading,n.loss_pct,lab,cl,ls,m,sz=3.85)
        q=q[q.periodic_loss_pct.notna()]
        p0=q[q.onset>=0]
        pts(d,p0.loading,p0.periodic_loss_pct,'_nolegend_',cl,m,3.3,True)
        q=pick(q,onset=-1.)
        pts(d,q.loading,q.periodic_loss_pct,'_nolegend_',cl,'x',6.2,True,z=7)
    tens(d)
    axes(d,'Scaled residual flexibility',YLS,(-.006,.327),(.002,245),[0,.08,.16,.24,.32])
    h=[key('One mode',FIRST,'--','s'),key('Static',STAT,'-.','D'),key('Moment',MOM,'-','o'),
       key('Periodic taper',GREY,'none','o',True),key('Periodic chord',GREY,'none','x',True)]
    top(d,3,[h[0],h[3],h[1],h[4],h[2]],dx=-7,columnspacing=1.,handlelength=1.24)
    f.finish()

def f10():
    f=Sheet(10,h=[177,178],topspace=[34,24,34,24],left=[45,43,45,43],right=10)
    a,b,c,d=f.ax
    z=f.take('@wide_mixing','a b c d')
    s=f.take('@spring_shift','a')
    for col,lab,colr,ls,m in [('analytic_shift','Scalar estimate',GOLD,'--',None),('mesh_shift','Full beam',MESH,'-',None),('moment_shift','First moment',MOM,'none','o'),('scalar_shift','Cable only',SCALAR,'none','^')]:
        curve(a,s.fraction,s[col],lab,colr,ls,m,2 if m else None,sz=4.15)
    axes(a,XMX,'Stiffness shift (kN/m)',(-.028,1.028),(-95,1090),np.linspace(0,1,6),[0,250,500,750,1000])
    top(a,2,columnspacing=1.)
    dash(a,0)
    for j,lab,colr,ls,m in [(2,'One mode',FIRST,'--','s'),(3,'Cable only',SCALAR,'-.','^'),(5,'Moment',MOM,'-','o')]:
        p=pick(z,method=j)
        curve(b,p.fraction,p.loss_pct,lab,colr,ls,m,1 if j==5 else 2,sz=3.8)
    b.set_yscale('symlog',linthresh=.001,linscale=.68)
    axes(b,XMX,YLS,(-.025,1.025),(-.00039,210),np.linspace(0,1,6),[0,.001,.01,.1,1,10,100],ylab=['0','0.001','0.01','0.1','1','10','100'])
    top(b,3,columnspacing=.8,handlelength=1.55)
    for j,lab,colr,ls,m in [(11,'Taper design',TAPER,'--','s'),(12,'Constant design',FIX,'-.','o'),(10,'Midpoint design',VIO,':','D'),(9,'Shared design',ORG,'-','^')]:
        p=pick(z,method=j)
        curve(c,p.fraction,p.worst,lab,colr,ls,m,2,sz=4)
    axes(c,XMX,YPG,(-.025,1.025),None,np.linspace(0,1,6))
    top(c,2,columnspacing=1.)
    for j,lab,colr,ls,m in [(9,'Shared design',ORG,'-','^'),(10,'Midpoint design',VIO,':','D')]:
        p=pick(z,method=j)
        curve(d,p.fraction,p.loss_pct,lab,colr,ls,m,2,sz=4)
    axes(d,XMX,YLS,(-.025,1.025),(-3,92),np.linspace(0,1,6),[0,20,40,60,80])
    top(d)
    f.finish()

def f11():
    f=Sheet(11,h=[182,171],left=[43,47,43,47],right=[11,12,11,12],topspace=[24,35,24,24])
    a,b,c,d=f.ax
    p=f.take('channel_curves','a',ratio=1.07,method=3,Omega=1.27)
    q=f.take('split_scaling','b c')
    u=f.take('split_points','a b c')
    x=f.take('mode_crossings','a')
    y=f.take('@mistuned_gains','d',ratio=1.14,pattern=1)
    ys=f.take('@mistuned_choices','d',ratio=1.14,pattern=1,method=['operator','diagonal'])

    for j,(keyn,cl,ls,m,title) in enumerate([('lower',C1,'--','s','Lower'),('upper',C2,'-.','^','Upper')]):
        xx,yy=window(p.omega,p[keyn]-p.collective,7.025,7.20)
        curve(a,xx,yy,title,cl,ls,m,[i for i,v in enumerate(xx) if 7.029<v<7.197 and (i+3*j)%6==0],sz=3.8)
    dash(a,0,C0,'-')
    for j,k in enumerate(x.itertuples()):
        mark(a,k.omega,LIGHT,':')
        pts(a,k.omega,k.lower-k.collective,'_nolegend_',INK,'D',4.3,True)
    axes(a,XFR,'Gain minus collective (μm/N)',(7.025,7.20),(-.86,1.68),[7.04,7.08,7.12,7.16,7.20])
    top(a,3,a.get_legend_handles_labels()[0]+[key('Crossing',INK,'none','D',True)],handlelength=1.35,columnspacing=.92)
    for j,lab,colr,ls,m in [(1,'Peak',INK,'-','o'),(2,'Tie',VIO,'--','D'),(3,'Near tie',ORG,'-.','^')]:
        v=pick(q,case_id=j)
        curve(b,v.epsilon,v.prediction,lab,colr,ls,lw=1.1)
        pts(b,v.epsilon,v.relative_gap,'_nolegend_',colr,m,4.1)
        curve(c,v.epsilon,v.ratio,lab,colr,ls,m,sz=4.1)
    tens(b,'x',1);tens(b,'y',2)
    axes(b,'Fractional stiffness perturbation','Relative gain gap',(6e-7,.09),(1e-12,1.))
    tens(c,'x');tens(c)
    dash(c,1,LIGHT,':')
    axes(c,'Fractional stiffness perturbation','Computed / leading term',(6e-7,.09),(.28,60))
    series=c.get_legend_handles_labels()[0]
    top(b,3,[series[0],key('Leading term',GREY),series[1],key('Computed',GREY,'none','o'),series[2]],dx=-7,handlelength=1.32,columnspacing=.96)
    top(c,3)

    yy=y.sort_values('operator').iloc[:6].sort_values('operator')
    x0=np.arange(len(yy))
    for j,(col,lab,colr,m)in enumerate([('diagonal','Diagonal',FIRST,'s'),('operator','Operator',PER,'o')]):
        for i,(_,row)in enumerate(yy.iterrows()):
            if not j:d.vlines(i,row.diagonal,row.operator,colors=LIGHT,lw=1.15)
        pts(d,x0,yy[col],lab,colr,m,5,filled=bool(j))
    axes(d,'Design index',YPG,(-.54,5.54),None,x0,None,[str(int(t))for t in yy.id])
    top(d)
    f.finish()

def f12():
    f=Sheet(12,h=[173,172],left=[42,43,42,43],right=10)
    a,b,c,d=f.ax
    u=f.take('amplitude_curves','a b')
    y=f.take('directions','c',ratio=1.07,id=19,Omega=1.27)
    q=f.take('@load_classes','d')
    for j,lab,colr,ls,m in [(1,'Zero mean',P1,'-','o'),(2,'One blade',P2,'--','^')]:
        p=pick(u,pattern=j)
        t=p.operator
        for ax,r in [(a,100*(p.equal-p.diagonal)/t),(b,100*(t-p.equal)/t)]:
            curve(ax,p.omega,r,lab,colr,ls,m,(10+14*j,46),sz=3.95)
        z=pick(y,pattern=j)
        curve(c,z.epsilon*100,100*z.mag1**2,lab,colr,ls,m,sz=5)
        pp=pick(q,pattern=j)
        lim=pp.groupby('epsilon').total_pct.agg(['min','max']).reset_index()
        off=(j*2-3)*.068
        xs=lim.epsilon*100+off
        d.vlines(xs,lim['min'],lim['max'],color=colr,lw=1.05)
        for x,lo,hi in zip(xs,lim['min'],lim['max']):
            d.hlines([lo,hi],x-.046,x+.046,color=colr,lw=1.)
        pp=pick(pp,id=19)
        curve(d,100*pp.epsilon+off,pp.total_pct,lab,colr,ls,m,sz=4.3,filled=True,z=5)
    axes(a,XFR,'Phase increment (%)',(4.97,9.03),None,[5,6,7,8,9])
    axes(b,XFR,'Amplitude increment (%)',(4.97,9.03),(-.3,6.32),[5,6,7,8,9],[0,1,2,3,4,5,6])
    axes(c,'Blade 1 stiffness change (%)','Blade 1 force share (%)',(.25,5.25),(28,104),[.5,1,2,3,4,5],[40,60,80,100])
    dash(c,100/3)
    label(c,4.98,38.6,'Equal amplitudes',GREY,'right',s=9.1)
    axes(d,'Blade 1 stiffness change (%)','Total gap at the peak (%)',(.23,5.28),(-.5,16),[.5,1,2,3,4,5],[0,3,6,9,12,15])
    for ax in [a,b,c,d]:top(ax,2)
    f.finish()

def f13():
    f=Sheet(13,h=[173,176],left=[43,43,46,45],right=[10,11,10,11],topspace=[25,25,25,25])
    a,b,c,d=f.ax
    q=f.take('@band_responses','a b',method=9,cols='fraction ratio method k_kNm d_kNsm Omega mode response_lower response_upper lower_at')
    t=f.take('@path_switch','b c')
    g=f.take('@band_decisions','d',method=5)
    z=f.take('@path_continuum','d',method=9)
    u=q.groupby(['fraction','mode']).response_lower.max().unstack().reset_index()
    tracks(a,u,'fraction',(1,2,3),3)
    axes(a,XMX,YPG,(-.021,1.022),(140,220),np.linspace(0,1,6),[140,160,180,200,220])
    top(a,3,columnspacing=.85,handlelength=1.35)
    p=q.loc[q.groupby('fraction').response_lower.idxmax()].sort_values('fraction')
    h=t[t.uniform_min.notna()].sort_values('Omega')
    for j,om,cl,m,ls in [(1,.75,C0,'o','-'),(3,1.27,C2,'^','-.')]:
        v=p[p['mode']==j]
        assert (v.Omega==om).all()
        x=h[h['mode']==j].iloc[0]
        joinx=x.x0 if j==1 else x.x1
        joiny=x.omega0 if j==1 else x.omega1
        x0=np.r_[v.fraction,joinx];y0=np.r_[v.lower_at,joiny];idx=np.argsort(x0)
        curve(b,x0[idx],y0[idx],f'{om:.2f} rad/s',cl,ls,m,sz=3.8)
    mark(b,np.mean([h.x0.iloc[0],h.x1.iloc[0]]),LIGHT,':')
    axes(b,XMX,'Peak frequency estimate (rad/s)',(-.021,1.022),(6.57,7.26),np.linspace(0,1,6),[6.6,6.8,7.,7.2])
    top(b)
    for u0,tl,col,sy in [(h.iloc[0],'Collective',C0,'o'),(h.iloc[1],'Upper',C2,'^')]:
        for j,(lo,hi)in enumerate([(u0.lo0,u0.hi0),(u0.lo1,u0.hi1)]):
            pts(c,[j],[(lo+hi)/2],tl if j==0 else '_nolegend_',col,sy,5.65,True)
            c.vlines(j,lo,hi,color=col,lw=1.1)
            label(c,j+(.075 if j==0 else -.075),(lo+hi)/2,f'{(lo+hi)/2:.4f}',col,'left'if j==0 else 'right',s=9.1)
    axes(c,XMX,YPG,(-.14,1.14),(150.285,150.335),[0,1],[150.29,150.30,150.31,150.32,150.33],
         [f'{h.iloc[0].x0:.4f}',f'{h.iloc[0].x1:.4f}'])
    top(c)
    for i,u0,tl,col,m in [(-1,pick(g,fraction=0),'Tapered',TAPER,'s'),(1,pick(g,fraction=1),'Constant',FIX,'o'),(0,z,'Shared',ORG,'^')]:
        x=u0.ratio.to_numpy()+i*.006
        lo=u0.loss_lower_pct.to_numpy();hi=u0.loss_upper_pct.to_numpy()
        d.errorbar(x,(lo+hi)/2,yerr=(hi-lo)/2,fmt=m,color=col,label=tl,
                     ms=4.3,mfc=WHITE,lw=1.1,capsize=3.4,elinewidth=1.)
    axes(d,XRT,'Continuous loss interval (%)',None,(-.007,.112),RAT,[0,.025,.05,.075,.1]);xtR(d)
    dash(d,.1)
    top(d,3,handlelength=1.3,columnspacing=.9)
    f.finish()

def f14():
    f=Sheet(14,h=[176,163],topspace=[35,35,25,25],left=[44,43,70,44],right=[12,12,8,12])
    a,b,c,d=f.ax
    p=f.take('@engineering','a',family=1,fraction=0,ratio=1.07)
    x=f.take('@compromise','a b c d')
    z=pick(x,ratio=1.07,fraction=0)
    pts(a,p.tip,p.root,'Catalogue',LIGHT,'o',3.35)
    counters=[('tip','Tip',SKY,'o'),('root','Support',ORG,'^'),('beam','Beam',GRN,'s'),('compromise','Balanced',VIO,'D')]
    for col,tl,co,m in counters:
        q=pick(z,criterion=col)
        pts(a,q.tip,q.root,tl,co,m,4.65,True)
    axes(a,'Peak tip gain (μm/N)','Support moment gain (m)',(115,239),(680,1235),[120,145,170,195,220],[700,800,900,1000,1100,1200])
    top(a,3,handlelength=.9,columnspacing=1.,fontsize=8.9)
    for i,(col,tl,co,m)in enumerate(counters[:3]):
        vals=z[col+'_loss_pct'].to_numpy()
        u=np.arange(4)+.24*(i-1)
        b.bar(u,vals,.215,fc=face(co,[.97,.26,.65][i]),ec=co,lw=.5,label=tl)
        hits=vals==0
        pts(b,u[hits],np.zeros(hits.sum()),'_nolegend_',co,m,3.7)
    axes(b,'Design index','Objective loss (%)',(-.47,3.47),(-.53,13),range(4),range(0,13,3),[str(int(k))for k in z.chosen])
    top(b,3,handlelength=1.2,dy=-4)
    v=pick(x,criterion='tip')
    q=v.pivot(index='fraction',columns='ratio',values='root_loss_pct')
    c.grid(False);c.tick_params(length=0)
    for j,line0 in enumerate(q.to_numpy()):
        for i,val in enumerate(line0):
            lum=.05+.95*(val/q.to_numpy().max())**.7
            bg=face('#A53E11',lum)
            c.add_patch(Rectangle((i-.49,j-.48),.98,.96,facecolor=bg,edgecolor='none'))
            label(c,i,j,'0' if val==0 else f'{val:.4f}',ink_for(bg),'center',s=9.15)
    axes(c,XRT,'',(-.5,3.5),(2.5,-.5),range(4),range(3),['0.95','1.00','1.07','1.14'],['Tapered','Midpoint','Constant'])
    for sp in c.spines.values():sp.set_visible(False)
    top(c,1,[Patch(facecolor=face(ORG,.8),label='Support loss at tip choice (%)')],dx=-15,handlelength=1.25)
    for val,tl,co,m,ls in [(0.,'Tapered',TAPER,'s','--'),(.5,'Midpoint',VIO,'D',':'),(1.,'Constant',FIX,'o','-')]:
        h=pick(x,criterion='compromise',fraction=val)
        curve(d,h.ratio,h.max_loss_pct,tl,co,ls,m,sz=4.7)
    axes(d,XRT,'Balanced worst loss (%)',None,(-.7,12),RAT,[0,2,4,6,8,10,12]);xtR(d)
    top(d,3,handlelength=1.3,columnspacing=.8)
    f.finish()




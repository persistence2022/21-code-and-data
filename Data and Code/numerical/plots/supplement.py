from style import *

def fS1():
    f=Sheet('S1',h=[174,184],left=[43,42,44,43],right=12,topspace=[23,23,26,26])
    a,b,c,d=f.ax
    p=f.take('@pareto','a b',ratio=1.07)
    r=f.take('@capacity','c d',ratio=1.07)
    for ax,x,xx in [(a,'coordinate','Device coordinate (μm/N)'),(b,'elastic','Elastic force ratio')]:
        s=pick(p,front=0);o=pick(p,front=1)
        pts(ax,s[x],s.gain,'Dominated',LIGHT,'o',4.1)
        pts(ax,o[x],o.gain,'Frontier',GRN,'s',4.,True)
        q=pick(o,id=19)
        pts(ax,q[x],q.gain,'Minimum gain',ORG,'*',8.6,True)
        axes(ax,xx,YPG,None,(118,224),None,[120,140,160,180,200,220])
        top(ax,3,columnspacing=.72,handlelength=.95)
    t=['1.00','1.025','1.05','1.10','1.20','1.50']
    for j,(ax,keyn,tl) in enumerate([(c,'feasible','Feasible designs'),(d,'loss_pct','Selection loss (%)')]):
        m=r.pivot(index='motion_factor',columns='force_factor',values=keyn).to_numpy()
        for u,row in enumerate(m):
            for v,val in enumerate(row):
                if np.isnan(val)or(j==0 and val==0):bg='#E4E8EC';co=GREY;txt='×' if j else '0'
                else:
                    q=val/(np.nanmax(m))
                    bg=face('#005988' if j==0 else '#A53E11',.055+.945*q**.7)
                    co=ink_for(bg)
                    txt=f'{int(val)}' if j==0 else ('0' if not val else f'{val:.4f}')
                ax.add_patch(Rectangle((v-.49,u-.475),.98,.95,edgecolor='none',facecolor=bg))
                label(ax,v,u,txt,co,'center',s=9.1)
        axes(ax,'Elastic force cap factor','Motion cap factor',(-.5,5.5),(-.5,5.5),np.arange(6),np.arange(6),t,t)
        ax.grid(False);ax.tick_params(length=0)
        for l in ax.spines.values():l.set_visible(False)
        top(ax,1,[Patch(facecolor=face('#005988' if j==0 else '#A53E11',.70),edgecolor='none',label=tl)],handlelength=1.15)
    f.finish()

def fS2():
    f=Sheet('S2',h=[173,173],topspace=[24,24,24,24],left=[48,43,48,45],right=11)
    a,b,c,d=f.ax
    proj=f.take('projection','a',case_id=[1,3,5],Omega=[.75,1.,1.27])
    eff=f.take('coupling_effect','b',diameter_mm=40,beta=np.sqrt(.047291655534648*.009559727689317))
    q=f.take('legacy_curves','c',case_id=1,Omega=1.27)
    s=f.take('legacy_comparison','c d',case_id=[1,3])
    for v,lab,col,ls,m in [(1,'Scaled',INK,'-','o'),(3,'Raw',ORG,'--','s'),(5,'Mass fit',VIO,'-.','D')]:
        x=pick(proj,case_id=v)
        curve(a,x.Omega,x.spring_star/1000,lab,col,ls,m,sz=4.6)
    dash(a);axes(a,XOM,'Equal-height stiffness (kN/m)',(.7,1.32),(-266,38),[.75,1,1.27],[ -250,-200,-150,-100,-50,0])
    top(a,3,columnspacing=.7,handlelength=1.52)
    for v,lab,col,ls,m in [(210,'210 GPa',INK,'-','o'),(195,'195 GPa',GRN,'--','s')]:
        x=pick(eff,E=v*1e9)
        curve(b,x.Omega,x.spring_star/1e3,lab,col,ls,m)
    dash(b)
    axes(b,XOM,'Equal-height stiffness (kN/m)',(.7,1.32),(-240,148),[.75,1,1.27],[-200,-100,0,100])
    top(b,2)
    curve(c,*window(q.omega,q.gain_low_d,6.35,8.18),'120.0699 kN s/m',SKY)
    curve(c,*window(q.omega,q.gain_high_d,6.35,8.18),'137.7600 kN s/m',ORG,'--')
    v=pick(s,case_id=1,Omega=1.27).iloc[0]
    for w in [v.cross_low,v.cross_high]:
        mark(c,w,LIGHT,':')
        pts(c,w,np.interp(w,q.omega,q.gain_low_d),'_nolegend_',INK,'D',4.7,True)
    axes(c,XFR,YGN,(6.35,8.18),(63,121),[6.4,6.8,7.2,7.6,8.0])
    top(c,2,handlelength=1.6,columnspacing=1.)
    for v,lab,col,ls,m in [(1,'Earlier coefficients',SKY,'-','o'),(3,'Matched blade',GRN,'--','s')]:
        x=pick(s,case_id=v)
        curve(d,x.Omega,100*(x.gain_high_d/x.gain_low_d-1),lab,col,ls,m)
    dash(d)
    axes(d,XOM,'Change in peak gain (%)',(.7,1.32),(-4.1,3.4),[.75,1,1.27],[-4,-2,0,2])
    top(d,2,handlelength=1.4,columnspacing=.8)
    f.finish()

def fS3():
    f=Sheet('S3',h=[170,170],left=[44,42,44,42],right=10)
    a,b,c,d=f.ax
    x=f.take('modal_basis','a',subdivision=4)
    y=f.take('@modal_peaks','b c',subdivision=4,ratio=1.07)
    z=f.take('path/rematched','d',subdivision=8,Omega=1.27)
    path_curves(a,x['mode'],x.beta_constant,x['mode'],x.beta_taper,1)
    axes(a,'Mode number','Modal cable coupling',(.63,8.37),(-.005,.332),range(1,9),[0,.08,.16,.24,.32])
    top(a,2)
    for method,ax in [(1,b),(3,c)]:
        p=pick(y,path=1,method=method);t=pick(y,path=2,method=method)
        path_curves(ax,p.modes,p.worst,t.modes,t.worst,1)
        axes(ax,'Retained modes',YPG,(.6,8.4),None,[1,2,3,5,8])
        top(ax)
        label(ax,.045,.9,'Single-blade setting' if method==1 else 'Rotor setting',GREY,s=9.,relative=True)

    for i,(flag,r,lab,col,m)in enumerate([(0,0,'Tapered',TAPER,'s'),(1,0,'Constant',FIX,'o'),(1,1,'Rematched',VIO,'D')]):
        u=pick(z,fixed=flag,rematched=r).sort_values('k_kNm')
        pts(d,np.arange(len(u))+.145*(i-1),u.peak,lab,col,m,5.35,True)
    axes(d,'Spring stiffness (kN/m)',YPG,(-.44,2.44),None,range(3),None,[f'{v:.3f}' for v in u.k_kNm])
    top(d,3,handlelength=1.,columnspacing=.8)
    f.finish()

def fS4():
    f=Sheet('S4',h=[171,176],left=[43,42,43,42],right=10)
    a,b,c,d=f.ax
    n=f.take('@new_choices','a b c d',method=['isolated','tower'])
    p=f.take('@method_choices','a b',method=['isolated','tower'])
    r=f.take('rotors','c d')
    for ax,group,mw,label0,xlim,xt in [(a,p,5,'Original speeds',(.94,1.15),RAT),
       (b,pick(n,MW=5),5,'Added speeds',(1.006,1.134),[1.015,1.045,1.085,1.125]),
       (c,pick(n,MW=10),10,'Scaled device',(.94,1.15),RAT)]:
        t=pick(group,method='isolated');x=pick(group,method='tower')
        curve(ax,t.ratio,t.loss_pct,'Single blade',SOUTH,'--','s')
        pts(ax,x.ratio,x.loss_pct,'Three channels',TOWER,'o',3.45,True)
        hi=t.loss_pct.max()
        axes(ax,XRT,YLS,xlim,(-.08*hi,hi*1.18),xt)
        if ax!=b:xtR(ax)
        top(ax,2)
        label(ax,.045,.91,str(mw)+' MW',INK,relative=True,s=9.)
        label(ax,.045,.80,label0,GREY,relative=True,s=8.9)
    for mw,cl,m,ls,lab in [(5,SKY,'o','-','5 MW'),(10,ORG,'^','--','10 MW')]:
        x=pick(n,MW=mw,method='tower')
        curve(d,x.ratio,x.signed_gain_error_pct,lab,cl,ls,m)
    axes(d,XRT,'Peak prediction error (%)',(.936,1.155),None)
    xtR(d);top(d)
    f.finish()

def fS5():
    f=Sheet('S5',rows=3,h=[163,163,163],left=[46,45,46,45,46,45],right=12)
    a,b,c,d,e,g=f.ax
    p=f.take('gravity_bounds','a b c d')
    comp=f.take('harmonic_parts','e f')
    key=['ratio','k','d','Omega','sector']
    assert len(p)==108 and len(comp)==90 and not comp.duplicated(key).any()
    obs=p.drop_duplicates(key).merge(comp,on=key,how='inner',validate='one_to_one')
    assert len(obs)==90
    assert np.max(abs(obs.full_x/obs.full_y-1.))<5.e-10
    assert np.max(abs(obs.no_gravity_x/obs.no_gravity_y-1.))<5.e-10
    assert np.max(abs(comp.total_change_sq-comp.odd_sq-comp.even_change_sq-comp.frequency_shift_sq))<3.e-12

    for j,lab,col,m in [(0,'Collective',C0,'o'),(1,'Lower',C1,'s'),(-1,'Upper',C2,'^')]:
        q=pick(p,sector=j)
        pts(a,q.first_odd*100,q.odd_fraction*100,lab,col,m,3.9)
        pts(b,q.odd_fraction*100,100*q.max_relative_change,lab,col,m,3.9)
        pts(c,q.no_gravity,100*(q.full/q.no_gravity-1),lab,col,m,3.9)
        v=q.sort_values('full')
        xx=100*(v.full/v.no_gravity-1).values
        yy=100*(v.upper/v.no_gravity-1).values
        pts(d,xx,yy,lab,col,m,3.9)
        u=pick(comp,sector=j)
        pts(e,1.e6*u.odd_sq,-1.e6*u.even_change_sq,lab,col,m,3.9)
        pts(g,u.change_pct,1.e4*(u.fine_change_pct-u.change_pct),lab,col,m,3.9)
    e.plot([160.,930.],[160.,930.],c=LIGHT,ls='--',lw=.8,zorder=1)
    dash(g,0)
    axes(e,'Odd gain (ppm)','Even loss (ppm)',(160,930),(140,1300),[200,400,600,800],[200,400,600,800,1000,1200])
    axes(g,'Change in peak gain (%)','Grid correction (ppm)',(-.0275,-.001),(-2.5,2.5),[-.025,-.020,-.015,-.010,-.005],[-2,-1,0,1,2])
    a.plot([2.65,3.93],[2.65,3.93],c=LIGHT,ls='--',lw=.8,zorder=1)
    axes(a,'First odd response (%)','Odd response share (%)',(2.65,3.93),(2.65,3.93),[2.8,3.1,3.4,3.7],[2.8,3.1,3.4,3.7])
    axes(b,'Odd response share (%)','Largest local change (%)',(2.65,3.93),None,[2.8,3.1,3.4,3.7])
    axes(c,'Peak without gravity (μm/N)','Change in peak gain (%)',None,(-.0275,-.001),None,[-.025,-.020,-.015,-.010,-.005])
    axes(d,'Change in peak gain (%)','Peak upper bound shift (%)',None,None)
    for ax in f.ax:top(ax,3,columnspacing=.9,handlelength=1.1)
    f.finish()

def fS6():
    f=Sheet('S6',h=[174,174],left=[43,43,43,43],right=11,topspace=[24,24,27,27])
    a,b,c,d=f.ax
    q=f.take('@mistuned_gains','a b')
    y=f.take('@mistuned_choices','c d')
    for flag,lab,co,m,ls in [(1,'Zero mean',P1,'o','-'),(2,'One blade',P2,'^','--')]:
        z=pick(q,pattern=flag)
        for ax,keyn in [(a,'diag_low_pct'),(b,'bound_high_pct')]:
            T=z.groupby('ratio')[keyn].agg(['min','median','max']).reset_index()
            xv=T.ratio+(flag*2-3)*.0022
            ax.vlines(xv,T['min'],T['max'],color=co,lw=1.05)
            for x,l,h in zip(xv,T['min'],T['max']):
                ax.hlines([l,h],x-.0014,x+.0014,color=co,lw=1.)
            curve(ax,xv,T['median'],lab,co,ls,m)
        for ax,lab0,tag in [(c,'Symmetric','symmetric'),(d,'Mean shift','uniform')]:
            g=pick(y,pattern=flag,method=tag)
            i=np.arange(len(g))+.165*(flag*2-3)
            ax.bar(i,g.loss_pct,.3,color=face(co,.94 if flag==1 else .29),edgecolor=co,lw=.7,label=lab)
            if (g.loss_pct==0).any():
                j=(g.loss_pct==0).to_numpy()
                pts(ax,i[j],np.zeros(sum(j)),'_nolegend_',co,m,4.)
    axes(a,XRT,'Diagonal underestimate (%)')
    axes(b,XRT,'Row bound excess (%)')
    for ax in [a,b]:xtR(ax);top(ax)
    for ax,t in [(c,'Symmetric selection'),(d,'Mean-shift selection')]:
        axes(ax,XRT,YLS,(-.49,3.49),(-.23,5.72),range(4),[0,1,2,3,4,5],['0.95','1.00','1.07','1.14'])
        label(ax,.04,.925,t,GREY,relative=True,s=9.25)
        top(ax,handlelength=1.25)
    f.finish()

def fS7():
    f=Sheet('S7',h=[178,171],left=[45,48,45,48],right=11,topspace=[34,34,24,24])
    a,b,c,d=f.ax
    h=f.take('finite_element','a b')
    j=f.take('@flexibility','c')
    t=f.take('gravity_beam','d',step=.005,N=4)
    styles=[(1,0,'5 MW, rest',face(SKY,.74),'D','-.'),(1,1.27,'5 MW, rotating',SKY,'o','-'),(8,0,'10 MW, rest',face(ORG,.74),'s',':'),(8,9.6*np.pi/30,'10 MW, rotating',ORG,'^','--')]
    for tag,om,lab,col,m,ls in styles:
        p=pick(h,case_id=tag,Omega=om)
        y=abs(p.FE_Hz/p.FE_Hz.iloc[-1]-1)*100
        dx=1. if om>0 else -1.
        curve(a,p.subdivision[:-1]+dx*.055,y[:-1],lab,col,ls,m,sz=4.)
        curve(b,p.subdivision+dx*.15,p.difference_pct,lab,col,ls,m,sz=4.)
    tens(a)
    axes(a,'Elements per interval','Frequency difference (%)',(.81,4.2),None,[1,2,4])
    axes(b,'Elements per interval','Rayleigh frequency excess (%)',(.55,8.45),(.45,1.11),[1,2,4,8])
    for ax in [a,b]:top(ax,2,handlelength=1.4,fontsize=8.75,columnspacing=1.)
    for path,tl,cl,m,ls in [(1,'Constant',FIX,'o','-'),(2,'Tapered',TAPER,'s','--')]:
        p=pick(j,path=path)
        curve(c,p.subdivision,abs(p.static_error_pct),tl,cl,ls,m)
        x=pick(t,path=path).pivot(index=['ratio','id','Omega'],columns='subdivision',values='worst')
        v=abs(x[4]/x[8]-1).values*100
        assert len(v)==768 and np.all(v>0)
        v=np.sort(v)
        curve(d,v,np.arange(1,len(v)+1)/len(v)*100,tl,cl,ls,m,80,sz=3.8,drawstyle='steps-post')
    tens(c);tens(d,'x',2)
    axes(c,'Elements per interval','Static flexibility error (%)',(1.63,8.37),None,[2,4,8])
    axes(d,'Peak difference (%)','Cases at or below (%)',None,(-4,105),None,[0,25,50,75,100])
    top(c);top(d)
    f.finish()

def fS8():
    f=Sheet('S8',h=[176,174],left=[43,43,43,46],right=12)
    a,b,c,d=f.ax
    x=f.take('cycle_checks','a b')
    y=f.take('mixed_time','a b')
    z=f.take('floquet','c d',cols='model ratio id Omega rho256 rho512 abs_change')
    u=f.take('more_stability','c d',cols='family MW ratio id Omega rho256 rho512 abs_change')
    for t,lab,col,m,cc in [(x,'Symmetric',SKY,'o','cycle_residual'),(y,'Mistuned',VIO,'^','closure')]:
        pts(a,t.omega,t.time_error,lab,col,m,4)
        pts(b,t.condition,t[cc]*1e16,lab,col,m,4)
    tens(a)
    axes(a,XFR,'Relative gain error',(6.43,7.60),(1.4e-13,1.88e-11),[6.5,6.75,7,7.25,7.5])
    axes(b,'Closure matrix condition number','Closure error (× 10⁻¹⁶)')
    b.set_yticks(np.arange(0,5))
    b.set_ylim(0,4.79)
    for t,lab,col,m,ls in [(pd.concat([z,u[u.MW==5]],ignore_index=True),'5 MW',SKY,'o','-'),(u[u.MW==10],'10 MW',ORG,'^','--')]:
        v=t.groupby('Omega').agg(radius=('rho512','max'),delta=('abs_change','max')).reset_index()
        for ax,field in [(c,'radius'),(d,'delta')]:
            curve(ax,v.Omega,v[field],lab,col,ls,m,6 if lab=='5 MW' else 1,sz=4.3)
    axes(c,XOM,'Largest multiplier modulus',(.59,1.31),(.70,1.025),[.6,.75,.9,1.05,1.2],[.7,.8,.9,1.])
    dash(c,1.,GREY)
    tens(d)
    axes(d,XOM,'Largest change in modulus',(.59,1.31),None,[.6,.75,.9,1.05,1.2])
    for ax in [a,b,c,d]:top(ax,2)
    f.finish()

def fS9():
    f=Sheet('S9',h=[182,171],left=[46,45,46,45],right=11,topspace=[33,33,25,25])
    a,b,c,d=f.ax
    q=f.take('ports_grid','a b',subdivision=4,step=.005,path=[1,2],cols='path ratio Omega id model worst')
    y=f.take('@beam_decisions','c d',method=['first','eight','moment','static','mesh_single'])
    for path,ax in [(1,a),(2,b)]:
        p=pick(q,path=path).pivot(index=['ratio','Omega','id'],columns='model',values='worst')
        for mod,tl,col,m,ls in [(1,'One mode',FIRST,'s','--'),(2,'Eight modes',EIGHT,'^','-.'),(3,'Static matrix',STAT,'D',':'),(4,'First moment',MOM,'o','-')]:
            yy=np.sort(100*abs(p[mod]/p[5]-1))
            curve(ax,yy,100*np.arange(1,len(p)+1)/len(p),tl,col,ls,m,(mod*18,100),sz=3.55,drawstyle='steps-post')
        tens(ax,'x',1 if path==1 else 2)
        axes(ax,'Absolute peak error (%)','Cases at or below (%)',(.0025,270) if path==1 else (2.e-6,6),(-3,105),None,[0,25,50,75,100])
        top(ax,2)
        label(ax,.516 if path==1 else .043,.90,'Constant offset' if path==1 else 'Tapered offset',FIX if path==1 else TAPER,relative=True,s=9)
    for path,ax in [(1,c),(2,d)]:
        for j,(tag,tl,col,m,ls)in enumerate([('first','One mode',FIRST,'s','--'),('eight','Eight',EIGHT,'^','-.'),('mesh_single','Isolated',MESH,'o','-')]):
            v=pick(y,path=path,method=tag)
            xx=np.arange(4)+(j-1)*.245
            ax.bar(xx,v.loss_pct,width=.213,facecolor=face(col,[.78,.25,1.][j]),edgecolor=col,lw=.56,label=tl)
            mask=(v.loss_pct==0).values
            pts(ax,xx[mask],np.zeros(mask.sum()),'_nolegend_',col,m,3.8)
        lim=pick(y,path=path).loss_pct.max()
        axes(ax,XRT,YLS,(-.47,3.47),(-.048*lim,lim*1.24),range(4),None,['0.95','1.00','1.07','1.14'])
        label(ax,.045,.92,'Constant offset' if path==1 else 'Tapered offset',FIX if path==1 else TAPER,relative=True,s=9.)
        top(ax,3,handlelength=1.2)
    f.finish()

def fS10():
    f=Sheet('S10',h=[173,176],left=[44,44,44,44],right=10,topspace=[24,24,24,24])
    a,b,c,d=f.ax
    q=f.take('@variant_choices','a b')
    s=f.take('@device_peaks','c d',method=[1,3])
    for ax,groups in [(a,[(3,'Raw mass',ORG,'s','--'),(6,'Rotated stiffness',VIO,'D','-')]),(b,[(12,'Earlier blade',SKY,'o','-'),(13,'Matched frequency',GRN,'s','--')])]:
        for tag,lab,col,m,ls in groups:
            z=pick(q,case_id=tag)
            curve(ax,z.ratio,z.loss_on_baseline_pct,lab,col,ls,m)
        axes(ax,XRT,YLS);xtR(ax);top(ax,handlelength=1.55,columnspacing=.88)
    for ax,tag,tl in [(c,2,'Device coordinate (μm/N)'),(d,3,'Elastic force ratio')]:
        for lab,i,col,m,ls in [('Single blade',1,SOUTH,'s','--'),('Periodic rotor',3,PER,'o','-')]:
            p=pick(s,method=i,response=tag)
            curve(ax,p.ratio,p.peak,lab,col,ls,m,sz=4.6)
        axes(ax,XRT,tl);xtR(ax);top(ax)
    f.finish()

def fS11():
    f=Sheet('S11',h=[175,173],left=[45,45,45,45],right=11)
    a,b,c,d=f.ax
    u=f.take('@beam_grid_bounds','a b c',method=[4,5,7])
    z=f.take('@beam_design_bounds','d',cols='fraction ratio all_boxes')
    for i,ax in enumerate((a,b)):
        for m,tag,col,mark0 in [(4,'Static',STAT,'D'),(5,'Moment',MOM,'o'),(7,'Full beam',MESH,'s')]:
            q=pick(u,method=m,fraction=i)
            x=np.arange(4)+[0,-.22,0,.22][[0,4,5,7].index(m)]
            lo=q.loss_lower_pct.to_numpy();hi=q.loss_upper_pct.to_numpy()

            ax.errorbar(x,(lo+hi)*.5,yerr=.5*(hi-lo),fmt=mark0,color=col,label=tag,
                        mfc=WHITE,ms=3.7,mew=.94,lw=1.0,capsize=3.0,elinewidth=.95)
        axes(ax,XRT,'Loss interval (%)',(-.53,3.53),(-.006,.122)if i==0 else(-.03,.58),range(4),None,['0.95','1.00','1.07','1.14'])
        label(ax,.042,.92,'Tapered offset' if i==0 else 'Constant offset',TAPER if i==0 else FIX,relative=True,s=9.15)
        dash(ax,.1);top(ax,3,columnspacing=.9,handlelength=1.)
    v=f.take('@wide_decisions','c',method=5)
    for i,tag,col,mark0 in [(0,'Tapered',TAPER,'s'),(1,'Constant',FIX,'o')]:
        q=pick(u,method=5,fraction=i)
        p=pick(v,fraction=i)
        x=p.loss_pct.to_numpy()
        c.vlines(x,q.loss_lower_pct,q.loss_upper_pct,colors=col,lw=.9)
        pts(c,x,q.loss_upper_pct,tag,col,mark0,4.42)
    c.plot([0,.030],[0,.030],c=LIGHT,lw=.85,ls='--')
    axes(c,'Seven-candidate loss (%)','Design box upper loss (%)',(-.0018,.030),(-.004,.104),[0,.01,.02,.03],[0,.02,.04,.06,.08,.1])
    top(c)
    for p,tag,col,m,ls in [(0,'Tapered',TAPER,'s','--'),(1,'Constant',FIX,'o','-')]:
        q=pick(z,fraction=p)
        curve(d,q.ratio,q.all_boxes,tag,col,ls,m)
    p=pick(z,fraction=-1)
    pts(d,p.ratio+.006,p.all_boxes,'Shared',ORG,'^',5.7,True)
    axes(d,XRT,'Rectangles examined',None,(-330,9410),None,[0,2000,4000,6000,8000])
    xtR(d);top(d,3,handlelength=1.4,columnspacing=.85)
    f.finish()

def fS12():
    f=Sheet('S12',h=[179,175],left=[45,43,45,43],right=12,topspace=[34,24,24,24])
    a,b,c,d=f.ax
    t=f.take('@mbc_orders','a c',cols='family path ratio method Omega mode retained enriched gain_error rho256 rho_change')
    p=f.take('@ritz_sensitivity','b')
    r=f.take('@ritz_refinement','c d')
    g=f.take('@mbc_refinement','d')
    for order,tag,col,ls,m in [(1,'1 mode',FIRST,'--','s'),(4,'4 modes',VIO,':','D'),(8,'8 modes',GOLD,'-.','^'),(12,'12 modes',GRN,'-','o')]:
        q=pick(t,retained=order)
        x=np.sort(q.gain_error*100)
        curve(a,x,100*(1+np.arange(len(x)))/len(x),tag,col,ls,m,(int(order%10),12),sz=3.6,drawstyle='steps-post')
    tens(a,'x',1)
    axes(a,'Absolute gain error (%)','Cases at or below (%)',None,(-4,105),None,[0,25,50,75,100])
    top(a,2,columnspacing=1.2)
    for ix,(k,lab,col,m)in enumerate([('mass_error_pct','Approximation',MOM,'o'),('damping_pct','Damping change',VIO,'^')]):
        y=np.sort(abs(p[k].to_numpy()))
        curve(b,y,100*(1+np.arange(len(y)))/len(y),lab,col,'-' if ix==0 else '--',m,(1+ix*4,10),sz=3.85,drawstyle='steps-post')
    tens(b,'x',1)
    axes(b,'Absolute peak change (%)','Cases at or below (%)',None,(-4,105),None,[0,25,50,75,100])
    top(b,2,columnspacing=.85,handlelength=1.5)
    for n,lab,col,m,ls in [(1,'1 mode',FIRST,'s','--'),(12,'12 modes',MOM,'o','-')]:
        x=pick(t,retained=n).groupby('Omega').rho256.agg(['min','max','median']).reset_index()
        v=x.Omega+(1 if n==1 else -1)*.012
        c.vlines(v,x['min'],x['max'],color=col,lw=.97)
        for j,lo,hi in zip(v,x['min'],x['max']):c.hlines([lo,hi],j-.007,j+.007,color=col,lw=.85)
        curve(c,v,x['median'],lab,col,ls,m)
    axes(c,XOM,'Multiplier modulus',(.68,1.34),(.80,1.025),[.75,1.,1.27],[.8,.85,.9,.95,1])
    dash(c,1);top(c)
    for label0,cl,m,ls in [('Midpoint',VIO,'D',':'),('Chord',INK,'o','-')]:
        val=.5 if label0=='Midpoint' else -1
        z=pick(g,path=val)
        q=pick(r,path=val,retained_final=48)
        u=z.groupby('retained').modal_change.max()
        v=[np.max(q.first_delta),*u.to_list()]
        curve(d,[12,*u.index],v,label0,cl,ls,m)
    tens(d,'y',2);dash(d,.0005)
    axes(d,'Retained modes','Largest change in modulus',(10,50),(4e-13,.16),[12,16,24,32,48])
    top(d)
    f.finish()


def fS13():
    f=Sheet('S13',h=[184,165],left=[45,47,77,77],right=[11,12,6,6],topspace=[24,35,25,25])
    a,b,c,d=f.ax
    t=f.take('@flexibility','a',subdivision=8,cols='path arm beta loading')
    y=f.take('@second_flexibility','a',subdivision=8)
    g=f.take('@second_errors','b',model=[1,2,3,4])
    z=f.take('@second_decisions','c d')
    for path,tl,col,ma,sy in [(1,'Constant',FIX,'o',-1),(2,'Tapered',TAPER,'s',1)]:
        heights=[x[x.path==path].loading.iloc[0] for x in [t,y]]
        x=np.array([0,1])+sy*.185
        a.bar(x,heights,width=.33,facecolor=face(col,.94 if path==1 else .29),edgecolor=col,lw=.59,label=tl)
        for xx,h in zip(x,heights):label(a,xx,h+.036,f'{h:.4f}',col,'center',s=9)
        xx=np.arange(4)+sy*.127
        p=pick(g,path=path)
        b.vlines(xx,p.median_abs_pct,p.max_abs_pct,color=col,lw=1.12)
        pts(b,xx,p.median_abs_pct,tl,col,ma,4.65,False)
        pts(b,xx,p.max_abs_pct,'_nolegend_',col,ma,4.65,True)
    axes(a,'Reference rotor','Scaled residual flexibility',(-.55,1.55),(0,.66),[0,1],[0,.15,.3,.45,.6],['5 MW','10 MW'])
    tens(b)
    axes(b,'Response model','Absolute peak error (%)',(-.52,3.52),(.013,95),range(4),None,['1 mode','8 modes','Static','Moment'])
    dash(b,.1)
    top(a);top(b,2,[key('Constant',FIX,'none','o'),key('Tapered',TAPER,'none','s'),
           key('Median',GREY,'none','o'),key('Maximum',GREY,'none','o',True)],handlelength=.98)
    names=['1 mode, isolated','1 mode, rotor','8 modes, rotor','Static matrix','First moment','Beam, isolated','Beam, rotor']
    methods=['first_single','first','eight','static','moment','mesh_single','mesh']
    for i,ax in enumerate([c,d],1):
        q=pick(z,path=i).pivot(index='method',columns='ratio',values='loss_pct').loc[methods,:]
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

def fS14():
    f=Sheet('S14',h=[173,173],topspace=25,left=[45,45,45,45],right=13)
    a,b,c,d=f.ax
    data=f.take('@engineering','a b c d',family=2,id=[7,9],ratio=1.07)
    for ax,col,title in [(a,'root','Support moment gain (m)'),(b,'beam','Beam moment gain (m)'),
                         (c,'device','Device coordinate (μm/N)'),(d,'elastic','Elastic force ratio')]:
        for idx,tl,cl,sy,ls in [(7,'Path specific',MESH,'o','-'),(9,'Shared',ORG,'^','--')]:
            z=pick(data,id=idx).sort_values('fraction')
            assert len(z)==21
            curve(ax,z.fraction,z[col],tl,cl,ls,sy,2,sz=4.)
        axes(ax,XMX,title,(-.025,1.025),None,np.linspace(0,1,6))
        top(ax,2)
    for ax in [a,b]:
        ax.set_ylim(690,1420);ax.set_yticks(np.arange(750,1400,150))
    c.set_ylim(10.67,14.27);c.set_yticks([11,12,13,14])
    d.set_ylim(41.8,54.0);d.set_yticks(np.arange(42,53,2))
    f.finish()

def fS15():
    f=Sheet('S15',h=[172,195],left=[45,43,77,77],right=[13,12,6,6],topspace=[34,34,25,25])
    a,b,c,d=f.ax
    z=f.take('@second_wide','a b c d')
    for ax,col,title,lim in [(a,'k_kNm',YSK,(-102,1990)),(b,'d_kNsm',YDC,(92,247))]:
        for path,name,cl,sy,ls in [(1,'Constant',FIX,'o','-'),(2,'Tapered',TAPER,'s','--')]:
            for idx,tag,m in [(7,'wide',sy),(0,'library','D' if path==1 else '^')]:
                y=pick(z,path=path,method=idx)
                curve(ax,y.ratio,y[col],name+', '+tag,cl,ls if idx==7 else ':',m,sz=4.2,filled=(idx==7),lw=1.28 if idx==7 else 1.05)
        axes(ax,XRT,title,None,lim)
        xtR(ax);top(ax,2,columnspacing=.85,handlelength=1.2,fontsize=8.8)
    a.set_yticks([0,450,900,1350,1800])
    names=['Library','1 mode, isolated','1 mode, rotor','Cable only','Static matrix','First moment','Beam, isolated','Beam, rotor']
    for i,ax in enumerate([c,d],1):
        q=pick(z,path=i).pivot(index='method',columns='ratio',values='loss_pct')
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
        axes(ax,XRT,'',(-.5,3.5),(7.5,-.5),range(4),range(8),['0.95','1.00','1.07','1.14'],names)
        for spine in ax.spines.values():spine.set_visible(False)
        top(ax,1,[key('Constant offset, loss (%)',FIX,'-','o',True) if i==1 else key('Tapered offset, loss (%)',TAPER,'--','s',True)],dx=-10)
    f.finish()

def fS16():
    f=Sheet('S16',h=[171,175],left=[45,45,45,45],right=[11,11,11,11],topspace=25)
    a,b,c,d=f.ax
    g=f.take('@design_ranges','a b c d')
    for ax,fr,yp,yl,ylimit,yt in [
        (a,1,'range','Stiffness range loss (%)',(-5,107),[0,20,40,60,80,100]),
        (b,1,'spacing','Discrete spacing loss (%)',(-.045,1.0),np.arange(0,1.01,.2)),
        (c,0,'spacing','Discrete spacing loss (%)',(-.045,1.0),np.arange(0,1.01,.2)),
        (d,None,'moment_loss','First moment loss (%)',(-.005,.061),[0,.015,.03,.045,.06])]:
        for j in range(2):
            if fr is not None:
                name,col,sy,ls=[('5 MW',SKY,'o','-'),('10 MW',ORG,'^','--')][j]
                v=pick(g,fraction=fr,MW=5+5*j).sort_values('ratio')
            else:
                name,col,sy,ls=[('Constant',FIX,'o','-'),('Tapered',TAPER,'s','--')][j]
                v=pick(g,fraction=1-j,MW=10).sort_values('ratio')
            x=v.ratio.to_numpy()+.0035*(2*j-1)
            lo=v[yp+'_low'].to_numpy();hi=v[yp+'_high'].to_numpy()
            ax.errorbar(x,(lo+hi)/2,yerr=(hi-lo)/2,color=col,fmt=sy,ls=ls,
                        lw=1.16,ms=4.4,label=name,mfc=WHITE,elinewidth=1.,capsize=2.7)
        axes(ax,XRT,yl,None,ylimit,RAT,yt)
        xtR(ax);top(ax,2,columnspacing=1.35,handlelength=1.7)
    label(a,.047,.88,'Constant offset',FIX,relative=True,s=9.25)
    label(b,.953,.88,'Constant offset',FIX,'right',relative=True,s=9.25)
    label(c,.047,.88,'Tapered offset',TAPER,relative=True,s=9.25)
    label(d,.047,.88,'10 MW',INK,relative=True,s=9.25)
    f.finish()


def fS17():
    f=Sheet('S17',h=[171,171],topspace=25,left=[44,40,44,40],right=10)
    q=f.take('@port_pairs','a b c d',new=[2,12],kind=[0,1])
    for ax,(m,ref,kind,lim,ticks) in zip(f.ax,[
        (2,1,0,(-3.9,.45),[-3,-2,-1,0]),(2,1,1,(-3.8,59),[0,10,20,30,40,50]),
        (12,3,0,(-.44,6.45),[0,1,2,3,4,5,6]),(12,3,1,(-1.2,18.2),[0,4,8,12,16])]):
        for mw,col,sym,ls in [(5,SKY,'o','-'),(10,ORG,'^','--')]:
            v=pick(q,new=m,baseline=ref,kind=kind,MW=mw).sort_values('ratio')
            assert len(v)==4
            x=v.ratio.to_numpy()+(.003 if mw==10 else -.003);lo=v.saving_min_pct.to_numpy();hi=v.saving_max_pct.to_numpy()
            ax.errorbar(x,(lo+hi)/2,yerr=(hi-lo)/2,fmt=sym,ls=ls,lw=1.18,capsize=2.1,mfc=WHITE,
                        color=col,label=str(mw)+' MW',ms=4.7,elinewidth=.85)
        dash(ax,0,INK)
        axes(ax,XRT,'Cable term, gain drop (%)' if m==2 else 'Cross term, gain drop (%)',None,lim,RAT,ticks)
        xtR(ax);top(ax,2,handlelength=1.9,columnspacing=1.35)
    a,b,c,d=f.ax
    label(a,.055,.16,'Tapered offset',TAPER,relative=True)
    label(b,.945,.185,'Constant offset',FIX,'right',relative=True)
    label(c,.055,.87,'Tapered offset',TAPER,relative=True)
    label(d,.945,.20,'Constant offset',FIX,'right',relative=True)
    f.finish()

def fS18():
    f=Sheet('S18',h=[196,192],left=[71,70,80,70],right=[15,12,11,12],topspace=[26,26,27,27],bottom=35)
    a,b,c,d=f.ax
    v=f.take('@port_summary','a b').set_index('model')
    h=f.take('@port_thresholds','c')
    r=f.take('@port_results','d',kind=[2,3],model=[6,7,8,9,10,11])
    static=[1,2,3,12,4,5]
    dyn=[6,7,8,9,10,11]
    names=['One mode','Cable only','Diagonal','Cross term','Pair only','Full static']
    main=['Pair slope','First moment','Local value','Local slope','Ritz basis','Full spatial']
    for ax in (a,b,c,d):
        ax.grid(visible=False,axis='y');ax.grid(visible=True,axis='x')
    def whisk(ax,x,y,lo,hi,co,sy,sz=4.8,filled=False):
        ax.errorbar(x,y,xerr=np.array([[max(0,x-lo)],[max(0,hi-x)]]),fmt=sy,color=co,ls='none',capsize=3.2,
                    mfc=co if filled else WHITE,ms=sz,mew=1.0,elinewidth=1.,zorder=4)
    for ax,codes,nms in [(a,static,names),(b,dyn,main)]:
        for j,i in enumerate(codes):
            t=v.loc[i];hi=t.max_upper;lo=t.max_lower
            co,sy=(GRN,'o')if hi<=.1 else (ORG,'s')
            whisk(ax,.5*(lo+hi),j,lo,hi,co,sy,5.,True)
            if ax is a:
                label(a,hi*1.48 if hi<65 else lo/1.47,j,f'{int(t.within)}/18',INK,
                      'left' if hi<65 else 'right',s=8.9)
        if ax is a:
            top(a,1,[key('Worst loss and count within 0.1%',ORG,'none','s',True)],dx=-21,handlelength=.95)
        else:
            top(b,2,[key('All within',GRN,'none','o',True),key('Some above',ORG,'none','s',True)],dx=-20,handlelength=1.0,columnspacing=1.15)
        axes(ax,'Maximum selection loss (%)','',None,(5.57,-.57),None,np.arange(6),None,nms)
        mark(ax,.1,INK)
    a.set_xscale('log');a.set_xlim(.065,260)
    a.set_xticks([.1,1,10,100],labels=['0.1','1','10','100'])
    a.minorticks_off()
    b.set_xlim(.052,.135);b.set_xticks([.06,.08,.10,.12],labels=['0.06','0.08','0.10','0.12'])
    hh=h.set_index('model').loc[[5,4,12]]
    for j,t in enumerate(hh.itertuples()):
        for dy,z1,z2,co,sy in [(-.135,t.loss_low,t.loss_high,GREY,'s'),(.135,t.lower_pct,t.upper_pct,SKY,'o')]:
            whisk(c,.5*(z1+z2),j+dy,z1,z2,co,sy,4.6,dy>0)
    axes(c,YLS,'',(.0932,.1068),(2.5,-.5),[.095,.1,.105],range(3),['0.095','0.100','0.105'],
         ['Static  0.95','Pair  1.14','Cross  1.14'])
    mark(c,.1,INK)
    top(c,2,[key('Initial',GREY,'none','s'),key('Refined',SKY,'none','o',True)],dx=-17,handlelength=1.1)
    for j,i in enumerate(dyn):
        for kind,dy,co,sy in [(2,-.15,VIO,'D'),(3,.15,INK,'^')]:
            t=pick(r,kind=kind,model=i).iloc[0]
            whisk(d,.5*(t.lower_pct+t.upper_pct),j+dy,t.lower_pct,t.upper_pct,co,sy,4.1,kind==3)
    axes(d,YLS,'',(-.002,.0415),(5.57,-.57),[0,.01,.02,.03,.04],np.arange(6),
         ['0','0.01','0.02','0.03','0.04'],main)
    top(d,2,[key('Late taper',VIO,'none','D'),key('Chord',INK,'none','^',True)],dx=-17,handlelength=1.)
    f.finish()

def fS19():
    f=Sheet('S19',h=[173,185],topspace=[25,25,27,27],left=[43,43,45,43],right=[13,12,12,12],bottom=[33,33,34,34])
    a,b,c,d=f.ax
    g=f.take('@compatibility_curves','a b c',model=2,sector=1,kind=0,ratio=1.07)
    bnd=f.take('@screen_tasks','d')
    for ax,mw,hi,yt,xt,co,sy,ls in [(a,5,7.4,[0,2,4,6],[5,6,7,8,9],SKY,'o','-'),(b,10,11.9,[0,3,6,9],[4.5,5.5,6.5,7.5],ORG,'^','--')]:
        v=pick(g,MW=mw).sort_values('omega')
        assert len(v)==401
        x=v.omega.to_numpy()
        curve(ax,x,v.one_error,'One mode',FIRST,'-','s',(10,50),sz=3.9)
        curve(ax,x,v.static_error,'Cable only',SCALAR,'--','D',(35,50),sz=3.8)
        axes(ax,XFR,'Complex error (μm/N)',(x[0]-.05,x[-1]+.05),(-.18,hi),xt,yt)
        top(ax,2,columnspacing=1.55,handlelength=2.35)
        label(ax,.043,.89,str(mw)+' MW',co,relative=True)
        curve(c,x,v.factor,str(mw)+' MW',co,ls,sy,(13 if mw==5 else 38,50),sz=4.)
    tens(c)
    axes(c,XFR,'Error amplification',(4.32,9.15),(.66,390),[4.5,5.5,6.5,7.5,8.5],[1,10,100],None,['1','10','100'])
    c.minorticks_off();dash(c,1,INK);top(c,2)
    for method,col,sym,ls,nm in [(7,MOM,'o','-','First moment'),(9,VIO,'D','--','Local slope')]:
        z=pick(bnd,expansion=method).sort_values('max_regret_pct')
        xx=z.max_regret_pct.to_numpy()
        assert len(xx)==18
        xx=np.r_[1.05e-5,xx,.42]
        yy=np.r_[0,np.arange(1,19),18]
        d.step(xx,yy,where='post',lw=CURVE,ls=ls,color=col)
        pts(d,xx[1:-1],yy[1:-1],nm,col,sym,sz=3.6)
    tens(d,'x')
    axes(d,'Allowed grid loss (%)','Cases within bound',(1.05e-5,.42),(-.65,19),None,[0,3,6,9,12,15,18])
    top(d,2,[key('First moment',MOM,'-','o'),key('Local slope',VIO,'--','D')],handlelength=1.9)
    f.finish()

def fS20():
    f=Sheet('S20',h=[197,188],topspace=[20,36,24,36],left=[72,74,74,46],right=12,bottom=[34,34,34,34])
    a,b,c,d=f.ax
    r=f.take('@screen_verdict','a b c d')
    q=f.take('@screen_tasks','c',expansion=[7,9])
    for ax in [a,b,c]:
        ax.grid(visible=False,axis='y');ax.grid(visible=True,axis='x')
    nn=[]
    for j,nm in enumerate(['proxy','fine','off','on','guard']):
        v=r[nm+'_keep']
        assert 0 not in set(v)
        z=int(sum(v<0));nn.append(z)
        col=INK if j==4 else ORG
        a.plot([0,z],[j,j],lw=2.1,color=col)
        pts(a,[z],[j],None,col,'D'if j==4 else 'o',sz=5.1,filled=True)
        label(a,z+.43,j,str(z),col)
    axes(a,'Cases losing the best setting','',(-.52,10.6),(4.55,-.55),[0,2,4,6,8,10],np.arange(5),None,
         ['Original grid','Finer mesh','Full band','With gravity','Rechecked'])
    bad=r[r.on_keep<0].sort_values(['MW','kind','ratio'])
    yy=[]
    for j,v in enumerate(bad.itertuples()):
        lab='C' if v.kind else 'T'
        yy.append('%d %s  %.2f'%(v.MW,lab,v.ratio))
        co=SKY if v.MW==5 else ORG
        lo=v.on_loss_lo;hi=v.on_loss_hi
        b.errorbar(.5*(lo+hi),j,xerr=.5*(hi-lo),capsize=2.4,fmt='o' if v.kind==0 else 's',color=co,
                   ms=3.9,elinewidth=1.1,mfc=co if v.kind else WHITE)
    tens(b,'x')
    axes(b,'Loss after transfer (%)','',(6e-7,.036),(8.68,-.68),None,np.arange(len(yy)),None,yy)
    top(b,2,[key('5 MW',SKY,'none','o'),key('10 MW',ORG,'none','o'),key('Tapered',INK,'none','o'),key('Constant',INK,'none','s',True)],dx=-15,handlelength=1.0)
    nz=[int(pick(q,expansion=m).eliminated_unique.sum())for m in (7,9)]+[int(r.removed.sum())]
    total=int(r.unique.sum())
    for j,n in enumerate(nz):
        c.barh(j,n,height=.49,color=INK,zorder=3)
        c.barh(j,total-n,height=.49,left=n,color=ICE,zorder=3)
        label(c,n*.5,j,str(n),WHITE,'center',weight='bold',zorder=5)
        label(c,(total+n)*.5,j,str(total-n),INK,'center',zorder=5)
    axes(c,'Distinct settings','',(-.7,206),(2.5,-.5),[0,50,100,150,200],range(3),None,['First moment','Local slope','Rechecked'])
    top(c,2,[Patch(fc=INK,label='Removed'),Patch(fc=ICE,label='Retained')],dx=-12,handlelength=1.1)
    for mw,co,sy,ls in [(5,SKY,'o','-'),(10,ORG,'^','--')]:
        for kind,fi in [(0,False),(1,True)]:
            t=pick(r,MW=mw,kind=kind).sort_values('ratio')
            x=t.ratio.to_numpy()+(-.0048 if mw==5 else .0048)
            curve(d,x,t.reduction_pct,None,co,'-' if not fi else (0,(2.5,2.6)),sy,1,sz=5.,filled=fi)
    for kk,sy,col in [(2,'D',VIO),(3,'s',INK)]:
        t=pick(r,kind=kk).iloc[0]
        pts(d,[t.ratio+(-.012 if kk==2 else .012)],[t.reduction_pct],None,col,sy,sz=4.,filled=True)
    axes(d,XRT,'Fewer evaluations (%)',None,(27,81),RAT,[30,40,50,60,70,80])
    xtR(d)
    top(d,3,[key('5 MW',SKY,'none','o'),key('10 MW',ORG,'none','^'),key('Tapered',INK,'-','o'),
             key('Constant',INK,'--','o',True),key('Late',VIO,'none','D',True),key('Chord',INK,'none','s',True)],dx=-7,handlelength=1.24,columnspacing=.9)
    f.finish()




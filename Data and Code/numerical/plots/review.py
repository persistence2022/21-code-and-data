from pathlib import Path
import sys,shutil
from style import *
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

def get(sheet,panels,rel,name=None):
    folder,sub='resolution_results',rel
    if rel.startswith('base:'):folder,sub='',rel[5:]
    if rel.startswith('transition:'):folder,sub='transition',rel[11:]
    if rel.startswith('family:'):folder,sub='family_results',rel[7:]
    if rel.startswith('error:'):folder,sub='decision_checks',rel[6:]
    if rel.startswith('threshold:'):folder,sub='threshold_results',rel[10:]
    if rel.startswith('checks:'):folder,sub='coordinate_results',rel[7:]
    src={'threshold_results':rev.parent/'threshold_results','coordinate_results':rev.parent/'coordinate_results','resolution_results':rev,'':run,'transition':transition,'family_results':family,'decision_checks':errors}[folder]/(sub+'.csv')
    df=pd.read_csv(src,dtype=str,keep_default_na=False)
    for k in df:
        try:df[k]=df[k].astype(float)
        except ValueError:pass
    target=sheet.source/((name or src.stem)+'.csv')
    shutil.copyfile(src,target)
    sheet.prov.append(dict(panels=panels,data=target.name,n=len(df),source=(Path(folder)/(sub+'.csv')).as_posix(),
               source_sha=sha(src),data_sha=sha(target)))
    return df

def outside(ax,nc=2,handles=None,dy=0.,**keywords):
    top(ax,nc,handles=handles,dy=dy,**keywords)
    if hasattr(ax,'_try_inset'):del ax._try_inset

def rowkey(ax,words,col=INK,dx=0,y=0):
    label(ax,.5+dx/ax._width,1.+(ax._top/2+y)/ax._height,words,col,align='center',s=9.55,relative=True)

def bounds(ax,xx,b,t,col,mark0='o',size=4,ls='-',filled=False,offset=.035):
    for x,l,h in zip(xx,b,t):
        ax.vlines(x,l,h,color=col,lw=1.32,zorder=3,linestyles=ls)
        for yy in [l,h]:ax.hlines(yy,x-offset,x+offset,color=col,lw=.96,zorder=4)
    if mark0:pts(ax,xx,(np.array(b)+np.array(t))/2,None,col,mark0,size,filled,z=5)

def f23():
    s=Sheet(23,h=[177,180],topspace=27,left=[42,41,42,44],bottom=35,right=[13,14,13,15])
    a,b,c,d=s.ax
    root='geometry/locked/refined/'
    r=get(s,'a b',root+'sign_cases')
    f=get(s,'c',root+'admissible_examples')
    v=get(s,'c d',root+'reaction')

    u=r[r.signs.str.startswith('m')].sort_values('absolute_m')
    assert len(u)==16 and np.allclose(u.absolute_m,np.sort(r.absolute_m)[::2],atol=1.e-13)
    axes(a,'Reflected pair rank','Closure mismatch (m)',(.3,16.7),(-.23,5.0),[1,4,7,10,13,16],range(6))
    a.vlines(range(1,17),0,u.absolute_m,color=GREY,lw=1.05)
    pts(a,np.arange(2,17),u.absolute_m.iloc[1:],'Excluded',GREY,'o',4.0)
    pts(a,[1],[0.],'Closed',GRN,'D',5.0,True)
    dash(a,0,LIGHT);top(a)
    label(a,1.45,1.56,'Nearest gap',GREY,align='left')
    label(a,1.45,1.15,'0.3123 m',GREY,align='left',weight='bold')
    xx=np.linspace(0,55,400)
    for col,tag,lab,ls in [(ORG,'closure_radius_m','Closure','--'),(GRN,'geometric_radius_m','Geometry','-')]:
        radii=np.r_[0.,np.sort(r[tag].values)*1000.,55.]
        if len(radii)!=34:raise ValueError('Incomplete mask set')
        zz=np.unique(radii)
        yy=np.array([(r[tag].values*1000.<=t+1e-9).sum()for t in zz])
        b.step(zz,yy,where='post',label=lab,color=col,ls=ls,lw=1.28)
        i=np.argmin(r[tag].where(r.closed==0,np.inf).values)
        at=r[tag].iloc[i]*1000.
        pts(b,[at],[int((r[tag].values*1000.<=at+1e-9).sum())],None,col,'s'if col==GRN else 'o',4.4,col==GRN)
    axes(b,'Length error radius (mm)','Feasible sign patterns',(-.7,55.7),(-.6,34.),[0,10,20,30,40,50],[2,8,16,24,32])
    top(b)
    alt=f[f['first']==1].sort_values('station')
    assert len(alt)==8
    axes(c,'Distance from root (m)','Cable offset (m)',(-.9,62.5),(-.05,1.58),[0,10,20,30,40,50,60],[0,.3,.6,.9,1.2,1.5])
    curve(c,v.x_m,v.e_P_m,'Path P',SKY,'-','o',1,sz=4.4)
    curve(c,alt.x_m,alt.e_m,'First alternative',ORG,'--','D',1,sz=3.45,filled=True)
    top(c)
    h=v[(v.node>=1)&(v.node<=6)]
    axes(d,'Guide number','Half separation per tension',(.55,6.45),(-.014,.292),range(1,7),[0,.05,.1,.15,.2,.25])
    for offset,gap,lab,color,marker in [(-.095,h.signed_half_gap,'Signed transverse',GRN,'o'),(.095,abs(abs(h.fy_P)-abs(h.fy_Q))/2,'Absolute value',ORG,'s')]:
        d.vlines(h.node+offset,0,gap,color=color,lw=1.)
        pts(d,h.node+offset,gap,lab,color,marker,4.1,offset>0.)
    top(d)
    s.finish()

def f24():
    s=Sheet(24,h=[179,183],topspace=29,bottom=35,left=[45,45,45,46],right=[11,15,11,14])
    a,b,c,d=s.ax
    data=get(s,'a b c d','speed/channels')
    z=data[data.owner==2]
    for i,ax in enumerate([a,b]):
        t=z[z.route==i]
        axes(ax,XOM,'Sector peak on '+('P','Q')[i]+' (μm/N)',(.736,1.284),(128.3,138.4),[.75,.9,1.,1.15,1.27],[129,131,133,135,137])
        for j,(lab,col,ls,m)in enumerate([('Collective',SKY,'-','o'),('Lower',GRN,'--','s'),('Upper',ORG,'-.','^')]):
            w=t[t.sector==j+1].sort_values('speed')
            curve(ax,w.speed,(w.low+w.high)/2,lab,col,ls,m,8,1.25,3.7,j==2)
        outside(ax,3,handlelength=1.5,columnspacing=.88)
    axes(c,XOM,'Upper − collective (μm/N)',(1.023,1.07),(-.87,.91),[1.02625,1.0425,1.05875],[-.8,-.4,0,.4,.8],
         xlab=['1.02625','1.04250','1.05875'])
    dash(c,0,GREY)
    for i,(col,lab,marker,filled)in enumerate([(SKY,'Path P','o',False),(VIO,'Path Q','D',True)]):
        t=z[(z.route==i)&(z.speed>1.02)&(z.speed<1.07)].sort_values('speed')
        groups=[t[t.sector==j].reset_index(drop=True)for j in [1,3]]
        xx=groups[0].speed
        low=groups[1].low-groups[0].high;upper=groups[1].high-groups[0].low
        pts(c,xx,(low+upper)/2,lab,col,marker,4.6,filled)
        c.vlines(xx,low,upper,color=col,lw=.9)
    top(c)

    axes(d,XOM,'Worst sector gain (μm/N)',(.736,1.284),(133.72,137.92),[.75,.90,1.,1.15,1.27],[134,135,136,137])
    for i,(col,lab,marker,ls)in enumerate([(SKY,'Path P','o','-'),(VIO,'Path Q','D','--')]):
        t=z[z.route==i].groupby('speed',sort=True)[['low','high']].max().reset_index()
        curve(d,t.speed,(t.low+t.high)/2,lab,col,ls,marker,(3 if i else 0,6),1.27,3.9,i==1)
    top(d)
    s.finish()

def f25():
    s=Sheet(25,h=[181,180],topspace=27,bottom=35,left=[46,46,47,48],right=[12,15,12,15])
    a,b,c,d=s.ax
    v=get(s,'a b','ports/port_sweep')
    u=get(s,'c d','ports/port_witness')
    for i,ax in enumerate([a,b]):
        t=v[v.target==i]
        axes(ax,XFR,'Gain contribution (μm/N)',(4.97,9.03),(-5.55,5.85),range(5,10),[-5,-2.5,0,2.5,5])
        dash(ax,0,LIGHT);mark(ax,float(t[t.witness==1].omega.iloc[0]),GREY)
        for k,lab,col,ls,ms in [('A_um_N','Self',VIO,'--','s'),('C_um_N','Cross',GRN,'-.','^'),('delta_um_N','Sum',INK,'-','o')]:
            curve(ax,t.omega,t[k],lab,col,ls,ms,17,1.2,3.65,k.startswith('d'))
        top(ax,3,handlelength=1.65,columnspacing=1.0)
        label(ax,.03,.91,['1.27 rad/s','0.75 rad/s'][i],INK,relative=True)
    for i,ax in enumerate([c,d]):
        r=u[u.target==i].iloc[0]
        lims=((-0.69,1.45) if i==0 else(-.107,.012))
        axes(ax,'Contribution at '+format(r.omega,'.4f')+' rad/s','Signed change (μm/N)',(-.52,2.55),lims,
              [0,1,2],[-.5,0.,.5,1.]if i==0 else[-.10,-.08,-.06,-.04,-.02,0.],['Self','Cross','Sum'])
        dash(ax,0,GREY)
        for j,(key,col)in enumerate([('A',VIO),('C',GRN),('delta',INK)]):
            v0=r[key+'_um_N']
            ax.bar(j,v0,width=.49,color=face(col,.2),edgecolor=col,lw=.88,zorder=2)
            label(ax,j,v0+(.097 if i==0 else .007)*np.sign(v0),format(v0,'+.4f').replace('-','−'),col,'center',s=9.25)
        rowkey(ax,['Upper at 1.27 rad/s','Collective at 0.75 rad/s'][i])
    s.finish()


def f26():
    s=Sheet(26,h=[178,188],topspace=[21,22,24,26],left=[45,43,58,66],right=[12,14,10,14],bottom=[35,35,37,37])
    a,b,c,d=s.ax
    order=['G0T0','G1T0','G0T1','G1T1'];labs=['Neither','Gravity','Tower','Both']
    cols=[GREY,ORG,VIO,GRN]
    r=get(s,'a b','coupling/cells').set_index('case').loc[order]
    axes(a,'Retained terms',YSK,(-.48,3.48),(514,580),range(4),[520,535,550,565,580],labs)
    dash(a,r.iloc[-1].k_kNm,LIGHT)
    for n,((_,v),lab,col,m)in enumerate(zip(r.iterrows(),labs,cols,['o','s','D','^'])):
        pts(a,[n],[v.k_kNm],None,col,m,5.15,n in (1,3))
        dy=6.1
        label(a,n,v.k_kNm+dy,format(v.k_kNm,'.4f'),INK,'center',s=9.05)
        label(a,n,v.k_kNm-dy,format(v.d_kNsm,'.4f'),GREY,'center',s=9.05)
    rowkey(a,'Damping in grey (kN s/m)')
    axes(b,'Retained terms','Minimax excess (%)',(-.48,3.48),(.083,.236),range(4),[.1,.13,.16,.19,.22],labs)
    dash(b,.1,GREY)
    label(b,.02,.106,'0.1%',GREY)
    for k,(lo,up,col)in enumerate(zip(r.lower_pct,r.upper_pct,cols)):
        bounds(b,[k],[lo],[up],col,None,offset=.135)
    M=get(s,'c','transfer/matrix')
    z=M.pivot(index='target',columns='source',values='high_pct').loc[order,order].to_numpy()
    axes(c,'Design model','Receiving model',(-.5,3.5),(3.5,-.5),range(4),range(4),labs,labs)
    c.grid(False)
    for j in range(4):
        for k in range(4):
            v=z[j,k]
            hue=face('#005681',.14+.18*v)
            c.add_patch(Rectangle((k-.5,j-.5),1.,1.,facecolor=hue,edgecolor=WHITE,lw=1.1,zorder=1))
            label(c,k,j,format(np.ceil(v*1.e4)/1.e4,'.4f'),ink_for(hue),'center',s=9.4,weight='bold'if j==k else'normal')
    rowkey(c,'Transferred excess upper bound (%)')
    g=get(s,'d','coupling/effects')
    effects=g[g.setting=='retuned']
    names=['G only','G with T','T only','T with G','Interaction']
    axes(d,'Change (percentage points)','',(-.081,.021),(4.5,-.55),[-.08,-.06,-.04,-.02,0.,.02],range(5),ylab=names)
    mark(d,0.,GREY)
    for j,r in enumerate(effects.itertuples(index=False)):
        col=[ORG,ORG,VIO,VIO,INK][j]
        d.hlines(j,r.lower_pp,r.upper_pp,color=col,lw=1.45,zorder=4)
        for x in (r.lower_pp,r.upper_pp):d.vlines(x,j-.105,j+.105,color=col,lw=1.)
    rowkey(d,'After retuning')
    s.finish()

def f27():
    s=Sheet(27,h=[175,182],topspace=26,left=[42,46,46,46],bottom=35,right=[10,15,10,15])
    a,b,c,d=s.ax
    v=get(s,'a','readout/12/profiles')
    t=get(s,'b c','readout/12/tradeoff')
    u=get(s,'b c','readout/12/switch').iloc[0]
    R=get(s,'d','readout/12/reference')
    axes(a,'Distance from root (m)','Error threshold (nm/N)',(0.,61.5),(-.35,13.65),range(0,61,10),[0,3,6,9,12])
    for k,lab,col,ls,m in [('half0_nm_N','Exact',GRN,'-','o'),('half1_nm_N','1%',ORG,'--','s'),('half5_nm_N','5%',VIO,'-.','D')]:
        curve(a,v.x_m,v[k],lab,col,ls,m,70,1.27,3.8,col==VIO)
    top(a,3)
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
    top(b);label(c,1.25,43.4,'0.9749%',GREY,weight='bold')
    label(c,1.25,38.4,'47.0182 m  or  28.0636 m',INK)
    outside(c)
    w=R[R['mode']=='same'].iloc[:5].reset_index(drop=True)
    axes(d,'Reference error bound (%)','Error threshold (nm/N)',(-.48,4.51),(9.73,13.19),range(5),[10,11,12,13],['0','0.5','1','2','5'])
    dash(d,float(R[R['mode']=='absent'].strict_half_nm_N.iloc[0]),GREY)
    for j,q in w.iterrows():
        d.plot([j-.072,j+.072],[q.at_old_position_nm_N,q.strict_half_nm_N],c=LIGHT,lw=1.2,zorder=2)
    pts(d,w.index-.072,w.at_old_position_nm_N,'Fixed at 27.23 m',ORG,'s',4.6,False)
    pts(d,w.index+.072,w.strict_half_nm_N,'Optimized',GRN,'o',4.1,True)
    top(d)
    s.finish()


def fS32():
    s=Sheet('S32',h=[181,182],topspace=27,left=[44,47,45,49],right=[11,15,11,15],bottom=35)
    a,b,c,d=s.ax
    u=get(s,'a b c d','preload/preload')
    base=get(s,'b c d','coupling/cells')
    base=base[base.case=='G1T1'].iloc[0]
    r=u[u['div']==12].sort_values('tension_N')
    xx=np.r_[0.,np.array(r.tension_N)/1000.]
    labels=[format(k,'.2f') if k else '0'for k in xx]
    axes(a,'Reading','Signed difference (ppm)',(-.56,2.56),(-119,214),range(3),[-100,-50,0,50,100,150,200],['First mode','Self','Cross'])
    dash(a,0,GREY)
    for j,(_,z) in enumerate(r.iterrows()):
        locations=np.arange(3)+(j-.5)*.23
        y=np.array([z[k+'_signed_pct']for k in ('beta','Caa','Cta')])*1.e4
        col=(SKY,ORG)[j]
        a.vlines(locations,0.,y,color=col,lw=1.05)
        pts(a,locations,y,labels[j+1]+' kN',col,['o','s'][j],4.75,j==1)
    outside(a)
    axes(b,'Initial tension (kN)',YSK,(-.47,2.47),(562.2,571.2),range(3),[563,565,567,569,571],labels)
    cases=get(s,'b','base:anchor_results/locked/refined/optimum','unloaded')
    loaded=[get(s,'b','preload/n576_e'+str(n)+'/optimum','preset_'+str(n))for n in [100,500]]
    for i,lab,col,marker in [(0,'P',SKY,'o'),(1,'Q',VIO,'D'),(2,'Shared',GRN,'s')]:
        vals=[g[g.owner==i].iloc[0].k_kNm for g in [cases]+loaded]
        pts(b,np.arange(3)+(i-1)*.13,vals,lab,col,marker,4.6,i>0)
    outside(b,3)
    axes(c,'Initial tension (kN)','Peak excess (%)',(-.45,2.45),(.06,.672),range(3),[.1,.2,.3,.4,.5,.6],labels)
    dash(c,.1,GREY)
    for offset,tag,lab,col,m in [(-.065,'preset','Original setting',ORG,'D'),(.065,'joint','Retuned',GRN,'s')]:
        xs=np.arange(3)+offset
        low=np.r_[base.fixed_lower_pct if tag=='preset'else base.lower_pct,r[tag+'_low_pct']]
        high=np.r_[base.fixed_upper_pct if tag=='preset'else base.upper_pct,r[tag+'_high_pct']]
        bounds(c,xs,low,high,col,m,3.65,filled=tag=='joint',offset=.045)
    outside(c,2,[key('Original setting',ORG,'none','D'),key('Retuned',GRN,'none','s',True)])
    axes(d,'Initial tension (kN)','Minimax excess (%)',(-.45,2.45),(.145,.159),range(3),[.146,.149,.152,.155,.158],labels)
    for n,off,col,lab in [(8,-.092,SKY,'384 elements'),(12,.092,VIO,'576 elements')]:
        cases=get(s,'d','base:anchor_results/locked/'+('primary'if n==8 else'refined')+'/optimum','joint'+str(n))
        row=cases[cases.owner==2].iloc[0];t=u[u['div']==n].sort_values('tension_N')
        bounds(d,np.arange(3)+off,np.r_[100*(row.lower-1.),t.joint_low_pct],np.r_[100*(row.upper-1.),t.joint_high_pct],col,None,ls='--' if n==8 else '-',offset=.062)
    outside(d,2,[key('384 elements (left)',SKY,'--'),key('576 elements (right)',VIO,'-')])
    s.finish()

def fS33():
    s=Sheet('S33',h=[182,191],topspace=27,left=[48,47,47,45],right=[12,15,12,15],bottom=[35,35,44,44])
    a,b,c,d=s.ax
    x=get(s,'a b','verification/witness_check')
    g=get(s,'c','speed/factorization')
    t=get(s,'d','tests/operators/operator_tests')
    axes(a,'Same-frequency difference (ppm)','Cumulative share (%)',(0.,7.75),(-3,104),[0,2,4,6],[0,25,50,75,100])
    for sdiv,col,ls,marker in [(8,SKY,'-','o'),(12,VIO,'--','D')]:
        rank=np.sort(x[x['div']==sdiv].rel_to_point.to_numpy())*1.e6
        xx=np.r_[0,rank];yy=np.arange(len(rank)+1)/len(rank)*100.
        a.step(xx,yy,where='post',color=col,ls=ls,lw=1.1,label=str(sdiv*48)+' elements')
        pts(a,xx[1::40],yy[1::40],None,col,marker,3.6,sdiv==12)
    top(a)
    axes(b,'Same-frequency difference (ppm)','Change in error (ppm)',(.05,7.76),(-.185,.185),[1,2,3,4,5,6,7],[-.15,-.075,0,.075,.15])
    dash(b,0,GREY)
    for sdiv,col,marker in [(8,SKY,'o'),(12,VIO,'D')]:
        q=x[x['div']==sdiv]
        pts(b,q.rel_to_point*1.e6,(q.rel_to_low-q.rel_to_point)*1.e6,str(sdiv*48)+' elements',col,marker,2.45,sdiv==12)
    outside(b)
    for tag,col,m,lab in [('energy',SKY,'o','Energy'),('nodal',ORG,'s','Nodal')]:
        q=g[g.coordinates==tag]
        pts(c,q.speed,q.gvd_min*1.e18,lab,col,m,3.55,tag=='nodal')
    curve(c,q.speed,q.mu_min*1.e18,'SVD',INK,'--',lw=1.25)
    dash(c,0,LIGHT)
    axes(c,XOM,'Inverse eigenvalue (10⁻¹⁸ s²)',(.728,1.293),(-5.65,3.9),[.75,.90,1.,1.15,1.27],[-5,-3,-1,1,3])
    outside(c,3,handlelength=1.4)
    r=t[t.r==8].reset_index(drop=True)
    assert len(r)==4
    d.set_yscale('log')
    axes(d,'Elements and speed (rad/s)','Wall time (s)',(-.43,3.43),(.001,50.),range(4),[.001,.01,.1,1,10],
         ['96\n1.27','384\n1.00','576\n0.75','576\n1.27'],['0.001','0.01','0.1','1','10'])
    d.vlines(r.index,r.iterative_s,r.direct_s,color=LIGHT,lw=1.2)
    pts(d,r.index,r.direct_s,'Direct',GREY,'s',4.5)
    pts(d,r.index,r.iterative_s,'Iterative',GRN,'o',4.55,True)
    outside(d)
    s.finish()

def fS34():
    s=Sheet('S34',h=[181,188],topspace=27,left=[47,48,47,46],right=[12,14,12,14],bottom=[34,34,41,41])
    a,b,c,d=s.ax
    z=get(s,'a b','transition:full/ranking')
    raw=get(s,'c d','transition:full/sector_bounds')
    vv=get(s,'d','speed/checks','grid_stability')
    cases=[(384,6),(576,8),(576,10),(768,10)]
    labels=['384 / 6','576 / 8','576 / 10','768 / 10']
    for ax,x in zip([a,b],[1.0425,1.050625]):
        t=z[z.speed==x]
        axes(ax,'Elements / harmonic order','Upper − collective (μm/N)',(-.5,3.5),(-.435,.53),range(4),[-.4,-.2,0,.2,.4],labels)
        dash(ax,0,GREY)
        for i,col,m in [(0,SKY,'o'),(1,VIO,'D')]:
            q=t[t.route==i].reset_index(drop=True)
            xx=np.arange(len(q))+(2*i-1)*.06
            y=(q.upper_minus_collective_low+q.upper_minus_collective_high)/2
            ax.vlines(xx,0,y,color=col,lw=.92)
            pts(ax,xx,y,'Path '+('P','Q')[i],col,m,4.55,i==1)
        outside(ax)
        label(ax,.5,.915,format(x,'.6f').rstrip('0')+' rad/s',INK,'center',relative=True)


    t=raw[raw.n_el==768].set_index(['speed','route','sector']).sort_index()
    y=[]
    for n,h in cases[:3]:
        q=raw[(raw.n_el==n)&(raw.H==h)].set_index(['speed','route','sector']).sort_index()
        assert list(q.index)==list(t.index)
        relative=np.maximum(abs(q.upper/t.lower-1.),abs(q.lower/t.upper-1.))*1.e6
        y.append([max(relative[relative.index.get_level_values('route')==i])for i in (0,1)])
    y=np.asarray(y)
    axes(c,'Elements / harmonic order','Peak difference bound (ppm)',(-.47,2.47),(-.05*y.max(),1.13*y.max()),range(3),xlab=labels[:3])
    for i,col,m in [(0,SKY,'o'),(1,VIO,'D')]:
        xx=np.arange(3)+(2*i-1)*.085
        c.vlines(xx,0,y[:,i],color=col,lw=1.08)
        pts(c,xx,y[:,i],'Path '+('P','Q')[i],col,m,4.55,i==1)
    outside(c)
    axes(d,XOM,'Spectral radius',(.73,1.29),(.824,.924),[.75,.90,1.,1.15,1.27],[.83,.85,.87,.89,.91])
    for i,col,ls,m in [(0,SKY,'-','o'),(1,VIO,'--','D')]:
        q=vv[(vv.owner==2)&(vv.route==i)].sort_values('speed')
        curve(d,q.speed,q.rho,'Path '+('P','Q')[i],col,ls,m,(i*3,6),1.18,3.7,i==1)
    top(d)
    s.finish()



def family_band(ax,enc,low,high,col):

    u=enc.groupby('index').agg({'lower_m':'min','upper_m':'max',low:'min',high:'max'}).sort_index()
    xx=u[['lower_m','upper_m']].to_numpy().ravel()
    ax.fill_between(xx,np.repeat(u[low].values,2),np.repeat(u[high].values,2),
                    facecolor=face(col,.15),edgecolor='none',zorder=.95)
    for k in (low,high):
        ax.plot(xx,np.repeat(u[k].values,2),lw=.83,ls='--',color=col,zorder=2)

def f28():
    s=Sheet(28,h=[182,186],topspace=25,left=[54,47,53,45],right=[12,13,14,14],bottom=[35,35,38,38])
    a,b,c,d=s.ax
    u=get(s,'a','family:inclusion/path')
    v=get(s,'a','family:inclusion/inclusion')
    r=get(s,'b d','family:amplitude').sort_values('amplitude_m')
    z=get(s,'c','family:focus/focus')
    t=u[u.metric=='integral'].sort_values('amplitude_m')
    xl='Reflection amplitude (m)'
    xx=[0,.3,.6,.9,1.2]
    axes(a,xl,'Normalised gap (nm s²/(N m))',(-.018,1.218),(-.002,.063),xx,[0,.015,.030,.045,.06])
    family_band(a,v,'inertia_low','inertia_high',GRN)
    dash(a,0.,GREY)
    curve(a,t.amplitude_m,t.moment_per_m_nm_s2_per_N_m,'Computed',SKY,'-','o',15,sz=3.7)
    outside(a,handles=[key('Computed',SKY,'-','o'),key('Enclosure',GRN,'--')])
    axes(b,xl,'Excess over optimum (%)',(.055,1.295),(-.015,.36),[.15,.45,.75,1.05,1.2],[0,.1,.2,.3])
    for pre,lab,col,m,ls in [('P_on_Q_','P to Q',SKY,'o','-'),('Q_on_P_','Q to P',VIO,'D','--'),('','Joint',GRN,'s','-.')]:
        lo=r[pre+'loss_low_pct'if pre else 'lower_pct'].values
        hi=r[pre+'loss_high_pct'if pre else 'upper_pct'].values
        curve(b,r.amplitude_m,(lo+hi)/2,lab,col,ls,m,1,1.02,3.55,m!='o')
        bounds(b,r.amplitude_m,lo,hi,col,None,offset=.022)
    outside(b,3)
    axes(c,xl,'Minimax excess (%)',(.744,.816),(.096,.107),[.75,.76,.77,.78,.79,.8,.81],[.096,.098,.100,.102,.104,.106])
    dash(c,.100,GREY)
    label(c,.811,.09932,'0.1%',GREY,'right',s=9.1)
    for n,shift,tag,col in [(384,-.0012,'384 / 6',ORG),(576,.0012,'576 / 8',GRN)]:
        g=z[(z.n_el==n)&(z.amplitude_m<.82)].sort_values('amplitude_m')
        xp=g.amplitude_m+np.where(g.amplitude_m.isin([.75,.78,.81]),shift,0.)
        bounds(c,xp,g.lower_pct,g.upper_pct,col,None,ls='-'if n==576 else'--',offset=.00087)
    outside(c,handles=[key('384 / 6',ORG,'--',None,lw=1.7),key('576 / 8',GRN,'-',None,lw=1.7)])
    axes(d,xl,'Worst path excess (%)',(.07,1.28),(-.42,8.05),[.15,.45,.75,1.05,1.2],[0,2,4,6,8])
    for pre,lab,col,m,ls in [('fixed_','1.20 m setting',ORG,'D','--'),('','Retuned',GRN,'s','-')]:
        lo,hi=r[pre+'lower_pct'],r[pre+'upper_pct']
        curve(d,r.amplitude_m,(lo+hi)/2,lab,col,ls,m,1,1.18,4.2,m=='s')
    outside(d)
    s.finish()

def fS35():
    s=Sheet('S35',h=[175,177],topspace=25,left=[45,43,45,46],right=[12,15,12,15],bottom=[34,34,36,36])
    a,b,c,d=s.ax
    q=get(s,'a b c','family:inclusion/path')
    r=get(s,'a b c d','family:inclusion/inclusion')
    t=q[q.metric=='integral'].sort_values('amplitude_m')
    xx=[0,.3,.6,.9,1.2]
    xl='Reflection amplitude (m)'
    for ax,k,kap,fn,lab,lm,tick,ref in [(a,'min_m','offset_min','min','Minimum offset (m)',(-.015,.331),[0,.1,.2,.3],0.),
          (b,'max_fraction','chord_max','max','Largest offset / chord',(.34,.513),[.35,.4,.45,.5],.5),
          (c,'max_angle_deg','angle_max_deg','max','Largest inclination (°)',(5.6,15.65),[6,9,12,15],15.)]:
        axes(ax,xl,lab,(-.018,1.218),lm,xx,tick)
        dash(ax,ref,GREY)
        v=r.groupby('index').agg({'lower_m':'min','upper_m':'max',kap:fn}).sort_index()
        xs=v[['lower_m','upper_m']].to_numpy().ravel()
        y=np.repeat(v[kap].to_numpy(),2)
        curve(ax,xs,y,'Box bound',GRN,'--',None,lw=1.2)
        pts(ax,t.amplitude_m.iloc[::10],t[k].iloc[::10],'Path',SKY,'o',4.,False)
        outside(ax)
    axes(d,xl,'Upper bound',(-.018,1.218),(-.023,.505),xx,[0,.1,.2,.3,.4,.5])
    r=r.groupby('index').agg({'lower_m':'min','upper_m':'max','image_radius_ratio':'max','contraction':'max'}).sort_index()
    xs=r[['lower_m','upper_m']].to_numpy().ravel()
    for lab,k,col,ls in [('Image / radius','image_radius_ratio',VIO,'-'),('Contraction','contraction',ORG,'--')]:
        curve(d,xs,np.repeat(r[k].to_numpy(),2),lab,col,ls,None,lw=1.22)
    outside(d)
    s.finish()

def fS36():
    s=Sheet('S36',h=[179,179],topspace=[25,24,25,25],left=[45,49,45,47],right=[13,15,13,15],bottom=[35,35,35,35])
    a,b,c,d=s.ax
    target='anchor_results/locked/refined'
    z=get(s,'a b','error:scenarios')
    v=get(s,'c','error:limits')
    src=get(s,'a b c d','error:sources')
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
    outside(a,3,fontsize=8.65,handlelength=1.4,columnspacing=.85)
    axes(b,xl,'Lower bound on saving (pp)',(-.001,.051),(-.065,.168),xt,[-.05,0,.05,.10,.15])
    dash(b,0.,GREY)
    curve(b,x,p-h,'Envelope',VIO,'-',None)
    pts(b,z.setting_error_pct,z.signed_gain_floor_pp,'Evaluated',VIO,'o',4.)
    mark(b,crit,ORG)
    label(b,crit-.0016,-.038,format(crit,'.4f')+'%',ORG,'right',s=9.5)
    outside(b)
    axes(c,'Excess criterion (%)','Error boundary (%)',(-.5,3.5),(-.018,.542),range(4),[0,.1,.2,.3,.4,.5],['0.10','0.25','0.50','1.00'])
    for shift,k,col,m,tag in [(-.085,'common_cut_pct',SKY,'s','Joint'),(.085,'own_cut_pct',GRN,'D','Separate')]:
        xx=np.arange(4)+shift
        c.vlines(xx,0,v[k],color=col,lw=1.)
        pts(c,xx,v[k],tag,col,m,4.8,m=='D')
    outside(c)


    axes(d,'Excess criterion (%)','Joint error boundary (%)',(.048,.263),(-.004,.065),[.05,.1,.15,.2,.25],[0,.02,.04,.06])
    l,r=100*(L-1),100*(U-1)
    d.axvspan(l,r,color=ICE,zorder=.4)
    for x1,x2,f,k,col,ls in [(.05,l,L,1,ORG,'--'),(r,.26,U,-1,GRN,'-')]:
        xx=np.linspace(x1,x2,150)
        y=100*k*(f-(1+xx/100))/(f+(1+xx/100))
        curve(d,xx,y,'Excluded'if k==1 else'Feasible',col,ls,None)
    for row in v.itertuples():
        if row.target_pct<=.26:
            pts(d,[row.target_pct],[row.common_cut_pct],None,ORG if row.target_pct==.1 else GRN,'o',4.6,row.target_pct!=.1)
    outside(d)
    s.finish()


def fS37():
    s=Sheet('S37',h=[171,188],topspace=25,left=[48,45,46,46],right=[11,13,12,13],bottom=[36,36,40,40])
    a,b,c,d=s.ax
    z=get(s,'a b','threshold:sensitivity')
    m=get(s,'c d','checks:points','coordinate_points')
    x=np.arange(5)
    txt=['384/6','576/8','576/10','768/10','Refit']
    for j,ax in enumerate([a,b]):
        amp=[.76,.77][j]
        r=z[z.amplitude_m==amp].reset_index(drop=True)
        assert list(r.geometry)==['fixed']*4+['refit']
        lo=np.minimum(r.lower_pct,r.retained_low_pct).min()
        hi=np.maximum(r.upper_pct,r.retained_high_pct).max()
        y1,y2=(lo-.1)*1.e4,(hi-.1)*1.e4

        axes(ax,'Elements / harmonic order','Excess above criterion (ppm)',(-.5,4.5),
             (min(-1.2,y1)-2.5,max(1.,y2)+5.0),x,xlab=txt)
        linear(ax.yaxis,5)
        dash(ax,0,GREY)
        for shift,L,U,col,mark0,txt1 in [(-.104,'lower_pct','upper_pct',SKY,'o','Retuned'),
                                      (.104,'retained_low_pct','retained_high_pct',ORG,'s','Retained')]:
            bounds(ax,x+shift,(r[L]-.1)*1.e4,(r[U]-.1)*1.e4,col,mark0,4.25,filled=shift>0,offset=.065)
        outside(ax,handles=[key('Retuned',SKY,'none','o'),key('Retained',ORG,'none','s',True)])
        label(ax,.5,.918,format(amp,'.2f')+' m',INK,'center',relative=True)

    assert (m.old_direction_count==24).all()
    assert len(m)==88
    tens(c,step=2)
    axes(c,'Elements / harmonic order','Maximum relative error',(-.5,4.5),(2.e-15,1.e-4),x,xlab=txt)
    base=m[m['case']!='endpoint'].copy()
    ids=list(dict.fromkeys(t[:-5]for t in base['case']))
    assert len(ids)==5
    stats=base.groupby(base['case'].str.slice(stop=-5)).max(numeric_only=True).loc[ids]
    for pos,low,up in zip(x,stats.relative_24,stats.previous_relative):
        c.vlines(pos,low,up,lw=1.2,color='#9AB0BE')
    pts(c,x,stats.previous_relative,'Nodal',ORG,'s',4.65,True)
    pts(c,x,stats.relative_24,'Energy',SKY,'o',4.75)
    outside(c)
    tens(d,step=3)
    axes(d,'Added static directions','Maximum relative error',(-.60,6.60),(1.e-15,4.2),
         np.arange(7),xlab=['T','C','B','TC','TB','CB','TCB'])
    yy=[m[t].max()for t in ['err_T','err_A','err_H','err_TA','err_TH','err_AH','relative_24']]
    xx=np.arange(7);same=[m['err_B'+str(24+i)].max() for i in [1,1,1,2,2,2,3]]
    for k,(u,v)in enumerate(zip(yy,same)):
        d.plot([k-.120,k+.120],[v,u],color='#879FAE',lw=1.0,zorder=2)
    pts(d,xx-.120,same,'Modes only',VIO,'D',4.25,True)
    pts(d,xx+.120,yy,'Enriched',GRN,'o',4.75,False)
    outside(d)
    s.finish()

if __name__=='__main__':
    run=Path(sys.argv[1]).resolve();rev=Path(sys.argv[2]).resolve()
    transition=rev.parent/'transition'
    family=rev.parent/'family_results';errors=rev.parent/'decision_checks'
    (run/'logs').mkdir(exist_ok=True,parents=True)
    setup(run)
    todo=sys.argv[3:] or ['23','24','25','26','27','28','S32','S33','S34','S35','S36','S37']
    for v in todo:globals()['f'+v]()

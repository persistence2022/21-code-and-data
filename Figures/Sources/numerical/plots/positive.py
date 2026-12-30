import shutil
from style import *

loads=[(100,'26.39 kN',SKY,'o',False),(500,'131.95 kN',ORG,'s',True)]
def take(s,w,folder,filename,panels,alias=None):
    f=w/folder/(filename+'.csv')
    out=s.source/((alias or filename)+'.csv')
    if any(out.name==z['data']for z in s.prov):raise ArithmeticError(out)
    shutil.copyfile(f,out)
    df=pd.read_csv(f,keep_default_na=False)
    s.prov.append(dict(panels=panels,data=out.name,n=len(df),
                 source=f.relative_to(w).as_posix(),source_sha=sha(f),data_sha=sha(out)))
    return df
def bracket(ax,x,lo,hi,c,marker,filled,cap=.045):
    if hi<lo:raise ArithmeticError((lo,hi))
    for xx,yy in [([x,x],[lo,hi]),([x-cap,x+cap],[lo,lo]),([x-cap,x+cap],[hi,hi])]:
        ax.plot(xx,yy,c=c,lw=1.24,zorder=3,solid_capstyle='butt')
    if (hi-lo)/np.ptp(ax.get_ylim())<.04:pts(ax,[x],[(lo+hi)/2],None,c,marker,4.55,filled)
def legend(a,lines=False):
    handles=[key(t,col,'-' if lines else 'none',m,fill,1.25)for _,t,col,m,fill in loads]
    top(a,2,handles,handlelength=1.3,columnspacing=1.4)
def cell(df,n,H,g,t):
    v=df[(df.n_el==n)&(df.H==H)&(df.shape_micro==g)&(df.micro==t)]
    if len(v)!=1:raise ArithmeticError((n,H,g,t))
    return v.iloc[0]
def profiles(w):
    setup(w/'run')
    sheet=Sheet('S41',h=[182,187],topspace=24,left=[46,45,51,42],right=[11,13,11,13],bottom=[34,34,35,35])
    a,b,c,d=sheet.ax
    cases=take(sheet,w,'tangent_results','cases','bcd')
    def loc(t):return 'balance_results/n576_H8_T'+str(t)
    axes(a,'Common height or guide index','Offset change (mm)',(-.44,4.44),(-.421,.061),
         np.arange(5),np.linspace(-.4,0.,5),['Mean','2','3','4','5'])
    dash(a)
    h=[]
    for t,label0,_,mar,filled in loads:
        new=take(sheet,w,loc(t),'newton','a','newton_'+str(t))
        def val(z,j):
            y=z[['u1','u2','u3','u4']].to_numpy(dtype=float)
            return z.height_m+j*1.2*np.r_[0.,y]
        for j,color,side,mark0 in [(1,SKY,'P','o'),(-1,VIO,'Q','D')]:
            adj=(val(new.iloc[-1],j)-val(new.iloc[0],j))*1.e3
            xx=np.arange(5,dtype=float)+(-.17 if t==100 else .17)
            xx[1:]+=(-.078 if j==1 else .078)

            pts(a,xx[1:],adj[1:],None,color,mark0,4.3,filled)
            if j==1:pts(a,xx[:1],adj[:1],None,INK,'s',4.5,filled)
            h.append(key(side+' '+label0.split()[0],color,'none',mark0,filled))
    top(a,4,h,columnspacing=.61,handlelength=1.05,handletextpad=.34)
    axes(b,'Geometry and evaluation','First overlap (ppm)',(-.38,2.38),(1.e-10,950),np.arange(3),
         xlab=['Initial','Rematched','Transferred'])
    tens(b,step=2)
    for t,label0,col,m,fill in loads:
        r=[cell(cases,576,8,0,t),cell(cases,576,8,t,t),cell(cases,768,10,t,t)]
        vals=np.array([y.touch*1.e6 for y in r])
        assert min(vals)>0.
        pts(b,np.arange(3)+(-.09 if t==100 else .09),vals,label0,col,m,5.,fill)
    legend(b)
    ticks=['384 / 6','576 / 8','768 / 8','768 / 10']
    pairs=cases[(cases.shape_micro==cases.micro)&(cases.micro>0)]
    lo=pairs.joint_lo.min();hi=pairs.joint_hi.max()
    lim=np.array([np.floor(lo*1.e4)-1,np.ceil(hi*1.e4)+1])*1.e-4
    axes(c,'Beam elements / sidebands per side','Minimum common loss (%)',
        (-.45,3.45),lim,np.arange(4),xlab=ticks)
    linear(c.yaxis,5)
    for t,label0,col,m,fill in loads:
        for i,(n,H)in enumerate([(384,6),(576,8),(768,8),(768,10)]):
            if n==768 and H==8 and t==100:continue
            row=cell(cases,n,H,t,t)
            x=i+(-.091 if t==100 else .091)
            if n==768 and H==8:x=i
            bracket(c,x,row.joint_lo,row.joint_hi,col,m,fill,.063)
    legend(c,True)
    axes(d,'Applied setting','Worst loss (%)',(-.41,3.41),(-.018,.705),np.arange(4),
         np.arange(0,.71,.1),['P fit','Q fit','Joint','Retained'])
    dash(d,.1,c=GREY)
    for t,label0,col,m,fill in loads:
        v=take(sheet,w,loc(t),'transfer','d','transfer_'+str(t))
        for i,(method,owner)in enumerate([(0,0),(0,1),(0,2),(1,2)]):
            if i!=2:
                mat=v[(v.method==method)&(v.owner==owner)]
                assert len(mat)==2
                lo,hi=mat.loss_low_pct.max(),mat.loss_high_pct.max()
            else:
                row=cell(cases,576,8,t,t)
                lo,hi=row.joint_lo,row.joint_hi
            x=i+(-.075 if t==100 else .075)
            bracket(d,x,lo,hi,col,m,fill)
    legend(d)
    sheet.finish()

def crossed(w):
    setup(w/'run')
    sheet=Sheet('S42',h=[181,181],topspace=24,left=[48,48,48,48],right=[11,11,11,11],bottom=34)
    effects=take(sheet,w,'tangent_results','contrasts','abcd')
    labels=['Preload','Offsets','Total','Interaction']
    names=['force_initial','offsets_loaded','combined','interaction']
    for a,(field,ylab,unit)in zip(sheet.ax,[
        ('joint','Joint loss change (ppm)',1.e4),
        ('retained','Retained loss change (ppm)',1.e4),
        ('joint_gain','Joint peak change (nm/N)',1.e3),
        ('retained_gain','Retained peak change (nm/N)',1.e3)]):
        q=effects[(effects.metric==field)&(effects.contrast.isin(names))]
        lo=min(q.lo.min()*unit,0.);hi=max(q.hi.max()*unit,0.)
        gap=(hi-lo)*.11
        axes(a,'Contrast',ylab,(-.46,3.54),(lo-gap,hi+gap),np.arange(4),xlab=labels)
        linear(a.yaxis,5)
        dash(a)
        for t,lab,col,m,fill in loads:
            for j,val in enumerate(names):
                z=q[(q.micro==t)&(q.contrast==val)].iloc[0]
                x=j+(-.094 if t==100 else .094)
                bracket(a,x,z.lo*unit,z.hi*unit,col,m,fill,.06)
        if field=='joint':
            top(a,2,[key(t+suffix,col,'none',m,fill,1.25)
                     for (_,t,col,m,fill),suffix in zip(loads,[' (left)',' (right)'])],handlelength=1.1,columnspacing=.98)
        else:
            legend(a)
    sheet.finish()

def response(w):
    setup(w/'run')
    sheet=Sheet('S43',h=[188,181],topspace=24,left=[43,47,48,42],right=[13,13,13,13],bottom=34)
    a,b,c,d=sheet.ax
    guide=take(sheet,w,'tangent_results','guides','a')
    cond=guide[(guide.n_el==576)&(guide.micro==500)]
    H=8
    src='balance_results/n576_H8_T500'
    m=take(sheet,w,src,'harmonics','bcd')
    bounds=take(sheet,w,src,'spring','cd')
    axes(a,'Guide or anchor index','Transverse force (kN)',(-.43,7.43),(-40.,40.),
         np.arange(8),np.arange(-30.,31.,15.))
    dash(a)
    spectra=[];parts=[]
    for i,(tag,col,mar)in enumerate([('P',SKY,'o'),('Q',VIO,'D')]):
        x=cond.node.to_numpy()+(-.105 if i==0 else .105)
        f=cond[tag+'_N'].values/1.e3
        for xx,yy in zip(x,f):
            a.plot([xx,xx],[0,yy],lw=1.05,color=col)
        pts(a,x,f,tag,col,mar,4.65,i==1)
        sub=m[(m.method==0)&(m.owner==2)&(m.receiver==i)]
        sel=bounds[(bounds.method==0)&(bounds.owner==2)&(bounds.receiver==i)].iloc[0]
        n=sub.order.to_numpy()
        F=(sub.elastic_Re.to_numpy()+1j*sub.elastic_Im.to_numpy())/np.sqrt(3.)
        Y=(sub.u_Re.to_numpy()+1j*sub.u_Im.to_numpy())*1.e6/np.sqrt(3.)
        phi=np.linspace(0.,360.,1441)
        v=np.exp(1j*np.deg2rad(phi[:,None])*n)
        ff=np.abs(v@F);yy=np.abs(v@Y)
        assert ff.max()<=sel.spring_high_N_per_N+1.e-10 and yy.max()<=sel.stroke_high_um_per_N+1.e-10
        spectra.append((tag,col,mar,'-' if not i else '--',abs(F)/abs(F[H])))
        parts.append((tag,col,mar,'-' if not i else '--',ff,yy))
    top(a,2)


    order=np.arange(-4,5)
    axes(b,'Sideband order','Elastic force / carrier',(-4.54,4.54),(1.e-9,7.),
         order,xlab=['≤−4','−3','−2','−1','0','1','2','3','≥4'])
    tens(b,step=2)
    for j,(tag,col,mark,ls,series)in enumerate(spectra):
        y=np.r_[series[n<=-4].sum(),series[abs(n)<=3],series[n>=4].sum()]
        pts(b,order+(-.13 if not j else .13),y,tag,col,mark,4.5,j==1)
    top(b,2)
    for ax,k,ylab in [(c,4,'Elastic force (N/N)'),(d,5,'Device travel (μm/N)')]:
        lo=min(v[k].min()for v in parts);hi=max(v[k].max()for v in parts)
        gap=.105*(hi-lo)
        axes(ax,'Rotor phase (degrees)',ylab,(-6,366),(lo-gap,hi+gap),np.arange(0,361,60))
        linear(ax.yaxis,5)
        for i,z in enumerate(parts):
            tag,col,mar,ls=z[:4]
            j=int(z[k].argmax())
            curve(ax,phi,z[k],tag,col,ls,mar,[j],sz=4.5,filled=i==1)
        top(ax,2)
    sheet.finish()

if __name__=='__main__':
    home=Path(sys.argv[1]).resolve()
    if home.is_relative_to(BASE)or BASE.is_relative_to(home):raise ValueError('Use a separate workspace')
    profiles(home)
    crossed(home)
    response(home)

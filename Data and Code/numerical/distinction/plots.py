from pathlib import Path
import sys,shutil,csv
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'plots'))
from style import *

H=[15,30,45,60]
HC=[(SKY,'o','-'),(GRN,'s','--'),(GOLD,'^','-.'),(VIO,'D', (0,(2,1.6)))]
HT=[f'{h/100:.2f}'for h in H]
XL='Projected tip offset (m)'
XF='Force error bound (%)'
XS='Distance from root (m)'
YA='Displacement error limit (nm/N)'
YL='Minimax loss (%)'
def source(f,panels,path,name=None,where=None):
    path=RUN/(path+'.csv')
    data=pd.read_csv(path,dtype=str,keep_default_na=False)
    for col in data:
        try:data[col]=data[col].replace('',np.nan).astype(float)
        except ValueError:pass
    if where is not None:data=where(data)
    assert len(data)
    target=f.source/((name or '_'.join(path.relative_to(RUN).with_suffix('').parts))+'.csv')
    if where is None:shutil.copyfile(path,target)
    else:data.to_csv(target,index=False,float_format='%.17g',lineterminator='\n')
    f.prov.append(dict(panels=panels,data=target.name,n=len(data),source=path.relative_to(RUN).as_posix(),
              source_sha=sha(path),data_sha=sha(target)))
    return data
def cc(df,**kwargs):
    z=np.ones(len(df),bool)
    for k,v in kwargs.items():
        z&=np.isclose(df[k].to_numpy(),v,rtol=1.e-10,atol=1.e-12)if isinstance(v,(int,float))else(df[k].to_numpy()==v)
    assert z.sum()>0,kwargs
    return df.loc[z]
def curve_key(a):
    top(a,4,[key(f'{t} m',c,ls,m)for t,(c,m,ls)in zip(HT,HC)],columnspacing=.85,handlelength=1.42,dx=1.)
def at(a,y,lim,ticks=None):
    axes(a,XL,y,(-.45,3.45),lim,range(4),ticks,HT)
def interval(a,x,l,h,c,m,fill=True,ms=4.6):
    assert h>=l
    a.errorbar(x,.5*(h+l),yerr=.5*(h-l),fmt=m,ms=ms,ls='none',color=c,mec=c,
         mfc=c if fill else WHITE,capsize=2.65,elinewidth=1.16,zorder=5)
def shared(df):
    t=cc(df,owner=2).iloc[0]
    return (t.lower-1)*100.,(t.upper-1)*100.
def legend(a,s,cols=None):
    top(a,cols or len(s),[key(k,c,'none',m,f)for k,c,m,f in s],handlelength=.98,columnspacing=1.01,dx=-1)
def opt(f,channel,h,stage):
    base={'primary':'equal_observations','refined':'equal_observations',
          'integral':'exact_control','length':'exact_control'}.get(stage,'length_effect')
    name=f'{base}/{stage}/{h}/optimum'
    fine=f'length_effect/tight_{stage}/{h}/optimum'
    return source(f,channel,fine if (RUN/(fine+'.csv')).exists() else name)

def f20():
    f=Sheet('20',h=[181,182],topspace=[25,26,26,26],bottom=[34,34,34,34],
          left=[45,44,45,45],right=[11,13,12,12])
    a,b,c,d=f.ax
    pr=source(f,'b','displacement/formal/profiles','displacement',lambda x:cc(x,stage='primary'))
    keys1=[('On straight',ORG,'o',False),('On guided',VIO,'D',False),('Shared',GRN,'s',True)]
    keys2=[('Nominal',GREY,'D',False),('Fixed section',ORG,'s',True),('Adjusted',GRN,'o',False)]
    for j,h in enumerate(H):
        st=source(f,'a',f'equal_observations/primary/{h}/static',f'static_{h}',lambda x:cc(x,calibration='fe'))
        u=cc(st,profile=0).iloc[0];v=cc(st,profile=1).iloc[0]
        assert max(abs(u.Caa/v.Caa-1),abs(u.Cta/v.Cta-1),abs(u.beta/v.beta-1))<1.e-10
        pts(a,v.Caa*1e9,v.Cta*1e9,None,ORG,'o',7.6,False)
        pts(a,u.Caa*1e9,u.Cta*1e9,None,VIO,'D',3.45,True,6)
        label(a,u.Caa*1e9+(2.1 if j<3 else -2.2),u.Cta*1e9,HT[j]+' m',INK,'left'if j<3 else'right',s=9.3)
        co,m,l=HC[j];z=cc(pr,tip=h/100)
        curve(b,z.x_m,z.change_nmN,HT[j],co,l,m,(j*43+41,165),sz=3.95)
        tr=source(f,'c',f'equal_observations/primary/{h}/transfer')
        for i in [0,1]:
            r=cc(tr,method=0,owner=i,receiver=1-i).iloc[0]
            interval(c,j+.195*(i-1),r.loss_low_pct,r.loss_high_pct,*keys1[i][1:])
        interval(c,j+.195,*shared(opt(f,'c',h,'primary')),*keys1[2][1:])
        for i,k in enumerate(['integral','length','area']):
            interval(d,j+.195*(i-1),*shared(opt(f,'d',h,k)),*keys2[i][1:])
    axes(a,'Self compliance (nm/N)','Cross compliance (nm/N)',(6.,61.),(403,556),range(10,61,10),[420,450,480,510,540])
    top(a,2,[key('Straight',ORG,'none','o',False,sz=6.95),key('Guided',VIO,'none','D',True,sz=4.)],handlelength=1.12)
    dash(b,0);axes(b,XS,'Displacement difference (nm/N)',(-1,62.75),(-30.,27.),range(0,61,10),[-30,-20,-10,0,10,20])
    curve_key(b)
    for ax,yl,y,tick,k in [(c,'Peak loss (%)',.335,np.arange(0,.31,.05),keys1),(d,YL,.405,np.arange(0,.405,.1),keys2)]:
        at(ax,yl,(.0,y),tick);dash(ax,.1);legend(ax,k)
    f.finish()

def f21():
    f=Sheet('21',h=[181,184],topspace=26,left=[44,44,44,44],right=[11,12,12,12],bottom=34)
    a,b,c,d=f.ax
    u=source(f,'a','displacement/exchange/envelopes','spatial',lambda q:cc(q,stage='primary'))
    s=source(f,'b c d','displacement/exchange/branches','placements',lambda q:cc(q,stage='primary'))
    w=source(f,'a b c d','displacement/exchange/critical','critical',lambda q:cc(q,stage='primary')).iloc[0]
    for j,(k,lab,col,m,ls) in enumerate([('clean','0%',SKY,'o','-'),('at_switch',f'{w.eps_pct:.4f}%',GRN,'D','--'),('cap','5%',ORG,'s','-.')]):
        g=cc(u,choice=k)
        curve(a,g.x_m,g.minimum_signed_nmN,lab,col,ls,m,(55+j*42,190),sz=3.95)
    dash(a,0)
    lo,hi=u.minimum_signed_nmN.min(),u.minimum_signed_nmN.max()
    axes(a,XS,'Signed half gap (nm/N)',(-1.,62.6),(min(-29.,lo-1.),12.),range(0,61,10),[-25,-20,-15,-10,-5,0,5,10])
    top(a,3,columnspacing=1.14,handlelength=1.67)
    mark(b,w.eps_pct,LIGHT);dash(b,0)
    for j,(key0,txt,col,m,ls)in enumerate([('outer','Outer',SKY,'o','-'),('inner','Inner',GRN,'s','--')]):
        curve(b,s.eps_pct,s[key0+'_signed_nmN'],txt,col,ls,m,(2+4*j,9),sz=3.9)
        z=s.loc[s.eps_pct<=w.eps_pct+1.e-10]if j==0 else s.loc[s.eps_pct>=w.eps_pct-1.e-10]
        curve(c,z.eps_pct,z[key0+'_m'],txt,col,ls,m,(1,6),sz=4.)
        pts(c,w.eps_pct,w[key0+'_m'],None,col,m,4.8,True)
    pts(b,w.eps_pct,w.half_gap_nmN,None,INK,'D',5.,True)
    axes(b,XF,'Best signed half gap (nm/N)',(-.09,5.10),(-4.25,11.6),range(6),range(-4,11,2))
    top(b,2,handlelength=1.9)
    mark(c,w.eps_pct,LIGHT)
    axes(c,XF,'Optimal station (m)',(-.09,5.10),(24,58.),range(6),range(25,56,5))
    top(c,2,handlelength=1.9)
    for j,(k,txt,col,m,ls)in enumerate([('adjustable','Adaptive',INK,'D','-'),('fixed_clean',f'{w.nominal_m:.2f} m',SKY,'o','--'),('fixed_robust',f'{w.robust_m:.2f} m',GRN,'s','-.')]):
        curve(d,s.eps_pct,s[k+'_nmN'],txt,col,ls,m,(j*3+1,10),sz=3.9,lw=1.68 if j==0 else 1.13)
    axes(d,XF,YA,(-.09,5.10),(-.45,11.6),range(6),range(0,11,2))
    top(d,3,columnspacing=1.,handlelength=1.6)
    f.finish()

def heat(ax,values,xt,yt,unit):
    ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=3);ax.grid(False)
    n,m=values.shape
    for i,row in enumerate(values):
        for j,v in enumerate(row):
            col=face(GRN,.018+.955*np.sqrt(v/unit))
            ax.add_patch(Rectangle((j-.495,i-.495),.99,.99,fc=col,ec=WHITE,lw=.55))
            label(ax,j,i,str(int(v)),WHITE if v/unit>.63 else ink_for(col),'center',s=9.7)
    axes(ax,XL,'',(-.5,m-.5),(n-.5,-.5),range(m),range(n),xt,yt)

def fS27():
    f=Sheet('S27',h=[175,201],topspace=[22,22,30,30],bottom=[36,36,35,35],
            left=[65,74,43,45],right=[14,14,14,14])
    a,b,c,d=f.ax
    s=source(f,'a','equal_observations/design_primary/single')
    t=source(f,'b d','equal_observations/design_primary/attempts')
    u=source(f,'c d','equal_observations/design_primary/station_pairs')
    sel=source(f,'c d','equal_observations/design_primary/selected')
    ca=[];cb=[]
    for h in H:
        y=cc(s,tip=h/100)
        kind=np.select([y.matched==0,y.distinct==0,y.same_side==0,y.within==0],[0,1,2,3],default=4)
        ca.append(np.bincount(kind,minlength=5))
        y=cc(t,tip=h/100)
        cb.append([(y.status==r).sum()for r in ['start_geometry','geometry','angle','eligible']])
    assert np.array(ca).sum()==72 and np.array(cb).sum()==18972
    heat(a,np.array(ca).T,HT,['Residual','Straight','Side','Size','Eligible'],18)
    heat(b,np.array(cb).T,HT,['Initial size','Final size','Slope','Eligible'],4734)

    x=sorted(set(u.x1)|set(u.x2));idx={q:j+1 for j,q in enumerate(x)}
    g=u.groupby(['x1','x2']).sum(numeric_only=True)['count']
    c.grid(False)
    for (xi,yi),v in g.items():
        col=face(SKY,.065+.9*(v/float(g.max()))**.8)
        c.add_patch(Rectangle((idx[xi]-.47,idx[yi]-.47),.94,.94,ec=WHITE,fc=col,lw=.35))
    for xi,yi in set(zip(sel.x1,sel.x2)):
        c.add_patch(Rectangle((idx[xi]-.47,idx[yi]-.47),.94,.94,ec=ORG,fc='none',lw=1.26))
    axes(c,'First guide index','Second guide index',(.34,17.75),(1.27,18.67),[1,4,7,10,13,16],[2,6,10,14,18])
    top(c,4,[Patch(fc=face(SKY,.065+.9*(v/34.)**.8),ec=ICE,label=str(v))for v in [0,17,34]]+
        [Patch(fc=WHITE,ec=ORG,label='Selected')],columnspacing=.97,handlelength=1.)


    for j,(h,(col,m,ls)) in enumerate(zip(H,HC)):
        y=cc(u,tip=h/100);q=y.loc[y['count']>0].sort_values('best_gap')
        xvals=j+np.linspace(-.277,.277,len(q))
        curve(d,xvals,q.best_gap,None,col,'-',lw=1.33)
        pts(d,xvals[-1],cc(sel,tip=h/100).gap.iloc[0],None,col,m,5.65,True)
    at(d,'Relative port distance',(-.025,.75),[0,.15,.3,.45,.6,.75])
    top(d,2,[key('Feasible pairs',GREY),key('Selected',INK,'none','o',True)],columnspacing=1.23,handlelength=1.56)
    f.finish()

def fS28():
    f=Sheet('S28',h=[185,185],topspace=[25,25,26,26],bottom=35,left=[46,46,49,45],right=[12,12,12,12])
    a,b,c,d=f.ax
    z=source(f,'a b c','equal_dynamics/primary/response','terms',lambda q:cc(q,tip=.15,speed=1.27))
    x=z.omega
    def mag(k):return np.hypot(z[k+'_re_nmN'],z[k+'_im_nmN'])
    for name,ax,yr,y in [('cross',a,(.025,204.),'Cross difference (nm/N)'),('self',b,(.0016,8.2),'Self difference (nm/N)')]:
        tens(ax)
        for i,(t,lab,col,m,ls)in enumerate([('diff','Total',INK,'o','-'),('inertia','Dynamic',SKY,'s','--'),('rotation','Rotation',ORG,'^','-.')]):
            curve(ax,x,mag(name+'_'+t),lab,col,ls,m,(i*37+21,116),sz=3.9,lw=1.32 if i==0 else 1.04)
        axes(ax,XFR,y,(4.94,9.06),yr,range(5,10))
        top(ax,3,columnspacing=.95,handlelength=1.46)
    tens(c)
    for i,(t,lab,col,m,ls) in enumerate([('total','Total',INK,'o','-'),('cross_effect','Cross',GRN,'D','--'),('self_effect','Self',VIO,'^','-.')]):
        curve(c,x,mag(t),lab,col,ls,m,(i*31+23,118),sz=4.,lw=1.36 if i==0 else 1.12)
    axes(c,XFR,'Complex response gap (nm/N)',(4.94,9.06),(.105,16000.),range(5,10))
    top(c,3,handlelength=1.56,columnspacing=1.)
    q=source(f,'d','equal_dynamics/primary/transfer')
    for i,(h,(col,m,ls)) in enumerate(zip(H,HC)):
        u=cc(q,tip=h/100)

        pts(d,np.arange(4)+.154*(i-1.5),u.distance_nmN,None,col,m,4.3,True)
    axes(d,XOM,'Largest sampled gap (nm/N)',(-.45,3.45),(100,1300),range(4),[200,400,600,800,1000,1200],['0','0.75','1.00','1.27'])
    top(d,4,[key(t+' m',col,'none',m,True)for t,(col,m,ls)in zip(HT,HC)],handlelength=.75,columnspacing=.95)
    f.finish()

def fS29():
    f=Sheet('S29',h=[186,185],topspace=[26,33,26,26],left=[44,44,44,44],right=10,bottom=34)
    a,b,c,d=f.ax
    regimes=['integral','mass','stiffness','length','area']
    codes=[('Nominal',GREY,'D',False),('Mass only',SKY,'^',True),('Stiffness only',VIO,'v',True),
           ('Fixed section',ORG,'s',True),('Adjusted',GRN,'o',False)]
    for j,h in enumerate(H):
        z=source(f,'a',f'exact_control/length/{h}/static')
        for i,(col,m)in enumerate([(VIO,'D'),(ORG,'o')]):
            pts(a,j+.116*(2*i-1),1000*(cc(z,profile=i).path_m.iloc[0]-61.5),None,col,m,4.9,True)
        for i,stage in enumerate(regimes):
            tight=(h==60 and i in (2,3))
            use='b c'if i<3 else'b'
            r=opt(f,use+(' d'if tight else''),h,stage)
            diff=cc(r,owner=0).k_kNm.iloc[0]-cc(r,owner=1).k_kNm.iloc[0]
            title,col,m,filled=codes[i]
            pts(b,j+.15*(i-2),diff,None,col,m,4.6,filled)
            if i in (0,1,2):interval(c,j+.204*(i-1),*shared(r),col,m,filled)
            if tight:
                base='length_effect'if i==2 else'exact_control'
                raw=source(f,'d',f'{base}/{stage}/{h}/optimum')
                for k,v in enumerate([raw,r]):
                    lo,hi=shared(v);z=k+.137*(-1 if i==2 else 1)
                    d.plot([z,z],[lo,hi],color=col,lw=1.25,zorder=4)
                    d.plot([z,z],[lo,hi],color=col,marker='_',ls='none',ms=9.,mew=1.25,zorder=5)
    dash(b,0.)
    at(a,'Length beyond span (mm)',(-8.,164.),[0,30,60,90,120,150])
    legend(a,[('Guided',VIO,'D',True),('Straight',ORG,'o',True)])
    at(b,'Stiffness difference (kN/m)',(-2.7,9.5),range(-2,9,2))
    legend(b,codes,3)
    dash(c,.1);dash(d,.1)
    at(c,YL,(0.,.405),np.arange(0,.405,.1))
    legend(c,codes[:3])
    axes(d,'Bound calculation',YL,(-.46,1.46),(.09485,.10165),[0,1],
         np.arange(.095,.1015,.001),['Initial','Tightened'])
    top(d,2,[key(codes[i][0]+(' (left)' if i==2 else ' (right)'),codes[i][1],'-')for i in [2,3]],handlelength=1.35)
    f.finish()

def fS30():
    f=Sheet('S30',h=[180,185],topspace=[25,26,26,26],left=[45,45,45,45],right=12,bottom=34)
    a,b,c,d=f.ax
    ranks=source(f,'c d','displacement/formal/jacobian','local_rank',lambda x:cc(x,stage='primary'))
    stages=[('384',SKY,'o',False),('576',VIO,'s',False),('Integral',GRN,'D',True)]
    for j,h in enumerate(H):
        for i,k in enumerate(['primary','refined']):
            u=source(f,'a',f'equal_observations/{k}/{h}/calibration')
            fe=cc(u,calibration='fe').iloc[0]
            pts(a,j+.2*(i-1),fe.max_static_integral_mismatch*1.e6,None,*stages[i][1:3],4.6,False)
        frozen=cc(u,calibration='frozen').iloc[0]
        pts(a,j+.2,1.e6*max(abs(frozen.defect_self),abs(frozen.defect_cross)),None,GOLD,'^',4.8,True)
        for i,k in enumerate(['primary','refined','integral']):
            interval(b,j+.205*(i-1),*shared(opt(f,'b',h,k)),*stages[i][1:])
        for i,(col,m)in enumerate([(VIO,'D'),(ORG,'o')]):
            z=cc(ranks,tip=h/100,side=i).iloc[0]
            pts(c,j+.115*(i*2-1),z.tangent_sensitivity,None,col,m,4.7,True)
            pts(d,j+.115*(i*2-1),z.four_rank_fraction,None,col,m,4.7,True)
    at(a,'Relative static mismatch (ppm)',(-2.,55.),np.arange(0,51,10))
    legend(a,stages[:2]+[('Frozen',GOLD,'^',True)])
    at(b,YL,(.025,.161),[.04,.06,.08,.10,.12,.14,.16])
    dash(b,.1);legend(b,stages)
    at(c,'Tangent sensitivity (nm/N per m)',(-1.,31.),range(0,31,5))
    tens(d);at(d,'Singular value ratio',(.00095,.051))
    for ax in (c,d):legend(ax,[('Guided',VIO,'D',True),('Straight',ORG,'o',True)])
    f.finish()

def native():
    for n,dep in [('15',['guided_routes/primary/turn/geometry']),
          ('19',[f'equal_observations/primary/{h}/geometry'for h in H])]:
        dest=figroot()/f'Figure_{n}'
        (dest/'data').mkdir(parents=True,exist_ok=True)
        records=[]
        for i,src in enumerate(dep):
            path=RUN/(src+'.csv');out=dest/'data'/(f'h{H[i]}.csv'if n=='19'else'turn.csv')
            shutil.copyfile(path,out)
            with out.open(encoding='utf-8-sig')as fp:count=sum(1 for r in csv.DictReader(fp))
            records.append([('abcd'[i]if n=='19'else'a b c d'),out.name,count,src+'.csv',sha(path),sha(out)])
        pd.DataFrame(records,columns='panels data n source source_sha data_sha'.split()).to_csv(
            dest/'data_sources.csv',index=False,lineterminator='\n')

if __name__=='__main__':
    RUN=Path(sys.argv[1]).resolve()if len(sys.argv)>1 else BASE
    setup(RUN)
    nameset={'20':f20,'21':f21,'S27':fS27,'S28':fS28,'S29':fS29,'S30':fS30,'native':native}
    for fig in (sys.argv[2:] or nameset):nameset[fig]()

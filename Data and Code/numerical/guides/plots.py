from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'plots'))
from style import *



cases=[('apex','Apex',GOLD,'^'),('stations','Stations',INK,'s'),('turn','Late turn',VIO,'D')]
names=[r[1]for r in cases]
def grab(f,category,plate,name,panels,key=None):
    path=RUN/'guided_routes'/category
    if key:path=path/key
    path=path/(name+'.csv')
    table0=pd.read_csv(path,dtype=str)
    for col in table0:
        try:table0[col]=table0[col].astype(float)
        except ValueError:pass
    target=f.source/(plate+'.csv')
    table0.to_csv(target,index=False,float_format='%.17g',lineterminator='\n')
    f.prov.append(dict(panels=panels,data=target.name,n=len(table0),source=path.relative_to(RUN).as_posix(),
             source_sha=sha(path),data_sha=sha(target)))
    return table0

def field(f,case,file,pane,set0='primary'):
    return grab(f,set0,case+'_'+set0+'_'+file,file,pane,key=case)
def range_bar(ax,u,lo,hi,col,sy,size=4.7,filled=True,hor=False,z=5):
    mid=.5*(hi+lo)
    flag=dict(xerr=.5*(hi-lo))if hor else dict(yerr=.5*(hi-lo))
    assert hi>=lo
    ax.errorbar(*((mid,u)if hor else (u,mid)),**flag,ls='none',fmt=sy,ms=size,
            mec=col,color=col,mfc=col if filled else WHITE,elinewidth=1.0,capsize=2.65,mew=.98,zorder=z)
def keys():
    return [key(t,col,'none',m,True)for _,t,col,m in cases]
def common(choices):
    t=pick(choices,owner=2).iloc[0]
    return 100*(t.lower-1.),100*(t.upper-1.)
def categories(ax,x,yl,yr,ticks=None):
    axes(ax,x,yl,(-.42,2.42),yr,range(3),ticks,names)
def points_in_groups(ax,series,legend,code,yaxis,xtitle='',lim=None,ticks=None,filled=None):
    if filled is None:filled=[i!=1 for i in range(len(code))]
    for j,r in enumerate(series):
        for i,(col,m,lbl)in enumerate(code):
            lo,hi=r[i]
            range_bar(ax,j+.17*(i-.5*(len(code)-1)),lo,hi,col,m,4.4,filled[i])
    categories(ax,xtitle,yaxis,lim,ticks)
    top(ax,legend,[key(lab,col,'none',m,filled[i])for i,(col,m,lab)in enumerate(code)],
        dx=-4,handlelength=.86,columnspacing=1.15)

def f16():
    f=Sheet(16,h=[183,179],topspace=[25,27,26,25],bottom=[34,34,32,34],
            left=[45,44,45,43],right=[10,10,10,12])
    a,b,c,d=f.ax
    inv=grab(f,'inverse','inversion','inversion','a b','all')
    for mw,col,m,ls in [(5,SKY,'o','-'),(10,ORG,'^','--')]:
        z=pick(inv,MW=mw,div=8,model='FE')
        curve(a,z.tip_projected,z.Caa*1e9,str(mw)+' MW',col,ls,m,(1 if mw==5 else 4,6),sz=4.15)
    axes(a,'Projected tip offset (m)','Cable flexibility (nm/N)',(-.04,1.89),(-10,435),[0,.4,.8,1.2,1.6],[0,100,200,300,400])
    top(a)


    row0=pick(inv,MW=5,div=8,model='FE').iloc[0]
    x=np.linspace(21.,25.4,151)
    B=np.sqrt(row0.Caa/row0.tt)
    tail=(x*1e-9-B*B*row0.tt)
    h=tail/(B*row0.tz+np.sqrt((B*row0.tz)**2+row0.zz*tail))
    curve(b,x,(B*row0.tt+h*row0.tz)*1e9,'Straight',ORG,'--',lw=1.14)
    for i,(case,txt,col,m)in enumerate(cases):
        q=field(f,case,'static','b')
        X=q.Caa*1.e9;Y=q.Cta*1.e9
        b.vlines(X.iloc[0],Y.iloc[1],Y.iloc[0],colors=col,lw=1.08)
        pts(b,X.iloc[0],Y.iloc[0],txt,col,m,5.2,True)
        pts(b,X.iloc[1],Y.iloc[1],None,ORG,'o',4.5)
        z=field(f,case,'optimum','c d')
        for j,(co,sy)in enumerate([(VIO,'D'),(ORG,'o'),(GRN,'s')]):
            r=pick(z,owner=j).iloc[0]
            pts(c,i+(j-1)*.18,r.k_kNm,None,co,sy,5.,j!=1)
        xx=field(f,case,'readout','d').iloc[0].equal_pct
        lo,hi=common(z)
        range_bar(d,xx,lo,hi,col,m)
        label(d,xx+.17 if i<2 else xx-.17,(lo+hi)/2 if i else .078,f'{xx:.4f}%',col,'left'if i<2 else'right',s=9.)
    axes(b,'Cable flexibility (nm/N)','Cross flexibility (nm/N)',(21,25.4),(451,545),[21,22,23,24,25],[460,480,500,520,540])
    top(b,4,handles=[key('Straight',ORG,'--','o'),*keys()],dx=-9,handlelength=1.06,columnspacing=.86)
    categories(c,'',YSK,(261,316),[265,275,285,295,305,315])
    top(c,3,[key('Guided',VIO,'none','D',True),key('Straight',ORG,'none','o'),
        key('Shared',GRN,'none','s',True)],handlelength=.88,columnspacing=1.18)
    dash(d,.1,GREY)
    d.set_yscale('log');d.yaxis.set_minor_locator(ticker.NullLocator())
    axes(d,'Contact error per reading (%)','Minimax loss (%)',(0,3.65),(.056,1.42),
         [0,.5,1.,1.5,2.,2.5,3.,3.5],[.07,.1,.2,.4,.6,1.],None,['0.07','0.10','0.20','0.40','0.60','1.00'])
    top(d,3,keys(),handlelength=.93)
    f.finish()

def f17():
    f=Sheet(17,h=[182,180],left=[48,45,46,50],right=[11,13,10,13],topspace=[25,25,26,36],bottom=[34,34,33,34])
    a,b,c,d=f.ax
    bounds=grab(f,'identification','contact','contact','a b c d')
    lines=grab(f,'identification','intervals','intervals','a b')
    for i,(case,txt,col,m) in enumerate(cases):
        z=pick(bounds,case=case,variant='primary')
        prv=pick(z,noisy='joint').iloc[0]
        s=pick(lines,case=case)
        q=field(f,case,'static','d')
        nominal=pick(q,profile=1).iloc[0]
        e=s.pct*.01
        lo=prv.blade_ta*1e9*(1-e);high=s.high_cross*1e9*(1+e)
        ls=['-.','--','-'][i]
        if case=='stations':
            ok=s.pct<=1.6
            curve(a,s.pct[ok],lo[ok],'Guided lower',INK,'-','s',(3,12),sz=4.1,filled=True)
            curve(a,s.pct[ok],high[ok],'Straight upper',ORG,'--','o',(8,13),sz=4.3)
            mark(a,prv.relative_pct,GREY)
            pts(a,prv.relative_pct,prv.common_ta*1.e9,None,GRN,'D',5.,True)
            label(a,.055,.885,'Stations',INK,relative=True,s=9.35)
        curve(b,s.pct,lo-high,txt,col,ls,m,([3,15,25][i],34),sz=4.05)
        pts(b,prv.relative_pct,0,None,col,m,5.45,True)
        vals=[pick(z,noisy=k).iloc[0].relative_pct for k in ['modal','self','cross','joint']]
        pts(c,np.arange(4)+.18*(i-1),vals,txt,col,m,5.1,True)
        u=[nominal.root_m,prv.root_offset_m];v=[nominal.tip_m,prv.tip_offset_m]
        curve(d,u,v,txt,col,'-',lw=1.06)
        pts(d,u[0],v[0],None,col,m,5.3)
        pts(d,u[1],v[1],None,col,m,5.35,True)
    axes(a,'Error in each observable (%)','Cross reading (nm/N)',(-.02,1.63),(461,486),[0,.4,.8,1.2,1.6],[465,470,475,480,485])
    top(a,2,columnspacing=1.)
    dash(b,0)
    axes(b,'Error in each observable (%)','Reading gap (nm/N)',(-.04,4.04),(-71,74),[0,1,2,3,4],[-60,-30,0,30,60])
    top(b,3,handlelength=1.43,columnspacing=1.)
    tens(c)
    axes(c,'Uncertain observable','First contact error (%)',(-.5,3.5),(.24,57),range(4),None,['Modal','Self','Cross','All three'])
    top(c,3,handlelength=.9,columnspacing=1.16)
    axes(d,'Root offset (m)','Tip offset (m)',(1.045,1.165),(.298,.348),[1.05,1.08,1.11,1.14,1.16],[.30,.31,.32,.33,.34])
    top(d,3,[keys()[0],key('Matched',GREY,'none','o'),keys()[1],key('At contact',GREY,'none','o',True),keys()[2]],
        dx=-5,handlelength=.95,columnspacing=1.25)
    f.finish()

def fS23():
    f=Sheet('S23',h=[180,183],left=[43,45,44,45],right=12,topspace=[24,25,26,26],bottom=34)
    a,b,c,d=f.ax
    b.set_yscale('asinh',linear_width=2.e-6)
    for i,(case,txt,col,m) in enumerate(cases):
        profiles=field(f,case,'geometry','a b')
        g=pick(profiles,profile=0)
        ls=['-.','--','-'][i]
        curve(a,g.eta,g.e_m,txt,col,ls,m,1 if i!=1 else 3,sz=4.25,filled=True)
        z=g.iloc[1:-1]
        b.vlines(z.eta,np.zeros(len(z)),100*z.resultant,color=col,lw=.92)
        pts(b,z.eta,100*z.resultant,txt,col,m,3.85 if i<2 else 4.55,True)
        stat=field(f,case,'static','c d')
        row=pick(stat,profile=0).iloc[0]
        for view,ax in [('noproj',c),('drop_moment',d)]:
            h=[row[view+'_'+j+('_change' if view=='noproj'else'')]*100 for j in ['beta','aa','ta']]
            for j,v in enumerate(h):
                col2=GRN if v>0 else ORG

                sc=.31 if ax is c else 1.20
                bg=face(col2,.055+.935*np.sqrt(min(1.,abs(v)/sc)))
                ax.add_patch(Rectangle((j-.494,i-.494),.988,.988,ec=WHITE,fc=bg,lw=.55))
                label(ax,j,i,format(v,'+.4f').replace('-','−'),ink_for(bg),'center',s=9.6)
    axes(a,'Span fraction','Guide offset (m)',(-.025,1.025),(-.055,1.08),np.linspace(0,1,6),[0,.2,.4,.6,.8,1.])
    top(a,3,columnspacing=.98,handlelength=1.35)
    axes(b,'Guide position along span','Force / tension (%)',(-.02,1.02),(-2.3e-6,36.),np.linspace(0,1,6),
             [0,1e-5,1e-4,1e-3,1e-2,.1,1.,10.],None,['0','10⁻⁵','10⁻⁴','10⁻³','10⁻²','0.1','1','10'])
    b.yaxis.set_minor_locator(ticker.NullLocator())
    top(b,3,columnspacing=1.0,handlelength=1.)
    for ax,txt in [(c,'Projection'),(d,'Guide moment')]:
        axes(ax,txt+' omitted, change (%)','',(-.5,2.5),(2.5,-.5),range(3),range(3),['Modal','Self','Cross'],names)
        ax.grid(False);ax.spines[:].set_visible(False);ax.tick_params(length=0,pad=3.)
    f.finish()

def fS24():
    f=Sheet('S24',h=[181,183],left=[44,46,44,48],right=[11,11,10,13],topspace=[26,26,26,26],bottom=33)
    a,b,c,d=f.ax
    aa,bb,cc,dd=[],[],[],[]
    for i,(case,txt,col,m)in enumerate(cases):
        rec=field(f,case,'transfer','a b')
        def loss(method,x,y=None):
            u=pick(rec,method=method)
            if y is not None:z=pick(u,owner=x,receiver=y)
            else:z=u.loc[u.owner==u.receiver]
            return z.loss_low_pct.max(),z.loss_high_pct.max()
        aa.append([loss(0,0,1),loss(0,1,0)])
        bb.append([loss(v,None) for v in (7,11)])
        lo,hi=common(field(f,case,'optimum','c d'))
        ll=common(field(f,case,'optimum','c d','length'))
        q=field(f,case,'optimum','d','check')
        cc.append([(lo,hi),ll])
        subs=[ll,common(pick(q,variant='refined')),common(pick(q,variant='continuous'))]
        dd.append([(l-hi,u-lo)for l,u in subs])
    points_in_groups(a,aa,2,[(ORG,'o','Guided to straight'),(VIO,'D','Straight to guided')],
        'Transfer loss (%)',lim=(-.06,2.38),ticks=[0,.5,1.,1.5,2.],filled=[False,False])
    points_in_groups(b,bb,2,[(MOM,'o','M7'),(MESH,'s','M11')],
        'Worst individual loss (%)',lim=(-.0015,.038),ticks=[0,.01,.02,.03])
    dash(c,.1)
    c.set_yscale('log');c.yaxis.set_minor_locator(ticker.NullLocator())
    points_in_groups(c,cc,2,[(GREY,'D','Nominal length'),(ORG,'s','Actual length')],
        'Minimax loss (%)',lim=(.055,1.5),ticks=[.07,.10,.20,.40,.60,1.],filled=[False,True])
    c.set_yticklabels(['0.07','0.10','0.20','0.40','0.60','1.00'])
    dash(d,0)
    points_in_groups(d,dd,3,[(ORG,'s','Length'),(VIO,'s','Refined'),(GRN,'D','Integral')],
        'Change (percentage points)',lim=(-.15,.025),ticks=[-.14,-.10,-.06,-.02,0])
    f.finish()

def fS25():
    f=Sheet('S25',h=[181,183],left=[46,45,46,45],right=[12,13,11,13],topspace=[25,26,34,34],bottom=[34,34,34,35])
    a,b,c,d=f.ax
    for ax in f.ax:tens(ax)
    for i,(case,txt,col,m)in enumerate(cases):
        fd=field(f,case,'length_difference','a')
        w=fd.groupby('h').scaled_error.max()

        assert np.allclose(w.index,[1e-5,1e-4,1e-3])
        pts(a,np.arange(3)+.145*(i-1),w.values,txt,col,m,4.9,True)
        sta=field(f,case,'static','b')
        sta2=field(f,case,'static','b','check')
        r=pick(sta2,variant='frozen')
        ab=[sta.rel_aa.max(),r.rel_aa.max(),sta.rel_ta.max(),r.rel_ta.max()]
        pts(b,np.arange(4)+.19*(i-1),ab,txt,col,m,4.7,True)
        tab=field(f,case,'nodal','c','check')
        for j in (0,1):
            z=pick(tab,route=j).sort_values('omega')
            pts(c,np.arange(3)+.121*(i*2+j-2.5),z.rel_error,None,col,m,4.7,j==0)
        tests=field(f,case,'refinement','d','check')
        wd=[pick(tests,variant=v).max_deviation.max()for v in ['harmonics','frozen','refined','continuous']]
        pts(d,np.arange(4)+.19*(i-1),wd,txt,col,m,4.7,True)
    axes(a,'Perturbation amplitude','Scaled length error',(-.45,2.45),(4e-10,1.1e-6),range(3),None,['10⁻⁵','10⁻⁴','10⁻³'])
    top(a,3,handlelength=.97,columnspacing=1.18)
    axes(b,'Observable and element count','Relative static error',(-.43,3.43),(2.2e-7,1.1e-4),range(4),None,
        ['Self 384','Self 576','Cross 384','Cross 576'])
    top(b,3,handlelength=.97,columnspacing=1.18)
    axes(c,XFR,'Relative gain error',(-.53,2.53),(1.3e-9,4.1e-7),range(3),None,['5.33','6.84','7.61'])
    top(c,3,[keys()[0],key('Guided',GREY,'none','o',True),keys()[1],key('Straight',GREY,'none','o'),keys()[2]],
        dx=-4,handlelength=.95,columnspacing=1.25)
    axes(d,'Model change','Relative peak difference',(-.43,3.43),(4e-7,4.9e-5),range(4),None,
        ['Harmonics','Frozen','Refined','Integral'])
    top(d,3,handlelength=.97,columnspacing=1.18)
    f.finish()

if __name__=='__main__':
    RUN=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else BASE
    setup(RUN)
    nameset={'16':f16,'17':f17,'S23':fS23,'S24':fS24,'S25':fS25}
    for fig in (sys.argv[2:] or nameset):nameset[fig]()

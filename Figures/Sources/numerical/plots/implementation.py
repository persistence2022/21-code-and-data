from positive import *
from matplotlib.patches import Rectangle,Patch

names=('n576_H8_load0','n576_H8_load100','n576_H8_load500')
forces=('0','26.39','131.95')
routes=(('P',SKY,'o'),('Q',VIO,'D'))
def one(df,**criteria):
    for key,value in criteria.items():df=df[df[key]==value]
    if len(df)!=1:raise ValueError((criteria,len(df)))
    return df.iloc[0]

def commands(w):
    setup(w/'run')
    sheet=Sheet('S47',h=[186,185],topspace=23,left=[43,41,45,43],
                right=[11,12,10,13],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    z=take(sheet,w,'sharpen_results','cases','a','references')
    v=take(sheet,w,'setpoint_results','cases','bc','settings')
    y=take(sheet,w,'implementation_results','cases','cd','commands')
    ref=take(sheet,w,'peak_results/'+names[0],'denominators','c','peaks')
    base=one(ref,path=0).low
    axes(a,'Initial tension (kN)','Excess minus target (ppm)',(-.49,2.49),(-2.32,.53),
        range(3),np.arange(-2.,.51,.5),forces)
    dash(a,0.)
    for j,name in enumerate(names):
        row=one(z,case=name)
        for h,(mode,col,m) in enumerate([('before',GREY,'s'),('after',GRN,'o')]):
            left,right=(row[mode+'_'+suffix+'_pct']*1.e4-1.e3 for suffix in ('low','high'))
            bracket(a,j+(h-.5)*.26,left,right,col,m,True,.051)
            pts(a,[j+(h-.5)*.26],[right],None,col,m,4.4,True)
    top(a,2,[key(t,u,'none',p,True) for t,u,p in [('Initial',GREY,'s'),('Refined',GRN,'o')]],handlelength=1.2)


    part=v[(v.case==names[0])&(v.source_method==22)&(v.operation.isin(['offset','q4']))]
    axes(b,'Stiffness change (%)','Damping change (%)',(-1.5,1.5),(-1.5,1.5),
         [-1,0,1],[-1,0,1],['−0.1','0','+0.1'],['−0.1','0','+0.1'])
    b.grid(False)
    for sp in b.spines.values():sp.set_visible(False)
    b.tick_params(length=0,pad=3.)
    for r in part.itertuples():
        i,j=r.perturb_k_permille,r.perturb_d_permille
        assert r.common_decision in ('pass','exceeds')
        route='P'if r.P_low>r.Q_high else'Q'if r.Q_low>r.P_high else'P / Q'
        fail=r.common_decision=='exceeds'
        rect=Rectangle((i-.49,j-.477),.98,.954,facecolor=WARM if fail else PALE,
                       edgecolor=ORG if fail else ICE,lw=.9 if fail else .35,zorder=1)
        b.add_patch(rect)
        label(b,i,j+.16,route,ORG if fail else INK,'center',s=9.3,weight='bold')
        label(b,i,j-.17,format(1.e4*r.common_high_pct,'.1f'),INK,'center',s=10.1)
    top(b,3,[key('Peak excess (ppm)',INK,'none')]+[Patch(label=t,facecolor=f,edgecolor=g,lw=.84)
            for t,f,g in [('Meets cap',PALE,LIGHT),('Exceeds cap',WARM,ORG)]],handlelength=1.18,columnspacing=.94)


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
    top(c,2,handlelength=1.14)
    axes(d,'Initial tension (kN)','Worst excess (%)',(-.48,2.48),(.074,.119),
         range(3),np.arange(.08,.116,.01),forces)
    dash(d,.1)
    for j,name in enumerate(names):
        shared=one(y,case=name,command='common',group='all',role=2)
        fixed=one(y,case=name,command='known',group='all',role=2)
        assert shared.cover_complete==1
        bracket(d,j-.097,shared.robust_lower_pct,shared.robust_upper_pct,ORG,'s',False,.055)
        bracket(d,j+.097,fixed.low_pct,fixed.high_pct,GRN,'o',True,.055)
    top(d,2,[key('Shared minimum',ORG,'none','|',True,sz=7.8),
             key('Path settings',GRN,'none','o',True)],handlelength=1.,columnspacing=1.2)
    sheet.finish()

def band_mark(ax,x,lo,hi,col,mark,filled=False,cap=.052,sz=3.):
    for xx,yy in [([x,x],[lo,hi]),([x-cap,x+cap],[lo,lo]),([x-cap,x+cap],[hi,hi])]:
        ax.plot(xx,yy,c=col,lw=1.04,zorder=3,solid_capstyle='butt')
    pts(ax,[x],[(lo+hi)/2],None,col,mark,sz,filled)
def channels(w):
    setup(w/'run')
    sheet=Sheet('S48',h=[185,185],topspace=23,left=[46,51,45,43],
                right=[9,13,11,13],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    data=take(sheet,w,'channel_results/'+names[0],'bands','ab','individual_bands')
    mixed=take(sheet,w,'channel_results','cases','cd','mixed_differences')
    if len(data)!=162 or len(mixed)!=8*len(names):raise ArithmeticError('Channel counts')
    for i,ax in enumerate((a,b)):
        axes(ax,'Stiffness change (%)','Peak difference on '+routes[i][0]+' (μm/N)',
             (-1.14,1.14),(-.157,.351)if i==0 else(-1.01,-.504),[-1,0,1],
             np.arange(-1,4)*.1 if i==0 else np.arange(-10,-5)*.1,['−0.1','0','+0.1'])
        if i==0:dash(a,0.)
        for v,col,m,ls,legend in [(-1,SKY,'v','--','−0.1%'),(0,INK,'s','-','0'),(1,ORG,'^','-.','+0.1%')]:
            yy=[]
            for u in [-1,0,1]:
                p=data[(data.route==i)&(data.u==u)&(data.v==v)]
                q=one(p,Omega=1.27,sector=3);r=one(p,Omega=.75,sector=1)
                other=p[~(((p.Omega==1.27)&(p.sector==3))|((p.Omega==.75)&(p.sector==1)))]
                if len(other)!=7 or other.hi.max()>=min(q.lo,r.lo):raise ArithmeticError('Channel ranking')
                yy.append((q.lo+q.hi-r.lo-r.hi)/2.)
            curve(ax,[-1,0,1],yy,legend,col,ls,m,sz=5.1,filled=(v==0))
        top(ax,4,[key('Damping',INK,'none')]+ax.get_legend_handles_labels()[0],handlelength=1.47,columnspacing=.81)


    bands=[]
    for j,row in enumerate(names):
        for h,v in enumerate((-1,1)):
            f=one(mixed,case=row,u=1,v=v,route=0)
            low,high=f.switch_low_ppm,f.switch_high_ppm
            assert (low>0. if v==-1 else high<0.)
            bands.append((j+(2*h-1)*.112,min(abs(low),abs(high)),max(abs(low),abs(high)),h))
    floor=np.floor(min(z[1]for z in bands)*5.)/5.
    ceil=np.ceil(max(z[2]for z in bands)*5.)/5.
    ticks=np.linspace(0,1,len(names))*(len(names)-1)
    axes(c,'Initial tension (kN)','Switch term magnitude (ppm)',(-.48,len(names)-.52),
         (floor-.26,ceil+.24),ticks,None,forces)
    c.yaxis.set_major_locator(ticker.MaxNLocator(nbins=5,min_n_ticks=4))
    for x,lo,hi,h in bands:
        col=ORG if h else SKY
        band_mark(c,x,lo,hi,col,'^'if h else'v',False,.062,3.2)
    top(c,2,[key(t,col,'none',m) for t,col,m in [('(+, −)',SKY,'v'),('(+, +)',ORG,'^')]],handlelength=1.1)
    axes(d,'Signs of stiffness and damping changes','Fixed channel term (ppm)',
         (-.47,3.47),(-.78,.78),range(4),np.arange(-3,4)/5.,
         ['(−, −)','(−, +)','(+, −)','(+, +)'])
    dash(d,0.)
    for j,(u,v)in enumerate(((-1,-1),(-1,1),(1,-1),(1,1))):
        for i,(name,col,m)in enumerate(routes):
            p=mixed[(mixed.route==i)&(mixed.u==u)&(mixed.v==v)]
            if len(p)!=len(names):raise ArithmeticError('Expected one case per tension')
            x=j+(2*i-1)*.097
            low,hi=p.fixed_low_ppm.min(),p.fixed_high_ppm.max()
            band_mark(d,x,low,hi,col,m,i==0,.065,2.5)
    top(d,2,[key(t,u,'none',m,t=='P')for t,u,m in routes],handlelength=1.48)
    sheet.finish()

if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if w.is_relative_to(BASE)or BASE.is_relative_to(w):raise ValueError('Use a separate workspace')
    commands(w)
    channels(w)

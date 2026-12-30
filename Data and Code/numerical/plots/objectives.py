from positive import *

forces=[(0,'0',INK,'D'),(100,'26.39',SKY,'o'),(500,'131.95',ORG,'s')]
def input_peaks(sheet,w,t,panels):
    tag='n576_H8_load'+str(t)
    return take(sheet,w,'peak_results/'+tag,'transfer',panels,'transfer_'+str(t))
def route(r,j,i):
    m=r[(r.method==20+j)&(r.receiver==i)]
    if len(m)!=1:raise ArithmeticError((i,j))
    return m.iloc[0]

def allowances(w):
    setup(w/'run')
    sheet=Sheet('S44',h=[187,183],topspace=23,left=[43,41,43,46],
                right=[11,12,11,13],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    v=take(sheet,w,'peak_results','comparison','a')
    u=take(sheet,w,'peak_results','summary','cd')
    t=input_peaks(sheet,w,0,'bc')
    f=v[v.group=='amplitude']
    x=f.amplitude_mm/1000.
    axes(a,'Reflection amplitude (m)','Peak excess (%)',(.09,1.267),(-.014,.327),x,
         np.arange(0,.31,.05),[format(m,'.2f')for m in x])
    for ticks in a.get_xticklabels():ticks.set_fontsize(8.9)
    dash(a,.1)
    curve(a,x-.015,(f.individual_low_pct+f.individual_high_pct)/2,'Individual',GRN,'-','o',filled=True)
    a.vlines(x-.015,f.individual_low_pct,f.individual_high_pct,lw=1.12,color=GRN,zorder=6)
    curve(a,x+.015,f.P_raw_high_pct,'P fit',SKY,'--','s')
    curve(a,x,f.Q_raw_high_pct,'Q fit',VIO,'-.','D')
    top(a,3,handlelength=1.65,columnspacing=1.)
    axes(b,'Excess on path P (%)','Excess on path Q (%)',(-.01,.180),(-.018,.399),
         np.arange(0,.161,.04),np.arange(0,.39,.1))
    qmax=100*(1.001*route(t,0,0).best_lo/route(t,0,1).best_hi-1)
    for ht,col,base in [(qmax,PALE,.1),(.1,MINT,0.)]:
        b.fill_between([0,.1],base,ht,color=col,ec='none',zorder=.1)
        b.plot([0,.1],[ht,ht],color=GREY,lw=.83,zorder=2,ls='--')
    b.plot([.1,.1],[0,qmax],c=GREY,lw=.83,ls='--',zorder=2)


    for j,txt,col,mar,dx,dy,al in [
        (0,'0%',GRN,'o',.0,-.041,'center'),
        (1,'50%',GOLD,'s',-.008,.030,'right'),
        (2,'100%',ORG,'D',.008,.007,'left'),
        (3,'Switch',INK,'^',.009,.024,'left'),
        (4,'P fit',SKY,'v',.009,.009,'left')]:
        px,py=[route(t,j,i).loss_high_pct for i in (0,1)]
        pts(b,[px],[py],None,col,mar,5.,j<3)
        label(b,px+dx,py+dy,txt,col,al,s=9.2)
    label(b,.05,.049,'Both limits',GRN,'center',s=9.1)
    label(b,.05,.143,'Common only',INK,'center',s=9.1)
    axes(c,'Common share (%)','Peak excess (%)',(-8,108),(-.018,.341),[0,50,100],np.arange(0,.31,.05))
    dash(c,.1)


    x=np.array([0,50,100])
    p0=route(t,0,0).best_lo
    own=[max(route(t,j,i).loss_high_pct for i in (0,1)) for j in range(3)]
    raw=[100*(max(route(t,j,i).gain_high for i in (0,1))/p0-1)for j in range(3)]
    for j in range(3):
        c.plot([x[j]-2.5,x[j]+2.5],[own[j],raw[j]],c=LIGHT,lw=1.06,zorder=2)
    pts(c,x-2.5,own,'Individual',GRN,'o',5.,True)
    pts(c,x+2.5,raw,'Common',ORG,'D',5.,False)
    top(c,2,handlelength=1.15)
    lo,hi=u.share_low.min()*100,u.share_high.max()*100
    span=hi-lo
    axes(d,'Initial tension (kN)','Critical common share (%)',(-.43,2.43),
         (lo-span*.32,hi+span*.32),np.arange(3),xlab=[i[1]for i in forces])
    linear(d.yaxis,5)
    for i,(t,_,col,m) in enumerate(forces):
        z=u[u.micro==t].iloc[0]
        y1,y2=z.share_low*100,z.share_high*100
        d.plot([i,i],[y1,y2],lw=1.3,c=col,zorder=3)
        pts(d,[i],[y1],None,col,m,5.,False)
        pts(d,[i],[y2],None,col,m,5.,True)
    top(d,2,[key(k,INK,'none','o',b) for k,b in [('Excluded',False),('Feasible',True)]],handlelength=1.05)
    sheet.finish()

def resolution(w):
    setup(w/'run')
    sheet=Sheet('S45',h=[180,185],topspace=23,left=[43,42,44,48],
                right=[12,12,12,12],bottom=[34,34,35,35])
    a,b,c,d=sheet.ax
    v=take(sheet,w,'peak_results','comparison','ab')
    q=v[v.group.str.startswith('boundary_')]
    x=np.arange(5)
    axes(a,'Beam elements / orders per side','Common excess (ppm)',(-.47,4.48),(426.,440.),
         x,np.arange(426,441,2),['384/6','576/8','576/10','768/10','Refit'])
    for i,(e,col,m) in enumerate([(760,SKY,'o'),(770,ORG,'s')]):
        part=q[q.amplitude_mm==e]
        assert len(part)==len(x)
        pts(a,x+.07*(2*i-1),part.P_raw_high_pct*1e4,format(e/1000,'.2f')+' m',col,m,5.,bool(i))
    top(a,2,handlelength=1.2)
    q=v[v.group.str.startswith('positive_')]
    ticks=['384/6','576/8','768/8','768/10']
    axes(b,'Beam elements / orders per side','Common excess (ppm)',(-.42,3.42),(648.,657.),
         np.arange(4),np.arange(648,658,2),ticks)
    for i,(t,txt,col,m,filled) in enumerate(loads):
        part=q[q.micro==t]
        assert len(part)==3+i
        xx=[ticks.index('%d/%d'%(r.n_el,r.H)) for r in part.itertuples()]
        pts(b,np.array(xx)+np.where(np.array(xx)==2,0.,.072*(2*i-1)),
                part.P_raw_high_pct*1e4,txt,col,m,5.,filled)
    legend(b)
    trial=[input_peaks(sheet,w,t,'cd')for t,_,_,_ in forces]
    order=[3,1,2,4];ticks=['Switch','50%','100%','P fit']
    for ax,f,txt in [(c,'k_kNm','Stiffness shift (kN/m)'),(d,'d_kNsm','Damping shift (kN s/m)')]:
        data=[]
        for tr in trial:
            base=route(tr,0,0)[f]
            data.append([route(tr,j,0)[f]-base for j in order])
        lo=min(0.,np.min(data));hi=max(0.,np.max(data))
        pad=(hi-lo)*.125
        axes(ax,'Applied setting',txt,(-.43,3.43),(lo-pad,hi+pad),np.arange(4),xlab=ticks)
        linear(ax.yaxis,5)
        dash(ax)
        for i,(_,txt,col,m) in enumerate(forces):
            pts(ax,np.arange(4)+.128*(i-1),data[i],txt+' kN',col,m,4.65,i!=1)
        top(ax,3,handlelength=1.05,columnspacing=.84,handletextpad=.48)
    sheet.finish()

def scales(w):
    setup(w/'run')
    sheet=Sheet('S46',h=[202,176],topspace=25,left=[41,43,49,47],
                right=[11,13,11,13],bottom=[36,36,34,34])
    a,b,c,d=sheet.ax
    env=take(sheet,w,'scale_results','envelope','a')
    e=env[env.group=='amplitude']
    assert len(e)==8
    g=take(sheet,w,'scale_results','summary','bcd')
    data=take(sheet,w,'scale_results','applied','b')
    end=.52
    xl='Relative increase on Q (%)'
    axes(a,xl,'Reflection amplitude (m)',(-.01,end+.01),(-.77,7.77),np.arange(0,.51,.1),
         np.arange(8),ylab=[format(x/1.e3,'.2f')for x in e.amplitude_mm])
    fills={GRN:GRN,LIGHT:face(LIGHT,.32),ORG:face(ORG,.59)}
    for j,r in enumerate(e.itertuples()):
        def strip(start,stop,c0):
            a.add_patch(Rectangle((start,j-.157),stop-start,.314,facecolor=fills[c0],edgecolor=c0,lw=.76,zorder=2))
        if r.region=='all':strip(0,end,GRN)
        else:
            assert r.region=='two rays'
            left,right,lo,hi=[100*(float(v)-1)for v in (r.feasible_left,r.feasible_right,
                                                       r.excluded_after,r.excluded_before)]
            assert 0<left<lo<hi<right<end
            strip(0,left,GRN);strip(right,end,GRN)
            strip(left,lo,LIGHT);strip(hi,right,LIGHT)
            strip(lo,hi,ORG)
    top(a,3,[Patch(label=t,fc=fills[z],ec=z,lw=.76)for t,z in [('Feasible',GRN),('Open',LIGHT),('Excluded',ORG)]],
        columnspacing=.82,handlelength=1.1,handletextpad=.47)
    r=g[g.micro==0].iloc[0]
    lo,hi=100*(r.switch_left_excluded-1),100*(r.switch_right_excluded-1)


    pair=data[data.micro==0][['P_high','Q_high']].to_numpy()
    knots={v/z for v in pair[:,0]for z in pair[:,1]}|{r.P_low/r.Q_low}
    x=np.unique(np.r_[np.linspace(0.,end,261),lo,hi,[100*(v-1)for v in knots if 1<v<1+end*.01]])
    scale=1+x*.01
    def values(p,q):
        return (np.maximum(p,q*scale)/np.maximum(r.P_low,r.Q_low*scale)-1)*100
    costs=np.array([values(p,q)for p,q in pair])
    assert list(data[data.micro==0].method)==[20,21,22,23,24,25]
    axes(b,xl,'Common excess (%)',(-.01,end+.01),(-.013,.388),np.arange(0,.51,.1),
         np.arange(0,.39,.1))
    b.axvspan(lo,hi,facecolor=WARM,ec='none',zorder=.11)
    dash(b,.1)
    curve(b,x,costs[4],'P fit',SKY,'--','s',[46],filled=False)
    curve(b,x,costs[0],'0% share',GRN,'-.','D',[len(x)-44],filled=False)
    curve(b,x,costs.min(axis=0),'Best of six',INK,'-','o',[int(np.argmax(costs.min(axis=0)))],filled=True)
    top(b,3,columnspacing=1.,handlelength=1.8,handletextpad=.47)
    for ax,prefix,yl in [(c,'left','Lower crossing (ppm)'),(d,'right','Upper crossing (ppm)')]:
        ff=(g['switch_'+prefix+'_feasible']-1)*1e6
        xx=(g['switch_'+prefix+'_excluded']-1)*1e6
        lim=[min(ff.min(),xx.min()),max(ff.max(),xx.max())]
        gap=np.ptp(lim)*.26
        axes(ax,'Initial tension (kN)',yl,(-.44,2.44),(lim[0]-gap,lim[1]+gap),
             np.arange(3),xlab=[i[1]for i in forces])
        linear(ax.yaxis,5)
        for i,(m,_,col,mark0)in enumerate(forces):
            assert m==g.micro.iloc[i]
            ax.plot([i,i],[ff.iloc[i],xx.iloc[i]],lw=1.4,c=col)
            pts(ax,[i],[ff.iloc[i]],None,col,mark0,5.2,True)
            pts(ax,[i],[xx.iloc[i]],None,col,mark0,5.2,False)
        top(ax,2,[key(k,INK,'none','o',f)for k,f in [('Excluded',False),('Feasible',True)]],handlelength=1.15)
    sheet.finish()

if __name__=='__main__':
    home=Path(sys.argv[1]).resolve()
    if home.is_relative_to(BASE)or BASE.is_relative_to(home):raise ValueError('Use a separate workspace')
    allowances(home)
    resolution(home)
    scales(home)

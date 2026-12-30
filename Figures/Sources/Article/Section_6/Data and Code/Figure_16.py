from Graphics import *
def route(r,j,i):
    m=r[(r.method==20+j)&(r.receiver==i)]
    if len(m)!=1:raise ArithmeticError((i,j))
    return m.iloc[0]

def draw():
    sheet=Sheet(16,h=[187,183],topspace=23,left=[43,41,43,46],
                right=[11,12,11,13],bottom=[35,35,35,35])
    a,b,c,d=sheet.ax
    v=get(sheet,'a','comparison')
    u=get(sheet,'c d','summary')
    t=get(sheet,'b c','transfer_0')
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
    outside(a,3,handlelength=1.65,columnspacing=1.)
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
         (lo-span*.32,hi+span*.32),np.arange(3),xlab=forces)
    linear(d.yaxis,5)
    for i,(t,_,col,m) in enumerate([(0,'0',INK,'D'),(100,'26.3894',SKY,'o'),(500,'131.9469',ORG,'s')]):
        z=u[u.micro==t].iloc[0]
        y1,y2=z.share_low*100,z.share_high*100
        d.plot([i,i],[y1,y2],lw=1.3,c=col,zorder=3)
        pts(d,[i],[y1],None,col,m,5.,False)
        pts(d,[i],[y2],None,col,m,5.,True)
    top(d,2,[key(k,INK,'none','o',b) for k,b in [('Excluded',False),('Feasible',True)]],handlelength=1.05)
    sheet.finish()


if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

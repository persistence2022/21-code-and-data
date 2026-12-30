import shutil
from style import *

def provision(sheet,home):
    def take(rel,panels):
        f=home/(rel+'.csv')
        a=pd.read_csv(f,keep_default_na=False)
        dest=sheet.source/f.name
        if any(c['data']==f.name for c in sheet.prov):raise ValueError(f.name)
        shutil.copyfile(f,dest)
        sheet.prov.append(dict(panels=panels,data=f.name,n=len(a),source=rel+'.csv',source_sha=sha(f),data_sha=sha(dest)))
        return a
    return take

def beam(home):
    setup(home/'run')
    sheet=Sheet('S39',h=[186,180],topspace=25,left=[46,46,46,44],bottom=34,right=[12,13,12,12])
    take=provision(sheet,home)
    source='continuum_results/refined/'
    m=take(source+'modes','a')
    z=take('shooting_results/run/levels','b')
    err=take(source+'comparison','c')
    coef=take(source+'coefficients','c')
    offsets=take(source+'points','d')
    a,b,c,d=sheet.ax
    axes(a,'Power iterations','Residual bound / gap',(-.5,16.45),(3e-21,.14),np.arange(0,17,2))
    tens(a,step=4)
    curve(a,m.iteration,m.residual_s2/m.gap_s2,'First mode',SKY,'-','o',2,sz=3.9)
    top(a,1)
    axes(b,'Substeps per segment','Scaled coefficient error',(-.24,5.26),(1.25e-13,.006),np.arange(6),
         xlab=[str(n)for n in z.substeps])
    tens(b,step=2)
    for off,k,lab,col,ls,mar in [
          (-.045,'modal_scaled','Mode',SKY,'-','o'),(0,'cross_scaled','Cross',ORG,'--','s'),
          (0,'self_scaled','Self',VIO,':','^'),(.045,'moment_scaled','Moment',GRN,'-.','D')]:
        curve(b,np.arange(6)+off,z[k],lab,col,ls,mar,1,lw=1.0,sz=3.45,filled=mar in 'sD')
    top(b,4,columnspacing=.68,handlelength=1.4)
    kinds=['B','R','K','J']
    axes(c,'Coefficient block','Scaled difference',(-.45,3.43),(1e-16,2.5e-3),np.arange(4),
         xlab=['Mode','Cross','Self','Moment'])
    tens(c,step=3)
    for off,n,method,lab,col,mar in [
        (-.16,384,'discrete','384 FE',GREY,'^'),(0,576,'discrete','576 FE',SKY,'o'),
        (.16,576,'integral','576 integral',GRN,'s')]:
        subset=err[(err.n_el==n)&(err.metric==method)]
        dif=[]
        for p in kinds:
            f=coef[coef.parameter==p]
            denom=np.abs(.5*(f.value_low+f.value_high)).max()
            dif.append(subset[subset.parameter==p].abs_high.max()/denom)
        pts(c,np.arange(4)+off,dif,lab,col,mar,4.5,filled=mar=='s')
    top(c,3,columnspacing=1.0,handlelength=1.1)
    axes(d,'Reflection amplitude (m)','Largest offset difference (nm)',(.094,1.25),(.44,.91),
         [.15,.3,.45,.6,.75,.9,1.05,1.2],np.arange(.5,.91,.1))
    pts(d,offsets.amplitude_m,offsets.max_offset_error_high_m*1e9,'576 integral',GRN,'D',4.55,True)
    top(d,1)
    sheet.finish()

def interval(a,f,tag,factor,lab,col,shade):
    x=np.r_[f.a_left.to_numpy(),f.a_right.values[-1]]
    lo=f[tag+'_low'].to_numpy()*factor
    hi=f[tag+'_high'].to_numpy()*factor
    l=np.r_[lo,lo[-1]]
    h=np.r_[hi,hi[-1]]
    a.fill_between(x,l,h,step='post',color=shade,zorder=1)
    a.step(x,l,where='post',color=col,lw=.89,zorder=2)
    a.step(x,h,where='post',color=col,lw=.89,zorder=2)
    return Patch(facecolor=shade,edgecolor=col,lw=.85,label=lab)

def order(home):
    setup(home/'run')
    s=Sheet('S40',h=[183,188],topspace=25,left=[46,44,54,45],bottom=34,right=[13,14,13,14])
    take=provision(s,home)
    f=take('order_results/full/fine','abcd')
    seg=take('order_results/full/fine_secants','cd')
    a,b,c,d=s.ax
    axes(a,'Internal span or contribution','Slope (pm s²/(N m³))',(.48,8.55),(-2.52,2.94),np.arange(1,9),
         [-2,-1,0,1,2],xlab=['1','2','3','4','5','Fixed','Match','Net'])
    dash(a);mark(a,5.47,LIGHT)
    for i,k in enumerate(['span1','span2','span3','span4','span5','held','fit','slope_t'],1):
        lo=1000*f[k+'_low'].min()
        hi=1000*f[k+'_high'].max()
        c0=[SKY,ORG][int(lo<0)] if i<8 else INK
        a.plot([i,i],[0,.5*(lo+hi)],color=c0,lw=3.2,zorder=2)
        a.plot([i,i],[lo,hi],color=INK,lw=.84,zorder=3,marker='_',markersize=5.35)
    top(a,3,[Patch(facecolor=SKY,label='Positive'),Patch(facecolor=ORG,label='Negative'),
             key('Range',INK,'none','_',sz=6.2)],columnspacing=1.0,handlelength=1.1)
    xt=np.arange(0,1.21,.2)
    axes(b,'Reflection amplitude (m)','Compensation (%)',(-.03,1.234),(90.43,91.36),xt,[90.5,90.7,90.9,91.1,91.3])
    p=interval(b,f,'compensation',100,'Fixed / magnitude of match',VIO,PURPLE)
    top(b,1,[p],handlelength=1.55)
    axes(c,'Reflection amplitude (m)','Slope (pm s²/(N m³))',(-.035,1.235),(-.1979,-.1771),xt,
         [-.196,-.192,-.188,-.184,-.180])
    axes(d,'Reflection amplitude (m)','Rate (pm s²/(N m))',(-.035,1.235),(42.245,43.28),xt,
         [42.4,42.6,42.8,43,43.2])
    for a0,tag,col,pale in [(c,'slope_t',ORG,WARM),(d,'rate_a',GRN,MINT)]:
        block=interval(a0,f,tag,1000,'Derivative',col,pale)
        u=seg[seg.field==tag].copy()
        for j,z in u.iterrows():
            v=500*(z.slope_low+z.slope_high)
            a0.plot([z.a0,z.a1],[v,v],lw=.82,ls='-',color=INK,zorder=3)
            pts(a0,[.5*(z.a0+z.a1)],[v],None,INK,'D',3.35,True)
        top(a0,2,[block,key('Secant',INK,'-','D',True,.82,3.35)],columnspacing=1.2,handlelength=1.6)
    s.finish()

if __name__=='__main__':
    home=Path(sys.argv[1]).resolve()
    beam(home)
    order(home)


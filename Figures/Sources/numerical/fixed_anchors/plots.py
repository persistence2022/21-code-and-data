from pathlib import Path
import sys,shutil
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'plots'))
from style import *
X='Distance from root (m)'
FX='Force error bound (%)'
def get(f,panel,rel,name):
    path=run/'anchor_results'/(rel+'.csv')
    df=pd.read_csv(path,dtype=str,keep_default_na=False)
    for k in df:
        try:df[k]=df[k].astype(float)
        except ValueError:pass
    out=f.source/(name+'.csv')
    shutil.copyfile(path,out)
    f.prov.append(dict(panels=panel,data=out.name,n=len(df),source=path.relative_to(run).as_posix(),
               source_sha=sha(path),data_sha=sha(out)))
    return df

def f22():
    sheet=Sheet('22',h=[180,182],topspace=28,left=[43,45,45,44],right=[10,14,10,13],bottom=34)
    a,b,c,d=sheet.ax
    g=get(sheet,'a b','locked/refined/geometry','geometry')
    u=get(sheet,'c','locked/refined/profiles','displacement')
    x=get(sheet,'c','locked/refined/station','stations')
    tags=[('Path P',SKY,'o','-',False),('Path Q',VIO,'D','--',True)]
    for j,(lab,col,s,ls,fill)in enumerate(tags):
        r=g[g.profile==j]
        curve(a,r.x_m,r.e_m,lab,col,ls,lw=1.28)

        pts(a,r.x_m.iloc[1:-1],r.e_m.iloc[1:-1],None,col,s,5.2 if not j else 3.25,fill)
        idx=r.node+(j-.5)*.24
        b.vlines(idx,0,r.fy,colors=col,lw=1.2,linestyles=ls)
        pts(b,idx,r.fy,None,col,s,4.05,fill)
    axes(a,X,'Cable offset (m)',(-1.,62.5),(-.04,1.61),range(0,61,10),np.arange(0,1.51,.3))
    top(a,2,[key(lab,col,ls,s,fill)for lab,col,s,ls,fill in tags],columnspacing=1.52,handlelength=1.5)
    axes(b,'Attachment sequence','Transverse force / tension',(-.52,7.58),(-.306,.306),range(8),np.arange(-3,4)/10.,
         ['Root','1','2','3','4','5','6','Tip'])
    top(b,2,[key(lab,col,ls,s,fill)for lab,col,s,ls,fill in tags],columnspacing=1.52,handlelength=1.5)
    dash(b,0)
    dash(c,0)
    curve(c,u.x_m,u.difference_nmN,'P minus Q',INK,'-',lw=1.32)
    for i,(lab,col,s)in enumerate([('0%',SKY,'o'),('5%',ORG,'s')]):
        r=x.iloc[i]
        v=r.plus_integral_nmN-r.minus_integral_nmN
        pts(c,r.position_m,v,lab,col,s,5.,i==1)
    axes(c,X,'Displacement difference (nm/N)',(-1,62.5),(-29,32),range(0,61,10),np.arange(-20,31,10))
    top(c,3,handlelength=1.25,columnspacing=1.27)
    tr=get(sheet,'d','locked/refined/transfer','transfer')
    opt=get(sheet,'d','locked/refined/optimum','optimum')
    tr=tr[tr.method==0]
    for i,(j,lab,col,s,fill)in enumerate([(0,'P',SKY,'o',False),(1,'Q',VIO,'D',True)]):
        r=tr[(tr.owner==1-j)&(tr.receiver==j)].iloc[0]
        lo,hi=r.loss_low_pct,r.loss_high_pct
        d.errorbar(i,.5*(lo+hi),yerr=.5*(hi-lo),fmt=s,ls='none',ms=4.9,mfc=col if fill else WHITE,
                   mec=col,color=col,capsize=3,lw=1.05,zorder=5)
    r=opt[opt.owner==2].iloc[0]
    lo,hi=100*(r.lower-1),100*(r.upper-1)
    d.errorbar(2,.5*(lo+hi),yerr=.5*(hi-lo),fmt='s',ls='none',ms=4.9,color=GRN,capsize=3,lw=1.05)
    dash(d,.1)
    axes(d,'Setting used','Peak loss (%)',(-.51,2.51),(0,.365),range(3),np.arange(0,.351,.05),['Q on P','P on Q','Shared'])
    top(d,3,[key('On P',SKY,'none','o'),key('On Q',VIO,'none','D',True),key('Shared',GRN,'none','s',True)],
        columnspacing=1.28,handlelength=.95)
    sheet.finish()

def fS31():
    sh=Sheet('S31',h=[179,183],left=[44,44,43,43],right=[12,13,12,12],topspace=28,bottom=34)
    a,b,c,d=sh.ax
    u=get(sh,'a','policy/direct','geometry')
    y=get(sh,'b','policy/groups','need')
    w=get(sh,'c d','policy/designs','positions')
    for i,(k,lab,col,m)in enumerate([('root','Root',INK,'s'),('tip','Tip',SKY,'o'),('length','Length',GOLD,'^')]):
        z=u[u.quantity==k]
        pts(a,np.arange(4)+.18*(i-1),z.strict_half_mm,lab,col,m,4.55,i!=1)
    axes(a,'Projected tip offset (m)','Absolute error limit (mm)',(-.46,3.45),(0,420),range(4),np.arange(0,401,100),
        ['0.15','0.30','0.45','0.60'])
    top(a,3,columnspacing=1.25,handlelength=.94)
    keys=[('integral','Nominal',GREY,'D','--',False),('length','Fixed section',ORG,'s','-',True),
          ('all','All pairs',SKY,'o','-.',False)]
    for tag,lab,col,m,ls,fill in keys[:2]:
        z=y[y.model==tag]
        x=np.unique(np.r_[0.,.1,.4,z.lower_pct,z.upper_pct])
        low=(x[:,None]<z.lower_pct.to_numpy()).sum(axis=1)
        high=(x[:,None]<z.upper_pct.to_numpy()).sum(axis=1)
        b.fill_between(x,low,high,step='post',fc=face(col,.38),ec='none',zorder=1)
        curve(b,x,low,lab,col,ls,lw=1.2,drawstyle='steps-post')
        curve(b,x,high,None,col,ls,lw=.77,drawstyle='steps-post')
        pts(b,.1,low[x==.1][0],None,col,m,4.6,fill)
    mark(b,.1,INK)
    axes(b,'Allowed peak loss (%)','Pairs to distinguish',(-.008,.408),(-.18,4.24),np.arange(0,.401,.1),range(5))
    top(b,2,[key(lab,col,ls,m,fill)for _,lab,col,m,ls,fill in keys[:2]],columnspacing=1.3,handlelength=1.5)
    for j,(tag,lab,col,m,ls,fill)in enumerate(keys):
        z=w[w.goal==tag];assert len(z)==51
        x=z.eps_pct.to_numpy();p=z.position_m.to_numpy();q=z.half_gap_nmN.to_numpy()

        stops=np.r_[0,np.where(np.abs(np.diff(p))>1.)[0]+1,len(x)]
        for l,r in zip(stops,stops[1:]):
            curve(c,x[l:r],p[l:r],None,col,ls,lw=1.17)
        curve(d,x,q,None,col,ls,lw=1.17)
        index=np.arange(2*j,51,7)
        for ax,v in [(c,p),(d,q)]:
            pts(ax,x[index],v[index],None,col,m,4.0,fill)
    axes(c,FX,'Optimal position (m)',(-.09,5.09),(25.,56.),range(6),range(25,56,5))
    axes(d,FX,'Displacement error limit (nm/N)',(-.09,5.09),(2.,12.2),range(6),range(2,13,2))
    for ax in [c,d]:
        top(ax,3,[key(lab,col,ls,m,fill,sz=3.9)for _,lab,col,m,ls,fill in keys],
            columnspacing=.9,handlelength=1.23,dx=-4.)
    sh.finish()
if __name__=='__main__':
    run=Path(sys.argv[1]).resolve()if len(sys.argv)>1 else ROOT
    (run/'logs').mkdir(parents=True,exist_ok=True)
    setup(run)
    f22()
    fS31()


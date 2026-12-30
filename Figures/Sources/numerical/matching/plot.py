from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'plots'))
from style import *
def plot(home):
    setup(home)
    f=Sheet('S21',h=[178,188],left=[42,43,48,44],right=[11,10,9,8],bottom=[33,33,36,36])
    a,b,c,d=f.ax
    def take(case,name,pane):
        path=home/'matched_routes'/'formal'/case/(name+'.csv')
        df=pd.read_csv(path,dtype=str)
        for j in df.columns:
            if j!='pair':df[j]=df[j].astype(float)
        labelname=case+'_'+name
        dest=f.source/(labelname+'.csv')
        df.to_csv(dest,index=False,float_format='%.17g',lineterminator='\n')
        f.prov.append(dict(panels=pane,data=dest.name,n=len(df),source=path.relative_to(home).as_posix(),
                           source_sha=sha(path),data_sha=sha(dest)))
        return df
    def interval(ax,x,lo,hi,col,marker):
        mid=.5*(lo+hi)
        ax.errorbar(x,mid,yerr=.5*(hi-lo),capsize=2.6,fmt=marker,color=col,ms=4.8,lw=1.1,
                    mfc=col,mec=col,zorder=4,capthick=.9)
    for i,(tag,name,col,m,ax) in enumerate([('late','Late taper',VIO,'D',a),('chord','Chord',INK,'s',b)]):
        q=take(tag,'paths','ab'[i])
        curve(ax,q.span,q.target_m,name,col,'-',m,9,sz=3.9,filled=True)
        curve(ax,q.span,q.matched_m,'Matched blend',ORG,'--','o',10,sz=4.1)
        axes(ax,'Span fraction','Offset (m)',(-.025,1.025),(-.035,1.22),np.arange(6)*.2,[0,.2,.4,.6,.8,1,1.2])
        top(ax,2,dx=-5)
        u=take(tag,'static','c')
        x=u.Caa.to_numpy()*1e9;y=u.Cta.to_numpy()*1e9
        c.plot(x,y,'-',lw=1.15,color=col,zorder=2)
        pts(c,x[0],y[0],None,col,m,5.,True)
        pts(c,x[1],y[1],None,ORG,'o',5.1)
        r=take(tag,'transfer','d')
        v=take(tag,'optimum','d')
        xshift=[-.115,.115][i]
        for k,(src,tgt)in enumerate([(0,1),(1,0)]):
            row=r[(r.method==0)&(r.owner==src)&(r.receiver==tgt)].iloc[0]
            interval(d,k+xshift,row.loss_low_pct,row.loss_high_pct,col,m)
        common=v[v.owner==2].iloc[0]
        interval(d,2+xshift,100*(common.lower-1.),100*(common.upper-1.),col,m)
        known=r[(r.method==7)&(r.owner==r.receiver)]
        interval(d,3+xshift,known.loss_low_pct.max(),known.loss_high_pct.max(),col,m)
    axes(c,'Cable flexibility (nm/N)','Cross flexibility (nm/N)',(21.7,25.3),(448,551),[22,23,24,25],[450,470,490,510,530,550])
    top(c,3,[key('Late',VIO,'none','D',True),key('Chord',INK,'none','s',True),key('Blend',ORG,'none','o')],dx=-10,handlelength=1.,columnspacing=1.)
    tens(d)
    dash(d,.1,GREY)
    axes(d,'','Peak loss (%)',(-.45,3.45),(.008,3.5),[0,1,2,3],None,['To blend','From blend','Common','Known'])
    top(d,2,[key('Late pair',VIO,'none','D',True),key('Chord pair',INK,'none','s',True)],dx=-1,handlelength=1.,columnspacing=1.4)
    f.finish()
if __name__=='__main__':plot(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else BASE)




from pathlib import Path
import sys
BASE=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(BASE/'plots'))
from style import *

def plot(home):
    setup(home)
    f=Sheet('S22',h=[180,181],left=[43,42,43,42],right=[9,9,9,9],bottom=[34,34,34,34])
    a,b,c,d=f.ax
    def read(name,panels):
        data=home/'readout'/(name+'.csv')
        t=pd.read_csv(data,dtype=str)
        for k in t.columns:
            if k not in ('pair','interval'):
                t[k]=t[k].astype(float)
        dest=f.source/(name+'.csv')
        t.to_csv(dest,index=False,float_format='%.17g',lineterminator='\n')
        f.prov.append(dict(panels=panels,data=dest.name,n=len(t),source=data.relative_to(home).as_posix(),
                           source_sha=sha(data),data_sha=sha(dest)))
        return t
    points=read('thresholds','abcd')
    arms=read('curves','ab')
    budget=read('tradeoff','c')
    val=read('minimax','d')
    for j,(case,name,col,m,ax)in enumerate([('late','Late',VIO,'D',a),('chord','Chord',INK,'s',b)]):
        u=arms[arms.pair==case]
        t=points[points.pair==case].iloc[0]
        curve(ax,u.s_pct,u.lower_of_high_nmN,name+' lower',col,'-',m,([4,15,26,37,48,57,74] if j==0 else [4,15,26,37,44,60,72]),sz=3.9,filled=True)
        curve(ax,u.s_pct,u.upper_of_low_nmN,'Blend upper',ORG,'--','o',([7,19,31,43,55,72] if j==0 else [7,19,31,42,58,69,79]),sz=4.)
        mark(ax,t.equal_pct,GREY)
        pts(ax,t.equal_pct,t.touch_nmN,None,INK,'o',4.1,True)
        if j==0:
            axes(ax,'Error in each reading (%)','Measured ratio (nm/N)',(-.055,4.1),(465,541),[0,1,2,3,4],[470,490,510,530])
        else:
            axes(ax,'Error in each reading (%)','Measured ratio (nm/N)',(-.02,1.54),(462,484),[0,.3,.6,.9,1.2,1.5],[465,470,475,480])
        top(ax,2,dx=0,columnspacing=1.14,handlelength=1.5)
        r=budget[budget.pair==case]
        curve(c,r.q_pct,r.p_pct,name+' pair',col,'-' if j==0 else '--',m,([4,15,26,34,47,57,70] if j==0 else [5,17,28,49,63,77]),sz=4.1,filled=True)
        pts(c,t.equal_pct,t.equal_pct,None,col,m,5.5)
        v=val[(val.pair==case)&(val.interval=='ambiguous')].iloc[0]
        need=val[(val.pair==case)&(val.interval=='resolved')].iloc[0]
        assert need.end_pct==t.equal_pct and v.begin_pct==t.equal_pct


        curve(d,[0,need.end_pct],[0.,0.],None,col,'-' if j==0 else '--',None,lw=1.18,z=1+j)
        pts(d,need.end_pct,0,None,col,m,5.4,False,z=6)
        mid=(v.lower_pct+v.upper_pct)/2
        for bound in [v.lower_pct,v.upper_pct]:
            curve(d,[v.begin_pct,v.end_pct],[bound,bound],None,col,'-' if j==0 else '--',None,lw=.8,z=3)
        pts(d,v.begin_pct,mid,None,col,m,5.3,True)
        d.errorbar([v.begin_pct],[mid],yerr=[(v.upper_pct-v.lower_pct)/2],color=col,fmt='none',lw=1.,capsize=2.,zorder=4)
    curve(c,[0.,5.1],[0.,5.1],None,GREY,':',None,lw=.91,z=1)
    axes(c,'Force error (%)','Displacement error (%)',(-.11,6.8),(-.15,6.8),[0,1,2,3,4,5,6],[0,1,2,3,4,5,6])
    top(c,2,dx=0)
    dash(d,.1,GREY)
    axes(d,'Error in each reading (%)','Minimax loss (%)',(-.055,4.10),(-.066,1.10),[0,1,2,3,4],[0,.2,.4,.6,.8,1.])
    top(d,2,[key('Late pair',VIO,'-','D',True),key('Chord pair',INK,'--','s',True)])
    f.finish()
if __name__=='__main__':plot(Path(sys.argv[1]).resolve() if len(sys.argv)>1 else BASE)


from pathlib import Path
import numpy as np
from demand_figure import (Evidence,st,need,select,one,mid,series,tile,sym,place,axis,
                           marker_legend,zero,whisker,GREY,INK,RED,BLUE,GREEN,VIO,MID)
from locations import ROOT

class Selection(Evidence):
    def source(self,panels,file):
        rows=super().source(panels,file)
        entry=self.entries[-1]
        self.entries[-1]=(*entry[:3],'spectral/'+file+'.csv',*entry[4:])
        return rows

def draw(data,root):
    f=Selection(data,root,'S67',372,[tile(i,j,h=129,delta=185,left=(48 if i==0 else 54),right=9)
                        for j in range(2)for i in range(2)])
    a,b,c,d=f.frames
    trace=f.source('a','strain500/trace')
    halves=f.source('abc','split')
    pairs=f.source('d','comparison')
    ident='576_8_500_joint_0_1_3'
    samples=[r for r in trace if r['id']==ident and 6.55<=float(r['omega'])<=7.3]
    freq=series(samples,'omega')
    need(len(samples)==301 and (np.diff(freq)>0).all(),'Frequency spacing')
    names=('Carrier','Pair','Complete')
    use=[one(halves,P=ident,method=s,n1=k)for s,k in (('carrier',0),('one',-1),('complete',0))]
    curves=[('carrier',GREY,'s',(0,(4,2))),('partial',GREEN,'D','-'),('complete',RED,'o',(0,(1.8,1.5)))]
    legend=[]
    a.axvline(7.,lw=.9,ls=(0,(3,2.4)),color=MID,zorder=1)
    for r,tag,(q,col,m,line) in zip(use,names,curves,strict=True):
        a.plot(freq,series(samples,q),ls=line,color=col,lw=1.3)
        for band in ('left','right'):
            at=float(r['P_'+band+'_at'])
            value=mid(r,'P_'+band)
            larger=(int(r['P_branch'])>0)==(band=='right')
            place(a,at,value,col,m,larger,4.35)
        legend.append(sym(col,m,tag,False,line))
    a.set_xticks([6.6,6.8,7.,7.2,7.3])
    a.set_yticks(np.arange(6.5,6.91,.1))
    a.set(xlim=(6.55,7.3),ylim=(6.44,6.93))
    axis(a,'Carrier frequency (rad/s)','Travel gain (μm/N)')
    marker_legend(a,legend,width=1.7)

    zero(b)
    scale=np.arange(3)
    for x,r in zip(scale,use):
        b.plot([x-.1,x+.1],[mid(r,'P_right_left'),mid(r,'Q_right_left')],color=MID,lw=1.)
    keys=[('P',BLUE,'o'),('Q',VIO,'D')]
    for j,(name,col,m)in enumerate(keys):
        y=[mid(v,name+'_right_left') for v in use]
        place(b,scale+(2*j-1)*.1,y,col,m,j==0,size=5.)
    b.set(xlim=(-.55,2.55),ylim=(-12400,2300))
    b.set_xticks(scale,names)
    b.set_yticks([-12000,-9000,-6000,-3000,0])
    axis(b,'Reconstructed output','High to low log ratio (ppm)')
    marker_legend(b,[sym(col,m,'Path '+n,i==0)for i,(n,col,m)in enumerate(keys)])

    subset=select(halves,method='one',n1=-1)
    labels=[]
    use=[]
    for micro in (100,500):
        for key,code in [('joint','J'),('retain','R')]:
            tag=f'576_8_{micro}_{key}_0_1_3'
            labels.append(code+str(micro))
            use.append(one(subset,P=tag))
    zero(c)
    marks=[('delta_left','Low band',GREY,'s'),('gain_difference','Gain',GREEN,'D'),('recombined','Full band',INK,'o')]
    for i,r in enumerate(use):
        c.plot([i-.2,i+.2],[mid(r,'delta_left'),mid(r,'recombined')],color=MID,lw=1.)
    for j,(key,tag,col,m) in enumerate(marks):
        x=np.arange(4)+.2*(j-1)
        y=[mid(r,key)for r in use]
        for k,v in zip(x,y):whisker(c,k,0.,v,col,.87)
        place(c,x,y,col,m,j==2,4.6)
    c.set_xticks(np.arange(4),labels)
    c.set_xlim(-.6,3.6)
    c.set(ylim=(-800,1120),yticks=[-600,-300,0,300,600,900])
    axis(c,'Command and prestrain (με)','Log contrast (ppm)')
    marker_legend(c,[sym(col,m,tag,j==2)for j,(_,tag,col,m)in enumerate(marks)],width=1.)


    z=[r for r in select(pairs,method='two',command='joint',channel='U2')if '-1' in (r['n1'],r['n2'])]
    need(len(z)==30,'Incomplete triples')
    addon=[*range(-8,-1),*range(1,9)]
    xx=np.arange(len(addon))
    zero(d)
    for v,i in enumerate(addon):
        rows=[r for r in z if str(i)in(r['n1'],r['n2'])]
        need(len(rows)==2,'Two prestrains')
        for dx,key,col,m,solid in ((-.194,'fixed_ppm',GREY,'s',False),(.194,'free_ppm',GREEN,'o',True)):
            y0=min(float(r[key+'_lo'])for r in rows)
            y1=max(float(r[key+'_hi'])for r in rows)
            whisker(d,v+dx,y0,y1,col,1.35)
            place(d,v+dx,(y0+y1)*.5,col,m,solid,3.32)
    d.set_xlim(-.72,len(xx)-.28)
    d.set(ylim=(-1100,500),yticks=[-900,-600,-300,0,300])
    d.set_xticks(xx,[str(v).replace('-','−')for v in addon])
    axis(d,'Order added to the pair','Travel ratio offset (ppm)')
    marker_legend(d,[sym(GREY,'s','Common frequency'),sym(GREEN,'o','Separate peaks',True)],width=.9)
    f.save()

def render(data,root):
    data=Path(data).resolve(strict=True)
    root=Path(root).resolve()
    need(not(root.is_relative_to(ROOT)or ROOT.is_relative_to(root)),'Separate plot tree')
    need(data.is_dir()and (data/'split.csv').is_file(),'Band evidence')
    st.setup(root)
    draw(data,root)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Band switching for a fixed output reconstruction in the upper travelling channel.')
    p.add_argument('work',type=Path)
    p.add_argument('--new-results',action='store_true')
    options=p.parse_args()
    render((options.work if options.new_results else ROOT)/'spectral',options.work/'figures')

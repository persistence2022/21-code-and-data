from pathlib import Path
import numpy as np
from demand_figure import (Evidence,st,need,select,one,series,tile,sym,place,axis,
                           marker_legend,zero,whisker,GREY,INK,RED,BLUE,GREEN,VIO,MID)
from locations import ROOT


class Display(Evidence):
    def source(self,panels,file):
        rows=super().source(panels,file)
        last=self.entries[-1]
        self.entries[-1]=(*last[:3],'carrier_readings/'+file+'.csv',*last[4:])
        return rows


def draw(data, root):
    sheet=Display(data,root,'S68',372,[tile(i,j,h=129,delta=185,left=(48 if i==0 else 50),right=9)
                           for j in range(2)for i in range(2)])
    a,b,c,d=sheet.frames
    summary=sheet.source('a','margins')
    line=sheet.source('b','profile')
    gaps=sheet.source('c','distance')
    late=sheet.source('d','branches')
    marks=[('separate','Separate',GREY,'s'),('matched','Paired',GREEN,'o')]
    zero(a)
    for j,(method,name,col,m)in enumerate(marks):
        for i,channel in enumerate(['C2','L3']):
            r=one(summary,channel=channel,method=method)
            x=i+(2*j-1)*.139
            y0,q1,y,q3,y1=[float(r[s])for s in ('minimum','q1','median','q3','maximum')]
            whisker(a,x,y0,y1,col,1.)
            for end in (y0,y1):
                whisker(a,end,x-.055,x+.055,col,1.,False)
            whisker(a,x,q1,q3,col,4.05)
            place(a,x,y,col,m,False,5.5)
            if method=='matched':
                a.text(x,-51.,format(np.floor(1.e4*y0)/1.e4,'.4f'),color=col,fontsize=9.,va='center',ha='center')
    a.set(xlim=(-.45,1.45),ylim=(-128,391),yticks=[-100,0,100,200,300])
    a.set_xticks([0,1],['C2','L3'])
    axis(a,'Cyclic input','Signed margin (ppm)')
    marker_legend(a,[sym(col,m,name)for _,name,col,m in marks])


    zero(b)
    freq=(series(line,'omega')-6.67)*1000.
    depth=series(line,'contrast_ppm')
    need(len(freq)>=129 and all(np.diff(freq)>0),'Profile samples')
    b.plot(freq,depth,lw=1.33,color=INK,zorder=3)
    cases=[('P',BLUE,'o','-'),('Q',VIO,'D',(0,(3,1.5)))]
    for i,(key,col,m,ls)in enumerate(cases):
        lo,hi=[(float(line[0][key+s])-6.67)*1000 for s in ('_first','_last')]
        mid=(lo+hi)*.5
        b.axvline(mid,color=col,ls=ls,lw=1.1,zorder=2)
        index=int(np.argmin(abs(freq-lo)))
        need(abs(freq[index]-lo)<1.e-10,'Refined anchor')
        place(b,lo,depth[index],col,m,i==0,size=4.85)
    b.set(xlim=(1.58,8.09),xticks=[2,3,4,5,6,7,8],ylim=(-17,50),yticks=[-10,0,10,20,30,40])
    axis(b,'Carrier offset (mrad/s)','Travel ratio offset (ppm)')
    marker_legend(b,[sym(INK,'','Order −2',False,'-')]+
                 [sym(col,m,'Peak '+k,i==0,ls)for i,(k,col,m,ls)in enumerate(cases)],spacing=.85)
    tones=[('100',GREEN,'o','26.3894 kN'),('500',RED,'^','131.9469 kN')]
    companions=[-8,-7,-6,-5,-4,-3,0,2,3,4,5,6,7,8]
    xx=np.arange(len(companions))
    for j,(micro,col,m,tag)in enumerate(tones):
        points=[]
        for n in companions:
            key='add(-2)'if n==0 else 'add('+','.join(f'{v:+d}'for v in sorted([-2,n]))+')'
            subset=select(gaps,micro=micro,selection=key)
            need(len(subset)==(1 if abs(n)>6 else 9),'Order sampling')
            points.append(1000.*min(series(subset,'gap')))
        place(c,xx,points,col,m,j==0,4.6)
        branch=select(late,micro=micro)
        need(len(branch)==94,'Independent carrier selection')
        rank=np.sort(series(branch,'free_low'))
        x=np.arange(1,len(rank)+1)
        d.step(x,rank,where='post',lw=1.15,color=col,ls='-' if j==0 else (0,(3,1.2)))
        use=np.r_[np.arange(0,91,10),93]
        place(d,x[use],rank[use],col,m,j==0,size=4.05)
    c.set(xlim=(-.72,len(xx)-.28),ylim=(.44,1.1),yticks=[.5,.6,.7,.8,.9,1.])
    c.set_xticks(xx,[str(q).replace('-','−')for q in companions])
    axis(c,'Additional order with −2','Clearance (mrad/s)')
    marker_legend(c,[sym(GREEN,'o','Retained at 26.3894 kN',True),sym(RED,'^','Joint at 131.9469 kN')],spacing=.65,width=.7)
    d.set(xlim=(-3,98),xticks=[1,20,40,60,80,94],ylim=(192,390),yticks=[200,240,280,320,360])
    axis(d,'Rank within each tension','Peak contrast (ppm)')
    marker_legend(d,[sym(col,m,tag,j==0,'-' if j==0 else (0,(3,1.2)))for j,(_,col,m,tag)in enumerate(tones)])
    sheet.save()


def render(data,root):
    data=Path(data).resolve(strict=True)
    root=Path(root).resolve()
    need(not(root.is_relative_to(ROOT)or ROOT.is_relative_to(root)),'Separate image destination')
    st.setup(root)
    draw(data,root)


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Common carrier enclosures and changes of travel ranking.')
    p.add_argument('work',type=Path)
    p.add_argument('--new-results',action='store_true')
    a=p.parse_args()
    render((a.work if a.new_results else ROOT)/'carrier_readings',a.work/'figures')


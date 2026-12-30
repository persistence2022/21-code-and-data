from pathlib import Path
import numpy as np
from demand_figure import (Evidence,st,need,select,one,series,tile,sym,place,axis,
                           marker_legend,whisker,GREY,INK,RED,BLUE,GREEN,VIO,MID,mid,span)
from locations import ROOT

class Frame(Evidence):
    def source(self,panels,file):
        rows=super().source(panels,file)
        last=self.entries[-1]
        self.entries[-1]=(*last[:3],'switch_review/'+file+'.csv',*last[4:])
        return rows

def draw(data,root):
    page=Frame(data,root,'S69',380,[tile(i,j,h=131,delta=189,left=50 if not(i==1 and j==1)else 54,right=10)
                                      for j in range(2)for i in range(2)])
    a,b,c,d=page.frames
    raw=page.source('abc','path_channels')
    assigned=page.source('d','assigned_pairs')
    levels=[('tip_ratio',GREY,'s','Tip',False),('freq_ratio',BLUE,'D','Same channel',False),
            ('band_ratio',RED,'o','All channels',True)]
    order=['C1/C1','U3/C1','U3/U3']
    for j,pair in enumerate(order):
        data0=select(raw,pattern=pair)
        need(len(data0)==[12,35,2][j],pair)
        xp,yp=[],[]
        for i,(key,color,m,name,fill)in enumerate(levels):
            x=j+(i-1)*.221
            lo,hi=span(data0,key)
            xp.append(x)
            yp.append((lo+hi)/2)
            whisker(a,x,lo,hi,color,1.28)
            if hi-lo>.006:
                for u in [lo,hi]:whisker(a,u,x-.035,x+.035,color,.91,False)
            place(a,x,yp[-1],color,m,fill,4.8)
        a.plot(xp,yp,color=MID,lw=1.21,zorder=1)
    a.set(xlim=(-.51,2.51),ylim=(3.24,4.38),yticks=[3.3,3.5,3.7,3.9,4.1,4.3])
    a.set_xticks([0,1,2],order)
    axis(a,'Tip channels on P and Q','Switch ratio (MN/m)')
    marker_legend(a,[sym(col,m,label,fill)for _,col,m,label,fill in levels],width=.84,spacing=.8)
    subset=select(raw,pattern='C1/C1')
    b.axhline(3.6,color=INK,ls=(0,(4,2)),lw=1.,zorder=1.3)
    for r in subset:
        x=[384,576,768].index(int(r['n']))+.217*([6,8,10].index(int(r['H']))-1)
        t=r['command']=='P'
        need(t or r['command']=='retain','selection')
        hue=BLUE if t else GREY
        whisker(b,x,float(r['freq_ratio_lo']),float(r['freq_ratio_hi']),hue)
        place(b,x,mid(r,'freq_ratio'),hue,'D'if t else 's',t,4.6)
    b.set(xlim=(-.49,2.49),ylim=(3.596,3.613),yticks=[3.598,3.602,3.606,3.610])
    b.set_xticks([0,1,2],['384','576','768'])
    axis(b,'Elements per blade','Switch ratio (MN/m)')
    marker_legend(b,[sym(BLUE,'D','P',True),sym(GREY,'s','Retained'),sym(INK,'','3.60 MN/m',ls=(0,(4,2)))],spacing=1.)
    same=sorted(select(raw,pattern='U3/C1'),key=lambda r:(mid(r,'band_ratio'),r['case'],r['command']))
    for x,r in enumerate(same,1):
        high=float(r['tip_ratio_lo']);low=float(r['band_ratio_hi'])
        need(low<high and r['channel_dir']=='same','retained pair')
        whisker(c,x,low,high,'#8DA8B5',1.1)
        place(c,x,high,GREY,'s',False,3.05)
        place(c,x,low,RED,'o',False,3.25)
    c.set(xlim=(-.55,36.55),xticks=[1,5,10,15,20,25,30,35],ylim=(3.929,3.958),yticks=[3.93,3.936,3.942,3.948,3.954])
    axis(c,'Setting rank','Allowance ratio (MN/m)')
    marker_legend(c,[sym(GREY,'s','At tip peak'),sym(RED,'o','Full band')])
    qty=[('force',VIO,'D','Force',False),('travel',GREEN,'^','Travel',True)]
    forced=order+['C1/U3']
    for i,pair in enumerate(forced):
        rows0=select(assigned,forced=pair)
        need(len(rows0)==49,'restriction count')
        for j,(key,color,m,label,fill)in enumerate(qty):
            y=3-i+(.165 if j==0 else -.165)
            l,h=span(rows0,key+'_release_pct')
            whisker(d,y,l,h,color,1.27,False)
            for x in (l,h):
                if h-l>.15:whisker(d,x,y-.073,y+.073,color,.96)
            place(d,(l+h)/2,y,color,m,fill,4.9)
            if i==3:
                text=f'{np.floor(1e4*l)/1e4:.4f} to {np.ceil(1e4*h)/1e4:.4f}'
                d.text(.91,y,text,va='center',ha='left',color=color,fontsize=9.)
    d.set_yticks([3,2,1,0],forced)
    d.set(xlim=(-.6,9.65),xticks=[0,2,4,6,8],ylim=(-.56,3.56))
    d.tick_params(axis='y',length=0,pad=4)
    axis(d,'Increase in demand (%)','','x')
    marker_legend(d,[sym(color,m,tag,fill)for _,color,m,tag,fill in qty])
    page.save()

def render(data,root):
    data=Path(data).resolve(strict=True)
    root=Path(root).resolve()
    need(not(root.is_relative_to(ROOT)or ROOT.is_relative_to(root)),'Separate image destination')
    st.setup(root)
    draw(data,root)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Nested peak selections for the force and travel allowance ratio.')
    p.add_argument('work',type=Path)
    p.add_argument('--new-results',action='store_true')
    a=p.parse_args()
    render((a.work if a.new_results else ROOT)/'switch_review',a.work/'figures')


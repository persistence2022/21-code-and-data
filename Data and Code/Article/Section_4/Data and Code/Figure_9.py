from pathlib import Path
import sys,shutil
from style import *
from matplotlib.ticker import FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

def get(sheet,panels,rel,name=None):
    src=here/((name or rel.split(':')[-1].split('/')[-1])+'.csv')
    df=pd.read_csv(src,dtype=str,keep_default_na=False)
    for k in df:
        try:df[k]=df[k].astype(float)
        except ValueError:pass
    target=sheet.source/((name or src.stem)+'.csv')
    shutil.copyfile(src,target)
    sheet.prov.append(dict(panels=panels,data=target.name,n=len(df),source=src.name,
               source_sha=sha(src),data_sha=sha(target)))
    return df

def outside(ax,nc=2,handles=None,dy=0.,**keywords):
    top(ax,nc,handles=handles,dy=dy,**keywords)
    if hasattr(ax,'_try_inset'):del ax._try_inset

def rowkey(ax,words,col=INK,dx=0,y=0):
    label(ax,.5+dx/ax._width,1.+(ax._top/2+y)/ax._height,words,col,align='center',s=9.55,relative=True)

def bounds(ax,xx,b,t,col,mark0='o',size=4,ls='-',filled=False,offset=.035):
    for x,l,h in zip(xx,b,t):
        ax.vlines(x,l,h,color=col,lw=1.32,zorder=3,linestyles=ls)
        for yy in [l,h]:ax.hlines(yy,x-offset,x+offset,color=col,lw=.96,zorder=4)
    if mark0:pts(ax,xx,(np.array(b)+np.array(t))/2,None,col,mark0,size,filled,z=5)

here=Path(__file__).resolve().parent.parent/'Figures'/'Figure_9'/'data'

def family_band(ax,enc,low,high,col):

    u=enc.groupby('index').agg({'lower_m':'min','upper_m':'max',low:'min',high:'max'}).sort_index()
    xx=u[['lower_m','upper_m']].to_numpy().ravel()
    ax.fill_between(xx,np.repeat(u[low].values,2),np.repeat(u[high].values,2),
                    facecolor=face(col,.15),edgecolor='none',zorder=.95)
    for k in (low,high):
        ax.plot(xx,np.repeat(u[k].values,2),lw=.83,ls='--',color=col,zorder=2)

def draw():
    s=Sheet(9,h=[182,186],topspace=25,left=[54,47,53,45],right=[12,13,14,14],bottom=[35,35,38,38])
    a,b,c,d=s.ax
    u=get(s,'a','family:inclusion/path')
    v=get(s,'a','family:inclusion/inclusion')
    r=get(s,'b d','family:amplitude').sort_values('amplitude_m')
    z=get(s,'c','family:focus/focus')
    t=u[u.metric=='integral'].sort_values('amplitude_m')
    xl='Reflection amplitude (m)'
    xx=[0,.3,.6,.9,1.2]
    axes(a,xl,'Normalized gap (nm s²/(N m))',(-.018,1.218),(-.002,.063),xx,[0,.015,.030,.045,.06])
    family_band(a,v,'inertia_low','inertia_high',GRN)
    dash(a,0.,GREY)
    curve(a,t.amplitude_m,t.moment_per_m_nm_s2_per_N_m,'Computed',SKY,'-','o',15,sz=3.7)
    outside(a,handles=[key('Computed',SKY,'-','o'),key('Enclosure',GRN,'--')])
    axes(b,xl,'Excess over optimum (%)',(.055,1.295),(-.015,.36),[.15,.45,.75,1.05,1.2],[0,.1,.2,.3])
    for pre,lab,col,m,ls in [('P_on_Q_','P to Q',VIO,'D','--'),('Q_on_P_','Q to P',SKY,'o','-'),('','Joint',GRN,'s','-.')]:
        lo=r[pre+'loss_low_pct'if pre else 'lower_pct'].values
        hi=r[pre+'loss_high_pct'if pre else 'upper_pct'].values
        curve(b,r.amplitude_m,(lo+hi)/2,lab,col,ls,m,1,1.02,3.55,m!='o')
        bounds(b,r.amplitude_m,lo,hi,col,None,offset=.022)
    outside(b,3)
    axes(c,xl,'Minimax excess (%)',(.744,.816),(.096,.107),[.75,.76,.77,.78,.79,.8,.81],[.096,.098,.100,.102,.104,.106])
    dash(c,.100,GREY)
    label(c,.811,.09932,'0.1%',GREY,'right',s=9.1)
    for n,shift,tag,col in [(384,-.0012,'384 / 6',ORG),(576,.0012,'576 / 8',GRN)]:
        g=z[(z.n_el==n)&(z.amplitude_m<.82)].sort_values('amplitude_m')
        xp=g.amplitude_m+np.where(g.amplitude_m.isin([.75,.78,.81]),shift,0.)
        bounds(c,xp,g.lower_pct,g.upper_pct,col,None,ls='-'if n==576 else(0,(1.15,.85)),offset=.00087)
    outside(c,handles=[key('384 / 6 (left)',ORG,(0,(1.15,.85)),None,lw=1.5),key('576 / 8',GRN,'-',None,lw=1.5)])
    axes(d,xl,'Worst path excess (%)',(.07,1.28),(-.42,8.05),[.15,.45,.75,1.05,1.2],[0,2,4,6,8])
    for pre,lab,col,m,ls in [('fixed_','1.20 m setting',ORG,'D','--'),('','Retuned',GRN,'s','-')]:
        lo,hi=r[pre+'lower_pct'],r[pre+'upper_pct']
        curve(d,r.amplitude_m,(lo+hi)/2,lab,col,ls,m,1,1.18,4.2,m=='s')
    outside(d)
    s.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

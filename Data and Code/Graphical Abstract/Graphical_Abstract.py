"""Build the editable graphical abstract from the supplied data and export its vector PDF."""
from native import *
from presentation import create,prepare
from science import material
def topology(sl):
    with block(sl,'Parallel terminal','Spring, damper and inerter in parallel at the blade root.'):
        add_terminal(sl)
def bars(sl,o):
    x=1195.; w=248.; lim=.165; b=x+w*.1/lim
    t=203.;rh=85.
    # Excel data order is bottom to top on a native horizontal category chart.
    names=['Separate settings under errors, upper bound','Shared setting under errors, lower bound',' ','Exact shared setting, larger optimum','Exact shared setting, individual optima']
    colors=[TEAL,ORANGE,WHITE,TEAL,ORANGE]
    vs=o['plot_pct']
    pts=[vs[3],vs[2],None,vs[1],vs[0]]
    cd=CategoryChartData();cd.categories=names
    cd.add_series('Peak gain excess in percent',pts,number_format='0.000000')
    with block(sl,'Scale for the two comparisons','Both pairs start at zero. The dark dashed line marks an allowable excess of 0.1 percent.'):
        for j,(ya,yb) in enumerate([(203,368),(471,616)]):
            line(sl,'Zero excess '+str(j+1),(x,ya),(x,yb),'8FABB9',1.65,cap='flat')
        for g in (0,1,3,4):
            yy=t+(g+.5)*rh
            line(sl,'Guide for excess '+str(g+1),(x,yy),(x+w,yy),'D6E3EB',1.35,cap='flat')
    barchart=chart(sl,XL_CHART_TYPE.BAR_CLUSTERED,cd,'Excess relative to the selected optimum',(x,t,w,rh*5),(0.,lim))
    barchart.plots[0].gap_width=144
    barchart.plots[0].vary_by_categories=False
    for p,c in zip(barchart.series[0].points,colors):
        p.format.fill.solid();p.format.fill.fore_color.rgb=rgb(c)
        p.format.line.fill.background()
    with block(sl,'Limit on peak gain','The same relative limit applies to each comparison.'):
        for i,(u,v) in enumerate([(197,372),(470,620)]):
            line(sl,'Tolerance marker '+str(i+1),(b,u),(b,v),INK,2.8,'dash',cap='flat')
        text(sl,'Allowed peak excess','0.1% limit',b,168,28.5,INK,True)
    with block(sl,'Exact settings','For a common command selected before the path is known, the reference is either the respective minimum peak or the larger of the two.'):
        text(sl,'Exact comparison','Exact shared tuning',976,168,31.5,INK,True,'left')
        for j,(txt,val,clr) in enumerate([('Individual optima',o['comparison'][0]['text'],ORANGE),('Larger optimum',o['comparison'][1]['text'],TEAL)]):
            y=t+(.5+j)*rh
            text(sl,'Reference '+str(j+1),txt,975,y-1,28.5,INK,False,'left')
            text(sl,'Minimax excess '+str(j+1),val,1553,y-1,36,clr,True)
    with block(sl,'Implementation uncertainty','The reference is the larger nominal optimum. Stiffness and damping can each deviate independently by 0.1 percent.'):
        text(sl,'Independent error condition','Independent stiffness and damping errors',976,402,31.4,INK,True,'left')
        formula(sl,'Coefficient error bounds',['±0.1%'],1018,442,26.5,110,DIM)
        text(sl,'Independent limits','each',1068,442,27.5,DIM,False,'left')
        orb(sl,'Common cap separator',1146,444,3.0,3.0,STEEL)
        text(sl,'Reference under errors','Larger optimum as reference',1168,442,27.5,DIM,False,'left')
        for j,txt in enumerate(['Shared setting','Separate settings']):
            text(sl,'Policy '+str(j+1),txt,975,t+rh*(3.5+j)-1,28.5,INK,False,'left')
    for j,(msg,col) in enumerate([('≥0.1056%',ORANGE),('≤0.08182%',TEAL)]):
        formula(sl,'Bound for '+('sharing' if not j else 'path-specific tuning'),[msg],1553,t+rh*(3.5+j)-1,30.5,193,col,bold=True)
    text(sl,'Design consequence','Path identification restores feasibility',1306,680,35,TEAL,True)
def render(sl,o):
    from sources import sources
    sources(sl)
    create(sl,o)
    with block(sl,'Rotation objective'):
        text(sl,'Dynamic comparison','Inerter tuning in rotation',1399,47,42,INK,True)
        text(sl,'Objective','Minimax excess in peak edgewise tip gain',1399,97,28.3,DIM)
    topology(sl)
    line(sl,'Separation of tests from choices',(949,128),(949,697),HAIR,1.4)
    bars(sl,o)
if __name__=='__main__':
    from sources import tidy
    if len(sys.argv)!=2:
        raise ValueError('Supply an output directory')
    prepare(sys.argv[1],render,tidy)

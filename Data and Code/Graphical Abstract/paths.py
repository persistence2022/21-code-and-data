"""Matched geometry and the P-minus-Q displacement field on a common span."""
from native import *
from rotor import at
X0,X1=408.,913.
CX=(X0+X1)/2
SCALE=(X1-X0)/61.5
TOP=327.;YFAC=76.0
def mx(x):return X0+SCALE*x
def my(e):return TOP-YFAC*e
def shape_edges(o):
    stations=[(0.,o['chord'][0][1]/2)]+[(r-1.5,c/2) for r,c in o['chord']]+[(61.5,o['chord'][-1][1]/2)]
    return [(mx(x),my(e)) for x,e in stations]
def focus(sl,o):
    # A projection fan associates the enlarged offset diagram with the highlighted blade.
    a=at(-20,.70)
    xy=shape_edges(o)
    cap=[(x,y-14) for x,y in xy]
    floor=TOP+18
    with block(sl,'Projection from the rotating blade','The enlarged offsets are drawn from the blade axis. Horizontal and transverse scales differ.'):
        poly(sl,'Span projection',[(a[0],a[1]-4),cap[0],(X0,floor),(a[0],a[1]+6)],'F1F7FB')
        line(sl,'Leading edge projection',(a[0],a[1]-4),cap[0],STEEL,1.4)
        line(sl,'Axis projection',(a[0],a[1]+6),(X0,floor),STEEL,1.4)
        poly(sl,'Expanded offset view',cap+[(X1,floor),(X0,floor)],'EBF4F9')
        poly(sl,'Upper lip',cap+xy[::-1],'D3E7F2')
        vpath(sl,'Projection outline',cap,None,'709BAC',1.5)
        rect(sl,'Axis strip',X0,TOP,X1-X0,floor-TOP,'D3E7F2')
        for end in [cap[0],cap[-1]]:line(sl,'Cross section at '+('root' if end==cap[0] else 'tip'),end,(end[0],floor),STEEL,1.5)
        line(sl,'Blade reference axis',(X0,TOP),(X1,TOP),'95B8C6',1.1,cap='flat')
        line(sl,'Lower edge',(X0,floor),(X1,floor),'537B90',1.6,cap='flat')
        for i,(x,e) in enumerate(o['paths'][0]):
            lo=my(max(e,o['paths'][1][i][1]))
            if i in [0,7]:continue
            line(sl,'Guide station '+str(i),(mx(x),lo),(mx(x),TOP),'8EB1C6',1.1,'sysDot')
    coords=[[(mx(x),my(y)) for x,y in route] for route in o['paths']]
    # The anchor to guide 1 and guide 6 to the tip are common segments.
    for prof,label,col in [(1,'Q',VIOLET),(0,'P',BLUE)]:
        with block(sl,'Path '+label,'Six guide stations. The four intermediate offsets reflect about a common line.'):
            for j in range(1,6):
                line(sl,label+' span '+str(j+1),coords[prof][j],coords[prof][j+1],col,4.8,'dash' if prof else None,cap='flat' if prof else 'rnd')
            for j in range(2,6):
                x,y=coords[prof][j]
                orb(sl,label+' guide '+str(j),x,y,9 if prof else 7.25,9 if prof else 7.25,col if prof else WHITE,col,2 if prof else 3.9,diamond=bool(prof))
    with block(sl,'Shared attachment geometry','The end segments and terminal actions match.'):
        for j in [0,6]:
            line(sl,'Shared segment '+str(j+1),coords[0][j],coords[0][j+1],INK,4.5)
        for j in [0,1,6,7]:
            x,y=coords[0][j];r=4.4 if j<2 else 5.3
            orb(sl,'Common node '+str(j),x,y,r,r,INK)
    with block(sl,'Path key'):
        text(sl,'Root','Root',X0-4,373,26,DIM,False,'left')
        text(sl,'Tip','Tip',X1+4,373,26,DIM,False,'right')
        for j,letter,col in [(0,'P',BLUE),(1,'Q',VIOLET)]:
            x=CX-177+j*190;y=374
            line(sl,'Key for path '+letter,(x,y),(x+76,y),col,4.2,'dash' if j else None,cap='flat')
            r=8 if j else 6.5
            orb(sl,'Marker '+letter,x+38,y,r,r,col if j else WHITE,col,2 if j else 3.55,diamond=bool(j))
            text(sl,'Path '+letter+' label','Path '+letter,x+85,y-2,30,col,True,'left')
def difference(sl,o):
    mid=516.; scale=2.29
    xy=XyChartData();ser=xy.add_series('P minus Q in nm/N')
    raw=o['curve']
    for x,k in raw:ser.add_data_point(x,k)
    def project(p):return mx(p[0]),mid-scale*p[1]
    seg=[];parts=[]
    x,y=raw[0]
    for a,b in raw[1:]:
        if b*y<0:
            cross=x-y*(a-x)/(b-y)
            if abs(max(seg,key=lambda v:abs(v[1]))[1])>.01:parts.append(seg+[(cross,0)])
            seg=[(cross,0)]
        seg.append((a,b))
        x,y=a,b
    if seg:parts.append(seg)
    with block(sl,'Signed difference in deflection','The shaded intervals share the same zero line. Blue indicates higher deflection on P and violet higher deflection on Q.'):
        for k,chunk in enumerate(parts):
            pk=max(chunk,key=lambda v:abs(v[1]))[1]
            if abs(pk)<.15:continue
            pts=[project(p) for p in chunk]
            poly(sl,'Difference lobe '+('P' if pk>0 else 'Q'),[(pts[0][0],mid)]+pts+[(pts[-1][0],mid)],'C4E6F4' if pk>0 else 'E6D9F0')
        line(sl,'Equal deflection',(X0,mid),(X1,mid),'7694A6',1.9,'dash',cap='flat')
        for key in ('peak','trough'):
            x,y=project(o[key])
            line(sl,'Station of '+key,(x,mid),(x,y),BLUE if key=='peak' else VIOLET,1.5,'dash')
    model=chart(sl,XL_CHART_TYPE.XY_SCATTER_LINES_NO_MARKERS,xy,'Spanwise deflection difference',(X0,mid-30*scale,X1-X0,60*scale),(-30,30))
    model.category_axis.minimum_scale=0
    model.category_axis.maximum_scale=61.5
    cur=model.series[0]
    cur.format.line.width=Pt(4.75)
    cur.format.line.color.rgb=rgb(INK)
    with block(sl,'Interior extrema','The largest positive difference is 26.9724 nm/N near 47.2 m. The negative trough is 24.2369 nm/N in magnitude.'):
        for key,col in [('peak',BLUE),('trough',VIOLET)]:
            x,y=project(o[key]);v=o[key][1];sgn=(1 if v>0 else -1)
            orb(sl,'Extremum at '+key,x,y,7.5,7.5,col,WHITE,1.7)
            txt=('%+.1f'%v).replace('-','−')
            text(sl,'Value at '+key,txt,x+sgn*19,y-sgn*11,30,col,True,'left' if sgn>0 else 'right')
        text(sl,'Field label','Deflection per unit tension',X0-1,425,32.3,INK,True,'left')
        formula(sl,'P minus Q',['P','−','Q'],X0+37,463,26.2,84,DIM)
        text(sl,'Deflection units','(nm/N)',X0+85,463,28,DIM,False,'left')
    text(sl,'Inertial contrast','Mass-weighted overlap',CX-69,629,28.2,DIM,False)
    formula(sl,'Difference in inertial cross moments',['Δ',('sub','M','1'),'>0'],CX+146,629,31,139,INK)
    text(sl,'Consequence of the moment gap','Distinct transfer functions',CX,680,35,BLUE,True)
def path_panel(sl,o):
    with block(sl,'Stationary readings','The first-mode coupling, static self compliance and static cross compliance are equal for the two paths.'):
        text(sl,'Stationary comparison','Two cable paths at rest',CX-4,47,42,INK,True)
        text(sl,'Matched quantities','First-mode coupling and two compliances match',CX-4,97,27.2,DIM)
    focus(sl,o)
    difference(sl,o)

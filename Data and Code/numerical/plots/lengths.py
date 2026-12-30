import shutil
from style import *


def draw(home):
    base = home/'run'
    setup(base)
    s = Sheet('S38',h=[184,174],topspace=24,left=[43,42,43,45],bottom=34,right=[11,14,12,14])
    def load(name, panels, original=False):
        rel = ('resolution_results/geometry/locked/refined/' if original else 'closure_checks/')+name+'.csv'
        f = home/rel
        a = pd.read_csv(f,keep_default_na=False)
        dest = s.source/f.name
        shutil.copyfile(f,dest)
        s.prov.append(dict(panels=panels,data=f.name,n=len(a),source=rel,source_sha=sha(f),data_sha=sha(dest)))
        return a if original else a[a.calibration=='locked/refined'].copy()

    a,b,c,d=s.ax
    w=load('witnesses','a')
    ch=load('envelope','a')
    g=load('gaps','b')
    r=load('radii','b')
    fa=load('floor_curve','d')
    sc=load('sign_cases','c',True)
    axes(a,'Distance from root (m)','Cable offset (m)',(-.8,60.4),(-1.49,3.06),
         [0,10,20,30,40,50,60],[-1,0,1,2,3])
    a.fill_between(ch.x_m,0,ch.roof_m,color=PALE,zorder=0)
    curve(a,ch.x_m,ch.roof_m,'Half chord',GREY,':',lw=1.08)
    dash(a,0,GREY)
    for mask,color,lab,sty,mar in [('mmppm',SKY,'Initial fall','-','o'),('ppmmp',VIO,'Initial rise','--','s')]:
        p=w[w.signs==mask].sort_values('station')
        if len(p)!=6: raise ValueError(mask)
        curve(a,p.x_m,p.offset_mid_m,lab,color,sty,mar,[1,2,3,4],sz=3.9,filled=mar=='s')
    pts(a,p.x_m.values[[0,-1]],p.offset_mid_m.values[[0,-1]],None,GREY,'o',4.1,False)
    top(a,3,columnspacing=.7,handlelength=1.4)
    axes(b,'Length error radius (mm)','Signed gap (m)',(-.35,23.35),(-1.16,.55),
         [0,5,10,15,20,23],[-1,-.75,-.50,-.25,0,.25,.50])
    dash(b)
    for name,field,lab,col,sty,mar in [('closure','closure_m','Closure',ORG,'--','o'),
                                       ('screen','last_two_m','Last two spans',GRN,'-','s')]:
        h=r[r.boundary==name]
        x0=500*(h.low_m.iloc[0]+h.high_m.iloc[0])
        curve(b,1000*g.radius_m,g[field],lab,col,sty)
        pts(b,[x0],[0],None,col,mar,4.75,mar=='s')
    top(b)

    low=sc[sc.signs.str.startswith('m')].sort_values('absolute_m')
    flip=lambda x:x.translate(str.maketrans('mp','pm'))
    high=sc.set_index('signs').loc[[flip(k) for k in low.signs]]
    if len(low)!=16 or low.closed.sum()!=1 or low.closed.iloc[0]!=1:
        raise ValueError('Unexpected reflected pairs')
    x=np.arange(2,17)
    u,v=[q.geometric_radius_m.values[1:]*1000 for q in (low,high)]
    axes(c,'Reflected pair rank','Geometric radius (mm)',(1.35,16.7),(18,53),[2,4,6,8,10,12,14,16],[20,25,30,35,40,45,50])
    for j,p,q in zip(x,u,v):
        c.plot([j-.206,j+.206],[p,q],lw=1.0,color=LIGHT,zorder=1)
    pts(c,x-.206,u,'Initial fall',SKY,'o',4.15)
    pts(c,x+.206,v,'Initial rise',VIO,'s',3.7,True)
    top(c)
    axes(d,'Minimum offset (mm)','First geometric radius (mm)',(-.35,24.45),(20.68,21.56),
         [0,4,8,12,16,20,24],[20.7,20.9,21.1,21.3,21.5])
    x=1000*fa.minimum_m.values
    y=500*(fa.low_m.values+fa.high_m.values)
    curve(d,x,y,'Guide 4 at minimum',GRN,'-','D',4,sz=3.75)
    label(d,1.05,21.32,'Increase of',GREY)
    label(d,1.05,21.22,f'{y[-1]-y[0]:.4f} mm',GRN,weight='bold')
    top(d,1)
    s.finish()


if __name__=='__main__':
    draw(Path(sys.argv[1]).resolve())


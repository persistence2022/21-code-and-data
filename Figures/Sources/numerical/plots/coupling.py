from implementation import *
from itertools import combinations

def bounds(w):
    setup(w/'run')
    sheet=Sheet('S52',h=[181,182],topspace=23,left=[48,39,42,40],
                right=[12,12,11,12],bottom=35)
    a,b,c,d=sheet.ax
    folder='coupling_results/formal'
    f=take(sheet,w,folder,'slice','a','profile')
    g=take(sheet,w,folder,'terms','ab','coefficients')
    h=take(sheet,w,folder,'weights','b','controls')
    levels=take(sheet,w,folder,'histogram','c','visits')
    rows=take(sheet,w,folder,'summary','cd','counts')
    assert len(f)==201 and len(g)==2 and len(rows)==36
    cols=[('Single',GREY,'-','s'),('Equal',GOLD,'--','D'),
          ('Slope',GRN,'-','o'),('Envelope',ORG,'--','^')]
    axes(a,'Position along command cut','Response excess (ppm)',(-1.05,1.05),(-5100,4590),
         [-1,-.5,0,.5,1],[-4000,-2000,0,2000,4000])
    dash(a)
    for i,(t,col,m) in enumerate(routes):
        curve(a,f.position,(f[t]-f.target)*1e6,t,col,'--'if i else'-',m,(10+15*i,30),filled=not i)
    top(a,2,handlelength=2.2)

    mat=g.set_index('path').loc[['P','Q'],['b'+str(i) for i in range(9)]].to_numpy()
    alpha=mat[0]-mat[1]
    beta=mat[1]
    nodes=[(beta[j]-beta[i])/(alpha[i]-alpha[j]) for i,j in combinations(range(9),2)if alpha[i]!=alpha[j]]
    x=np.array(sorted(q for q in [*nodes,*h.weight]if .535<=q<=.540))
    target=h.target.iloc[0]
    y=(np.min(x[:,None]*alpha+beta,axis=1)-target)*1e6
    axes(b,'Weight on path P','Lower bound excess (ppm)',(.53477,.54023),(-9.1,2.85),
         [.535,.536,.537,.538,.539,.540],[-8,-6,-4,-2,0,2])
    dash(b)
    curve(b,x,y,None,INK)
    for j,(tag,col,ls,m)in enumerate(cols[2:]):
        v=h[h['is_'+tag.lower()]==1]
        assert len(v)==1
        pts(b,v.weight,(v.minimum-target)*1e6,tag,col,m,5.8,j==0)
    top(b,2,handlelength=1.12)
    example=levels[(levels.group=='radius')&(levels.case==names[0])]
    tens(c)
    axes(c,'Subdivision depth','Rectangles visited',(-.55,21.55),(.68,13500),[0,4,8,12,16,20])
    for j,(tag,col,ls,m)in enumerate(cols):
        t=example[example.rule==tag.lower()]
        assert t.visits.sum()==int(one(rows,group='radius',case=names[0],rule=tag.lower()).boxes)
        curve(c,t.level,t.visits,tag,col,ls,m,(j%3,3),sz=4.1,filled=j==2)
    top(c,4,handlelength=1.42,columnspacing=.85,handletextpad=.37)
    axes(d,'Weight on path P','Cumulative share (%)',(.455,.562),(-4,104),
         [.46,.48,.5,.52,.54,.56],[0,25,50,75,100])
    mark(d,.5)
    for j,(tag,col,ls,m)in enumerate(cols[2:]):
        vals=[]
        for r in rows[rows.rule==tag.lower()].itertuples(index=False):
            leaf=take(sheet,w,folder,Path(r.filename).stem,'d',tag.lower()+'_'+r.group+'_'+r.case.split('load')[-1])
            active=leaf[leaf.single<r.guarded]
            assert len(active)==r.helped
            vals.extend(active.weight)
        z=np.sort(vals)
        assert len(z) in (534,435)
        xx=np.r_[.455,z,.562]
        yy=np.r_[0,100*np.arange(1,len(z)+1)/len(z),100]
        curve(d,xx,yy,tag,col,ls,m,(27,87),filled=j==0,drawstyle='steps-post',sz=4.)
    top(d,2,handlelength=2.2)
    sheet.finish()

if __name__=='__main__':
    bounds(Path(sys.argv[1]).resolve())

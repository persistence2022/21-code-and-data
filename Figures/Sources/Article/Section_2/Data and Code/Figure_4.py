from style import *
def draw():
    f=Sheet(4,h=[174,174],left=[46,42,46,42],right=11)
    a,b,c,d=f.ax
    t=f.take('path/span','a b',subdivision=8)
    k=f.take('ports_basis','c',subdivision=8)
    y=f.take('path/static_flexibility','d',subdivision=8)
    p=pick(t,fixed=1);q=pick(t,fixed=0)

    path_curves(a,p.fraction,p.density*1e9,q.fraction.iloc[:-1],q.density.iloc[:-1]*1e9)
    tens(a)
    axes(a,'Span fraction','Flexibility density (1/GN)',(0,1),None,np.linspace(0,1,6))
    top(a)
    path_curves(b,p.fraction,100*p.cumulative,q.fraction,100*q.cumulative)
    axes(b,'Span fraction','Accumulated flexibility (%)',(0,1),(-3,104),np.linspace(0,1,6),[0,25,50,75,100])
    top(b)
    u=pick(k,path=1);v=pick(k,path=2)
    c.set_xscale('log')
    pos=[0,1,2,4,7,14,29,59,119,239,479,767]
    path_curves(c,u.modes,100*u.fraction,v.modes,100*v.fraction,pos)
    axes(c,'Retained modes','Captured flexibility (%)',(.88,920),(-2,104),[1,3,8,20,50,125,310,768],[0,25,50,75,100],
         ['1','3','8','20','50','125','310','768'])
    c.xaxis.set_minor_locator(ticker.NullLocator())
    top(c)
    scale=y.loading.iloc[-1]/y.mesh.iloc[-1]
    curve(d,y.fraction,scale*y.polynomial,'Integral',INK)
    pts(d,y.fraction,y.loading,'Beam modes',VIO,'o',4.2)
    axes(d,XMX,'Scaled residual flexibility',(-.03,1.03),(-.012,.343),np.linspace(0,1,6),np.arange(0,.321,.08))
    top(d)
    f.finish()


if __name__ == "__main__":
    setup(BASE/'Rendered')
    draw()

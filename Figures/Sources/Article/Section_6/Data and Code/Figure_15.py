from Graphics import *
loads=[(100,'26.39 kN',SKY,'o',False),(500,'131.95 kN',ORG,'s',True)]
def cell(df,n,H,g,t):
    v=df[(df.n_el==n)&(df.H==H)&(df.shape_micro==g)&(df.micro==t)]
    if len(v)!=1:raise ArithmeticError((n,H,g,t))
    return v.iloc[0]
def draw():
    sheet=Sheet(15,rows=3,h=[165,172,164],topspace=[24,22,22,22,23,21],left=[46,45,50,42,45,45],right=[11,13,11,13,11,13],bottom=34)
    a,b,c,d,e,f=sheet.ax
    cases=get(sheet,'b c d','cases')
    axes(a,'Common height or guide index','Offset change (mm)',(-.44,4.44),(-.421,.061),
         np.arange(5),np.linspace(-.4,0.,5),['Mean','2','3','4','5'])
    dash(a)
    h=[]
    for t,label0,_,mar,filled in loads:
        new=get(sheet,'a','newton_'+str(t))
        def val(z,j):
            y=z[['u1','u2','u3','u4']].to_numpy(dtype=float)
            return z.height_m+j*1.2*np.r_[0.,y]
        for j,color,side,mark0 in [(1,SKY,'P','o'),(-1,VIO,'Q','D')]:
            adj=(val(new.iloc[-1],j)-val(new.iloc[0],j))*1.e3
            xx=np.arange(5,dtype=float)+(-.17 if t==100 else .17)
            xx[1:]+=(-.078 if j==1 else .078)

            pts(a,xx[1:],adj[1:],None,color,mark0,4.3,filled)
            if j==1:pts(a,xx[:1],adj[:1],None,INK,'s',4.5,filled)
            h.append(key(side+' '+label0.split()[0],color,'none',mark0,filled))
    outside(a,4,h,columnspacing=.61,handlelength=1.05,handletextpad=.34)
    axes(b,'Geometry and evaluation','First overlap (ppm)',(-.38,2.38),(1.e-10,950),np.arange(3),
         xlab=['Initial','Rematched','Transferred'])
    tens(b,step=2)
    for t,label0,col,m,fill in loads:
        r=[cell(cases,576,8,0,t),cell(cases,576,8,t,t),cell(cases,768,10,t,t)]
        vals=np.array([y.touch*1.e6 for y in r])
        assert min(vals)>0.
        pts(b,np.arange(3)+(-.09 if t==100 else .09),vals,label0,col,m,5.,fill)
    outside(b,2,handlelength=1.12)
    ticks=['384 / 6','576 / 8','768 / 8','768 / 10']
    pairs=cases[(cases.shape_micro==cases.micro)&(cases.micro>0)]
    lo=pairs.joint_lo.min();hi=pairs.joint_hi.max()
    lim=np.array([np.floor(lo*1.e4)-1,np.ceil(hi*1.e4)+1])*1.e-4
    axes(c,'Beam elements / sidebands per side','Minimum common loss (%)',
        (-.45,3.45),lim,np.arange(4),xlab=ticks)
    linear(c.yaxis,5)
    for t,label0,col,m,fill in loads:
        for i,(n,H)in enumerate([(384,6),(576,8),(768,8),(768,10)]):
            if n==768 and H==8 and t==100:continue
            row=cell(cases,n,H,t,t)
            x=i+(-.091 if t==100 else .091)
            if n==768 and H==8:x=i
            bracket(c,x,row.joint_lo,row.joint_hi,col,m,fill,.063)
    outside(c,2,[key(t,col,'none',m,fill)for _,t,col,m,fill in loads],handlelength=1.1)
    axes(d,'Applied setting','Worst loss (%)',(-.41,3.41),(-.018,.705),np.arange(4),
         np.arange(0,.71,.1),['P fit','Q fit','Joint','Retained'])
    dash(d,.1,c=GREY)
    for t,label0,col,m,fill in loads:
        v=get(sheet,'d','transfer_'+str(t))
        for i,(method,owner)in enumerate([(0,0),(0,1),(0,2),(1,2)]):
            if i!=2:
                mat=v[(v.method==method)&(v.owner==owner)]
                assert len(mat)==2
                lo,hi=mat.loss_low_pct.max(),mat.loss_high_pct.max()
            else:
                row=cell(cases,576,8,t,t)
                lo,hi=row.joint_lo,row.joint_hi
            x=i+(-.075 if t==100 else .075)
            bracket(d,x,lo,hi,col,m,fill)
    leg(d,loc='upper left',handlelength=1.1,handles=[key(t,col,'none',m,fill)for _,t,col,m,fill in loads])
    effects=get(sheet,'e','contrasts')
    guide=get(sheet,'f','guides')
    axes(e,'Step in the comparison','Change in loss (ppm)',(-.45,2.45),(-64,68),
         np.arange(3),[-60,-30,0,30,60],['Tension','Rematch','Net'])
    dash(e,0.)
    axes(f,'Guide index','Transverse force (kN)',(0.5,6.5),(-39.,39.),
         np.arange(1,7),[-30,-15,0,15,30])
    dash(f,0.)
    for t,txt,col,m,fill in loads:
        for j,task in enumerate(['force_initial','offsets_loaded','combined']):
            row=one(effects,micro=t,metric='joint',contrast=task)
            bracket(e,j+(-.11 if t==100 else .11),float(row.lo)*1.e4,float(row.hi)*1.e4,col,m,fill,.057)
    outside(e,2,[key(t,col,'none',m,fill)for _,t,col,m,fill in loads],handlelength=1.12)
    for t,txt,col,m,fill in loads:
        sel=guide[(guide.n_el==576)&(guide.micro==t)&(guide.node>0)&(guide.node<7)]
        assert len(sel)==6
        for path,colour,shape,dx in [('P',SKY,'o',-.083),('Q',VIO,'D',.083)]:
            x=sel.node+dx
            val=sel[path+'_N']/1.e3
            f.vlines(x,0,val,lw=1.,color=face(colour,.45),zorder=2)
            pts(f,x,val,None,colour,shape,4.35,fill)
    outside(f,4,h,columnspacing=.61,handlelength=1.05,handletextpad=.34)
    sheet.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

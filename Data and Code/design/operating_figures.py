from pathlib import Path
import sys,os,argparse,json
B=Path(__file__).resolve().parent
C=B.parent
sys.path.insert(0,str(C/'Article/Section_2/Data and Code'))
from style import *
from matplotlib.ticker import FixedLocator
from matplotlib.text import Text
from matplotlib.legend import Legend
from emf_backend import export
FAMILIES=('sector','equal','local','combined')
CODES=('Cyclic','Equal','One blade','Free')
COL=(INK,GRN,GOLD,ORG)
SYM0=('o','s','D','^')
def header(a,n=2,dx=0,width=1,handles=None):
    return a.legend(loc='center',bbox_to_anchor=(.5+dx/a._width,1+a._top*.52/a._height),ncols=n,handles=handles,
           handlelength=1.55*width,columnspacing=1.15,borderaxespad=0.)
def arrow(a,x,y,m,c,label=None,ms=4.4,fill=False,z=3):
    a.plot(x,y,marker=m,ls='none',color=c,mfc=c if fill else 'white',mec=c,mew=1.,ms=ms,label=label,zorder=z)
def bars(a,labels):
    a.grid(axis='y',visible=False)
    a.grid(axis='x',visible=True)
    a.set_yticks(range(len(labels)),labels=labels)
    a.set_ylim(len(labels)-.55,-.5)
    a.tick_params(axis='y',length=0,pad=4)
def mid(d,z):return .5*(np.asarray(d[z+'_lo'])+np.asarray(d[z+'_hi']))
def frame(p,file):
    table=pd.read_csv(p/(file+'.csv'),encoding='utf-8-sig',dtype=str,keep_default_na=False)
    for key in table:
        try:table[key]=table[key].map(float)
        except ValueError:pass
    return table
def pickrow(r,case='n576_H8_T500',command='retain',external=0):
    q=r[(r.case==case)&(r.command==command)&(r.external==external)]
    assert len(q)==1
    return q.iloc[0]
def put(sheet):
    fig=sheet.f
    fig.canvas.draw()
    unit=72/fig.dpi
    renderer=fig.canvas.get_renderer()
    text=[];alerts=[]
    for a in sheet.ax:
        for v in a.lines:
            if not v.get_visible():continue
            p=v.get_transform().transform(v.get_path().vertices)
            q=a.bbox
            if ((p[:,0]<q.x0-1)|(p[:,0]>q.x1+1)|(p[:,1]<q.y0-1)|(p[:,1]>q.y1+1)).any():
                alerts.append(['frame',v.get_label()])
    for s in fig.findobj(match=Text):
        if not s.get_visible()or not s.get_text().strip():continue
        bbox=s.get_window_extent(renderer)
        if bbox.width<1 or bbox.height<1:continue
        x,y,u,v=bbox.extents*unit
        item=[s.get_text(),x,y,u,v,s.get_fontsize()]
        if min(x,y,sheet.w-u,sheet.h-v)<-.25:alerts.append(['edge',s.get_text()])
        for prev in text:
            if min(prev[3],u)-max(prev[1],x)>.6 and min(prev[4],v)-max(prev[2],y)>1.:
                alerts.append(['text',prev[0],s.get_text()])
        text.append(item)
    dest=sheet.root/sheet.name
    fig.savefig(dest.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'})
    fig.savefig(dest.with_suffix('.svg'),metadata={'Date':None,'Creator':'Matplotlib'})
    export(fig,dest.with_suffix('.emf'))
    plt.close(fig)
    print(sheet.name,len(text),'labels',alerts,flush=True)
    if alerts:raise ValueError('Check displayed labels')
def main_figure(source):
    s=Sheet('20',rows=1,cols=2,h=153,topspace=24,bottom=32,left=[36,43],right=10)
    a,b=s.ax
    r=[pickrow(frame(source,f+'_limits'))for f in FAMILIES]
    x=np.arange(4)
    for i,(col,title,c,m)in enumerate([('elastic','Force',VIO,'D'),('stroke','Travel',GRN,'^')]):
        data=np.array([mid(p,col)for p in r])
        pct=100*(data/data[0]-1.)
        a.bar(x+(i-.5)*.335,pct,.29,color=face(c,.73 if i==0 else .36),ec=c,lw=.78,zorder=2)
        arrow(a,x+(i-.5)*.335,pct,m,c,title,ms=4.5,fill=i==1)
    axes(a,'Blade loading','Increase over cyclic (%)',(-.48,3.48),(-4,77),x,[0,20,40,60],CODES)
    header(a)
    ratio=np.linspace(2.60,4.50,97)
    b.axvline(3.60,color=LIGHT,lw=1.,ls=(0,(3,2)))
    for j in [0,1,3]:
        y=r[j]
        t=np.unique(np.r_[ratio,3.60,mid(y,'switch')])
        z=np.minimum(t/mid(y,'elastic'),1./mid(y,'stroke'))
        b.plot(t,z,label=CODES[j],color=COL[j],linestyle=['-','--','-.','-'][j],lw=1.23,
               marker=SYM0[j],ms=4.7,mfc='white'if j==0 else COL[j],markevery=[int(np.argmin(abs(t-3.6)))])
    axes(b,'Allowance ratio (MN/m)','Input per travel (N/μm)',(2.57,4.54),(.049,.143),[2.6,3.1,3.6,4.1,4.5],[.06,.08,.10,.12,.14])
    header(b,3,width=.84)
    put(s)
def projection(source):
    a=frame(source,'governing')
    t=frame(source,'targets')
    f=frame(source,'target_bands')
    s=Sheet('S70',2,2,h=[174,186],left=[40,40,54,41],right=12,topspace=[25,25,24,24],bottom=34,gap=3)
    for l,r in enumerate(s.ax[:2]):
        r.axhline(0.,color=GREY,lw=.76,ls='--')
        marks=a[(a.n==576)&(a.external==l)&(a.P!=a.Q)]
        for z in marks.Omega:r.axvspan(z-.0027,z+.0027,fc=PALE,ec='none',zorder=0)
        for p,c,m,ls in [('P',SKY,'o','-'),('Q',VIO,'D','--')]:
            for n in (576,768):
                v=a[(a.n==n)&(a.external==l)&(a.Omega>=1.024)&(a.Omega<=1.11)]
                if n==576:
                    r.plot(v.Omega,v[p+'_contrast'],color=c,label=p,marker=m,ls=ls,ms=5.0,mfc='white',lw=1.16)
                else:arrow(r,v.Omega,v[p+'_contrast'],'.',c,ms=1.9,fill=True)
        axes(r,'Rotor speed (rad/s)','Upper minus collective (μm/N)',(1.022,1.112),(-2.,2.),[1.03,1.05,1.07,1.09,1.11],[-2,-1,0,1,2])
        header(r)
    c,d=s.ax[2:]
    policies=['P','Q','relative','common']
    for l,color,marker,key in [(0,SKY,'o','Paired'),(1,ORG,'^','Tip only')]:
        sel=t[t.external==l].set_index('objective')
        fixed=f[(f.external==l)&(f.objective=='retained')]
        z=fixed.groupby('path').lower.max()
        mn=(sel.lower+sel.upper)*.5
        rel=max(z.P/mn.P,z.Q/mn.Q)
        shared=max(z.P,z.Q)/max(mn.P,mn.Q)
        val=[rel,mn.relative,shared,mn.common]
        arrow(c,100*(np.array(val)-1.),np.arange(4)+(l-.5)*.24,marker,color,key,ms=5.,fill=l==1)
        for j,p in enumerate(policies):
            line=sel.loc[p]
            if j in [0,1]:offset=[0,-6.4]if j==0 else [-.7,6.5]
            else:offset=[0,6.2]if j==2 else[2,6.4]
            d.annotate(['P','Q','Relative','Cap'][j],(line.k,line.d),xytext=offset,textcoords='offset points',ha='center',va='bottom'if j else 'top',fontsize=8.7,color=color)
        d.plot(sel.loc[policies,'k'],sel.loc[policies,'d'],marker=marker,color=color,mfc='white'if l==0 else color,ms=5.0,label=key,ls='none')
    bars(c,['Fixed, rel.','Tuned, rel.','Fixed, cap','Tuned, cap'])
    c.axvline(.1,color=GREY,ls='--',lw=.93)
    axes(c,'Worst excess (%)','',(-.014,.55),None,[0,.1,.2,.3,.4,.5])
    header(c)
    axes(d,'Stiffness (kN/m)','Damping (kN s/m)',(563.3,570.7),(114.69,115.19),[564,566,568,570],[114.7,114.9,115.1])
    header(d)
    put(s)

def tolerances(source):
    r=frame(source,'joint')
    t=frame(source,'tradeoffs')
    f=frame(source,'frontier')
    m=frame(source,'device').mi_kg.iloc[0]
    s=Sheet('S71',2,2,h=[177,181],left=[45,60,53,45],right=13,topspace=[24,24,24,24],bottom=34,gap=3)
    a,b,c,d=s.ax
    for pol,label,co,marker in [('separate','Separate',SKY,'o'),('common','Shared',VIO,'D')]:
        sub=f[f.policy==pol]
        a.plot(sub.dm,sub.dk_dd,color=co,ls='-' if pol=='separate' else '--',lw=1.07,zorder=2)
        arrow(a,sub.dm,sub.dk_dd,marker,co,label,ms=5.4,fill=pol=='common')
    a.axhline(1000,color=GREY,ls='--',lw=.8,zorder=1)
    axes(a,'Inertance tolerance (ppm)','Tuning tolerance (ppm)',(-10,255),(-80,1410),[0,50,100,150,200,250],[0,250,500,750,1000,1250])
    header(a)
    b.axvline(0,color=GREY,lw=.88,zorder=0)
    t=t.set_index('effect').loc[['m_coarse','m_fine','m_both','kd_separate','kd_common']]
    for i,v in enumerate(t.itertuples()):
        b.plot([-v.pass_margin,v.rejection_margin],[i,i],lw=1.,c=LIGHT)
    arrow(b,-t.pass_margin,np.arange(5),'o',GRN,'Feasible',ms=5.2)
    arrow(b,t.rejection_margin,np.arange(5),'^',ORG,'Excluded',ms=5.1,fill=True)
    bars(b,['59 on 576','59 on 768','58 on both','774 separate','377 shared'])
    axes(b,'Excess minus 1000 ppm (ppm)','',(-3.4,4.48),None,[-3,-2,-1,0,1,2,3,4])
    header(b)
    c.axvline(1000,color=GREY,lw=.88,ls='--',zorder=0)
    ex=r.groupby('id').excess_U.max()
    cats=['common_fixed','common_unknown','separate_fixed','separate_unknown','measured']
    yloc=np.array([0.,0.,1.,1.,1.])
    for y,group in [(0,cats[:2]),(1,cats[2:])]:
        points=ex.loc[group]
        c.plot([points.min(),points.max()],[y,y],color=GREY,lw=1.,zorder=1)
    for j,(sel,col,marker,label)in enumerate([([0,2],INK,'s','Nominal'),([1,3],ORG,'^','Robust'),([4],GRN,'o','Adjusted')]):
        val=ex.loc[[cats[k]for k in sel]]
        arrow(c,val,yloc[sel],marker,col,label,ms=5.,fill=j==1)
    bars(c,['Shared','Separate'])
    axes(c,'Excess bound (ppm)','',(860,1560),None,[900,1100,1300,1500])
    header(c,3,width=.55)
    near=sorted(r.loc[(r.id=='separate_origin')&(r.path=='P'),'lead_w'].values)
    nu=np.unique(np.r_[np.linspace(5,9,257),near])
    delta=1.e-4
    d.axhline(0,color=GREY,lw=.88,zorder=1)
    for j,(ref,col,marker,label)in enumerate([(0.,ORG,'^','Fixed'),(7.,GRN,'o','Adjusted')]):
        val=m*delta*(ref**2-nu**2)
        d.plot(nu,val,c=col,lw=1.32,ls='--'if j==0 else'-',label=label,marker=marker,ms=4.2,mfc='white'if j==1 else col,markevery=[int(np.argmin(abs(nu-v)))for v in near])
    axes(d,'Harmonic frequency (rad/s)','Real stiffness shift (N/m)',(4.95,9.05),(-800,275),[5,6,7,8,9],[-750,-500,-250,0,250])
    header(d)
    put(s)
def spatial(source):
    r=frame(source,'combined_realization')
    f=frame(source,'combined_limits')
    t=frame(source,'concentration')
    l=frame(source,'allocation')
    s=Sheet('S72',2,2,h=[182,184],left=[45,45,52,42],right=[12,14,10,13],topspace=25,bottom=34,gap=3)
    a,b,c,d=s.ax
    x=np.arange(3)
    for j,(col,label,co,m0)in enumerate([('elastic','Force',VIO,'D'),('stroke','Travel',GRN,'^')]):
        ident=pickrow(f)[col+'_id']
        y=r[(r.id==ident)&(r.quantity==col)].iloc[0]
        a1=np.array([y[q+'_share']for q in 'CLU'])*100.
        a2=np.array([y['f'+q+'_re']**2+y['f'+q+'_im']**2 for q in '123'])*100.
        for ax,v,base in [(a,a1,100./3.),(b,a2,.055)]:
            shift=x+(j-.5)*.22
            for k,h in zip(shift,v):ax.plot([k,k],[base,h],c=face(co,.66),lw=2.3,zorder=2)
            arrow(ax,shift,v,m0,co,label,ms=5.4,fill=j==1)
    a.axhline(100/3.,ls='--',color=GREY,lw=.9,zorder=1)
    axes(a,'Cyclic sector','Squared load share (%)',(-.45,2.45),(30.4,36.15),x,[31,32,33,34,35,36],['Collective','Lower','Upper'])
    axes(b,'Blade','Squared load share (%)',(-.45,2.45),(.05,160),x,[.1,1,10,100],['1','2','3'])
    b.set_yscale('log')
    b.set_yticks([.1,1,10,100],['0.1','1','10','100'])
    b.yaxis.set_minor_locator(ticker.NullLocator())
    header(a);header(b)
    c.axvline(3.89,ls='--',color=GREY,lw=.94)
    for z,co,m0,lab in [(0,SKY,'o','Paired'),(1,ORG,'^','Tip only')]:
        i=l[l.external==z]
        for m,fam in enumerate(FAMILIES):
            lo=i[fam+'_switch_lo'].min();hi=i[fam+'_switch_hi'].max()
            y=m+(z-.5)*.31
            c.plot([lo,hi],[y,y],lw=1.42,color=co,marker=m0,ms=4.4,mfc='white'if z==0 else co,label=lab if m==0 else None)
    bars(c,list(CODES))
    axes(c,'Switch ratio (MN/m)','',(3.820,4.086),None,[3.85,3.90,3.95,4.,4.05])
    header(c)
    v=t[(t.case=='n576_H8_T500')&(t.command=='retain')&(t.external==0)].sort_values('cap')
    for j,(column,label,co,m0,limit)in enumerate([('elastic','Force',VIO,'D',18000.),('stroke','Travel',GRN,'^',5000.)]):
        xx=v.cap.values
        yy=limit/mid(v,column)
        d.plot(xx,yy,color=co,lw=1.2,ls='-' if column=='elastic' else '--',zorder=2)
        arrow(d,xx,yy,m0,co,label,ms=4.7,fill=j==1)
    axes(d,'Maximum blade amplitude fraction','Input at each limit (N)',(.55,1.028),(345,690),[.6,.7,.8,.9,1.],[400,500,600])
    header(d)
    put(s)
INPUTS={'20':[p+'_limits'for p in FAMILIES],'S70':['governing','targets','target_bands'],
        'S71':['joint','tradeoffs','frontier','device'],'S72':['combined_realization','combined_limits','concentration','allocation']}
PANELS={'20':['ab','ab','a','ab'],'S70':['ab','cd','c'],'S71':['cd','b','a','d'],'S72':['ab','ab','d','c']}
def dataset(name):
    if name=='device':src=C/'numerical/cross_results/n576_H8_load0/C'
    elif name in ('frontier','concentration'):src=B/'results'
    else:src=C/'operating/results'
    return src/(name+'.csv')
def data(path,which=None):
    import shutil
    path.mkdir(parents=True,exist_ok=True)
    for name in sorted({n for seq in INPUTS if not which or seq in which for n in INPUTS[seq]}):
        p=dataset(name)
        shutil.copyfile(p,path/p.name)
def makeindex(folder,seq):
    import hashlib,csv
    def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
    result=[]
    for name,panels in zip(INPUTS[seq],PANELS[seq],strict=True):
        p=dataset(name)
        q=folder/'data'/p.name
        with q.open(encoding='utf-8-sig',newline='')as stream:
            count=sum(1 for row in csv.reader(stream))-1
        result.append(dict(panels=panels,data=p.name,source=p.relative_to(C).as_posix(),n=count,data_sha=digest(q),source_sha=digest(p)))
    with (folder/'data_sources.csv').open('w',encoding='utf-8-sig',newline='')as stream:
        writer=csv.DictWriter(stream,fieldnames=list(result[0]))
        writer.writeheader()
        writer.writerows(result)
def produce(root,source=None,which=None):
    import shutil
    root=Path(root).resolve()
    if root.is_relative_to(C):raise ValueError('Use a separate work directory')
    root.mkdir(parents=True,exist_ok=True)
    if source is None:
        source=root/'inputs'
        data(source,which)
    setup(root)
    for seq,render in zip(INPUTS,[main_figure,projection,tolerances,spatial],strict=True):
        if which and seq not in which:continue
        render(source)
        folder=root/('Figure_'+seq)/'data'
        for n in INPUTS[seq]:shutil.copyfile(source/(n+'.csv'),folder/(n+'.csv'))
        makeindex(folder.parent,seq)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--work',type=Path,required=True)
    ap.add_argument('--part',choices=('article','supplement','all'),default='all')
    a=ap.parse_args()
    which={'article':('20',),'supplement':('S70','S71','S72'),'all':None}
    produce(a.work,which=which[a.part])

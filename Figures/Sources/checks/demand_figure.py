import sys,csv,hashlib,shutil,json
from pathlib import Path
from collections import defaultdict
from locations import SOURCE
sys.path.insert(0,str(SOURCE/'plots'))
import style as st
from matplotlib.text import Text
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
from emf_backend import export
H=Path(__file__).resolve().parent
INK,BLUE,RED,VIO,GREEN,GREY,ICE,MID=st.INK,st.SKY,st.ORG,st.VIO,st.GRN,st.GREY,st.ICE,st.LIGHT
colors=[INK,GREEN,RED]
sid=('C','L','U')
shapes=['o','v','^']
base='n576_H8_T500'
choice='retain'
casekey='576_8_500_retain'
def need(cond,*why):
    if not cond:raise ValueError(why)
def read(f):
    with f.open(encoding='utf-8-sig',newline='')as x:return list(csv.DictReader(x))
def sha(f):
    with f.open('rb')as x:return hashlib.file_digest(x,'sha256').hexdigest()
def select(arr,**where):
    return [r for r in arr if all(r[k]==str(v)for k,v in where.items())]
def one(arr,**where):
    z,=select(arr,**where)
    return z
def mid(r,k):return .5*(float(r[k+'_lo'])+float(r[k+'_hi']))
def series(rows,k):return np.array([float(r[k])for r in rows])
def span(rows,k):
    return min(series(rows,k+'_lo')),max(series(rows,k+'_hi'))
def sym(color,marker,label,fill=False,ls='none'):
    return Line2D([],[],color=color,label=label,marker=marker,markersize=4.1,mew=.97,
                  mfc=color if fill else 'white',lw=1.12,ls=ls)
def place(ax,x,y,c,m,fill=False,size=4.7,order=4):
    return ax.plot(x,y,marker=m,mew=1.,mfc=c if fill else 'white',ms=size,color=c,ls='none',zorder=order)
def whisker(ax,x,lo,hi,c=INK,lw=1.14,v=True):
    xy=[x,x] if v else [lo,hi]
    pos=[lo,hi] if v else [x,x]
    ax.plot(xy,pos,color=c,lw=lw,solid_capstyle='round',zorder=3)
def marker_legend(ax,paths,cols=0,width=1.35,spacing=1.06):
    return ax.legend(handles=paths,ncol=cols or len(paths),loc='lower center',bbox_to_anchor=(.5,1.042),
                 handlelength=width,columnspacing=spacing,markerfirst=True,borderpad=0,borderaxespad=0,
                 handletextpad=.4,fontsize=9.)
def zero(ax,h=True):
    f=ax.axhline if h else ax.axvline
    f(0,color=GREY,ls=(0,(4,2)),lw=.82,zorder=2)
def axis(ax,x,y,grid='y'):
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.grid(axis=grid)
class Evidence:
    def __init__(self,data,root,label,height,box):
        self.data=data
        self.label=label
        self.directory=root/('Figure_'+label)
        self.directory.mkdir(parents=True,exist_ok=True)
        self.entries=[]
        self.h=height
        self.w=st.W
        self.spec=one(json.loads((H/'placements.json').read_text('utf8')),id=label)
        self.sheet=st.plt.figure(figsize=(self.w/72.,height/72.))
        self.frames=[]
        for tok,rect in zip(self.spec['panels'],box,strict=True):
            x,y,left,top,w,h=rect
            self.sheet.text(x/self.w,1.-y/self.h,'('+tok+')',ha='left',va='center',
                            fontsize=st.PANEL,fontweight='bold')
            self.frames.append(self.sheet.add_axes([left/self.w,1-(top+h)/self.h,w/self.w,h/self.h]))
    def source(self,panels,file):
        path=self.data/(file+'.csv')
        dest=self.directory/'data'/path.name
        dest.parent.mkdir(exist_ok=True)
        need(not dest.exists(),'Use a fresh destination for each plot')
        shutil.copyfile(path,dest)
        rows=read(dest)
        self.entries.append((panels,dest.name,len(rows),'demand/'+file+'.csv',sha(path),sha(dest)))
        return rows
    def save(self):
        directory=self.directory
        with (directory/'data_sources.csv').open('w',encoding='utf8',newline='')as out:
            w=csv.writer(out,lineterminator='\n')
            w.writerow('panels data n source source_sha data_sha'.split())
            w.writerows(self.entries)
        (directory/'caption.txt').write_text(self.spec['plain']+'\n',encoding='utf8')
        fig=self.sheet
        for ax in self.frames:ax.tick_params(axis='both',labelsize=9.)
        fig.canvas.draw()
        renderer=fig.canvas.get_renderer()
        boxes=[]
        for t in fig.findobj(Text):
            if not t.get_visible()or not t.get_text().strip():continue
            bounds=t.get_window_extent(renderer)
            if min(bounds.width,bounds.height)<1.:continue
            a,b,c,d=np.array(bounds.extents)*72./fig.dpi
            need(min(a,b,self.w-c,self.h-d)>=-.05,self.label,'clipped',t.get_text(),a,b,c,d)
            for prior,name in boxes:need(not bounds.overlaps(prior),self.label,'text collision',name,t.get_text())
            boxes.append((bounds,t.get_text()))
        for ax in self.frames:
            lg=ax.get_legend()
            if lg is not None:need(lg.get_window_extent(renderer).ymin>ax.bbox.ymax,self.label,'Legend on data')
        stem=directory/directory.name
        fig.savefig(stem.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'})
        fig.savefig(stem.with_suffix('.svg'),metadata={'Date':None,'Creator':'Matplotlib'})
        export(fig,stem.with_suffix('.emf'))
        st.plt.close(fig)
        print(directory.name,'panels',len(self.frames),'labels checked',len(boxes),'tables',len(self.entries),flush=True)
def tile(col,row,h=116,delta=171,left=41,right=9):
    x=col*st.W/2
    y=delta*row
    return (x+3,y+9,x+left,y+23,st.W/2-left-right,h)

def demand(data,root):
    f=Evidence(data,root,'19',514,[tile(0,0),tile(1,0,left=71),
               tile(0,1,left=48),tile(1,1,left=49),tile(0,2,left=47),tile(1,2,left=56)])
    a,b,c,d,e,g=f.frames
    raw=f.source('a','exchange/response_grid')
    env=f.source('acd','evidence/envelopes')
    gathered=f.source('b','evidence/restricted')
    dif=f.source('cd','evidence/by_channel')
    cap=f.source('ef','evidence/capacity')
    which=select(env,case=base,command=choice,receiver=0)
    primary=[v for v in raw if v['id'].startswith(casekey+'_0_')]
    abscissa=np.linspace(5.,9.,161)[48:105]
    groups=defaultdict(list)
    for v in primary:groups[float(v['omega'])].append(v)
    need(all(len(groups[w])==9 for w in abscissa),'Point count')
    styles=[('tip','Tip',INK,'-','o'),('elastic','Force',VIO,(0,(5,2)),'D'),('stroke','Travel',GREEN,(0,(2,1.45)),'^')]
    handles=[]
    for key,name,col,ls,m in styles:
        top=one(which,quantity=key)
        value=mid(top,'band')
        ys=[max(float(v[key])if key=='tip'else mid(v,key) for v in groups[w])/value for w in abscissa]
        a.plot(abscissa,ys,ls=ls,color=col,lw=1.23)
        target=float(top['frequency'])
        a.plot([target]*2,[.4,1.],ls=(0,(1.8,2.2)),lw=.68,color=col)
        place(a,target,1.,col,m)
        handles.append(sym(col,m,name,ls=ls))
    a.set_xticks([6.2,6.5,6.8,7.1,7.4,7.6]);a.set_yticks([.4,.6,.8,1.])
    a.set(xlim=(6.2,7.6),ylim=(.4,1.045))
    axis(a,'Carrier frequency (rad/s)','Fraction of own peak')
    marker_legend(a,handles,width=2.)

    labels=[]
    for j,(name,ch) in enumerate([('elastic','0_1'),('elastic','2_3'),('stroke','0_1'),('stroke','2_3')]):
        r=[t for t in gathered if t['sample_id'].endswith(ch) and t['quantity']==name]
        need(len(r)==(24 if ch=='0_1'else 16),'Witness groups')
        labels.append(('Force'if name=='elastic'else 'Travel')+('   C'if ch=='0_1'else '   U'))
        x1,x2=span(r,'frequency_pct'),span(r,'gain_pct')
        v=3-j
        b.plot([np.mean(x1),np.mean(x2)],[v+.13,v-.13],color=MID,lw=1.1)
        for val,y,t in [(x1,v+.13,GREY),(x2,v-.13,RED)]:
            whisker(b,y,*val,t,2.1,False)
            b.plot([val[0],val[1]],[y,y],marker='|',ms=5.5,lw=1.,color=t)
        place(b,np.mean(x1),v+.13,GREY,'s',False,3.4)
        place(b,np.mean(x2),v-.13,RED,'o',True,3.4)
    b.set(ylim=(-.48,3.5),xlim=(0,21.4));b.set_xticks([0,5,10,15,20])
    b.set_yticks([3,2,1,0],labels);b.tick_params(axis='y',length=0,pad=4.)
    axis(b,'Increase from tip witness (%)','','x')
    marker_legend(b,[sym(GREY,'s','Same channel'),sym(RED,'o','All channels',True)])
    for ax,key,ylim,yt,ylab in [(c,'elastic',(800,3630),[1000,1500,2000,2500,3000,3500],'Force'),
                     (d,'stroke',(-1660,3680),[-1000,0,1000,2000,3000],'Travel')]:
        groups=select(dif,quantity=key)
        gov=one(which,quantity=key)
        symbols=[]
        for j,(name,col,m)in enumerate(zip(('Collective','Lower','Upper'),colors,shapes)):
            x=[];y=[];bounds=[]
            for omega in (.75,1.,1.27):
                vals=select(groups,sector=j+1,Omega=omega)
                need(len(vals)==49,'Distinct settings')
                point=one(vals,command=choice,case=base)
                x.append(omega);y.append(mid(point,'ppm'));bounds.append(span(vals,'ppm'))
                if float(gov['Omega'])==omega and int(gov['sector'])==j+1:
                    ax.plot(omega,y[-1],mfc='white',mec=col,marker='o',ms=10.,mew=.85,zorder=3)
            ax.plot(x,y,color=col,lw=.99,ls=['-',(0,(5,2)),(0,(2,2))][j],zorder=2)
            for xx,lr in zip(x,bounds):whisker(ax,xx,*lr,col,1.22)
            place(ax,x,y,col,m,j!=0,4.3)
            symbols.append(sym(col,m,name,j!=0))
        ax.set_xticks([.75,1.,1.27],['0.75','1.00','1.27'])
        ax.set_yticks(yt)
        ax.set(xlim=(.697,1.32),ylim=ylim)
        if ylim[0]<0:zero(ax)
        axis(ax,'Rotor speed (rad/s)',ylab+' difference (ppm)')
        marker_legend(ax,symbols,width=.95)
    focus=select(cap,case=base)
    for i,name in enumerate(['P','Q','joint','retain']):
        a0=one(focus,command=name,basis='tip')
        b0=one(focus,command=name,basis='band')
        xx,yy=mid(a0,'switch_MNm'),mid(b0,'switch_MNm')
        y=3-i
        e.plot([xx,yy],[y+.097,y-.097],color=MID,lw=1.2)
        place(e,xx,y+.097,GREY,'s',False,4.1)
        place(e,yy,y-.097,RED,'o',True,4.25)
    e.set_yticks([3,2,1,0],['P','Q','Joint','Retain'])
    e.set_xticks(np.arange(3.3,4.36,.2))
    e.set(xlim=(3.22,4.37),ylim=(-.5,3.5))
    e.tick_params(axis='y',length=0,pad=4.)
    axis(e,'Switch ratio (MN/m)','','x')
    marker_legend(e,[sym(GREY,'s','At tip peak'),sym(RED,'o','Full band',True)])
    hs=[]
    upper=select(focus,command=choice)
    bands=[one(upper,basis=v)for v in ['tip','band']]
    g.axvspan(float(bands[0]['switch_MNm_hi']),float(bands[1]['switch_MNm_lo']),color='#EDF4F6',lw=0,zorder=-2)
    for z,name,col,m,fill,ls in zip(bands,['At tip peak','Full band'],[GREY,RED],['s','o'],[0,1],[(0,(5,2)),'-']):
        point=mid(z,'switch_MNm')
        xx=np.array([2.9,point,4.35])
        u=mid(z,'travel');force=mid(z,'force')
        yy=np.minimum(xx/force,1./u)
        g.plot(xx,yy,color=col,ls=ls,lw=1.32)
        place(g,point,yy[1],col,m,fill,4.7)
        hs.append(sym(col,m,name,fill,ls))
    g.set_xticks([3.,3.3,3.6,3.9,4.2])
    g.set_yticks([.10,.11,.12,.13,.14])
    g.set(xlim=(2.9,4.35),ylim=(.097,.143))
    axis(g,'Allowance ratio (MN/m)','Input per travel limit (N/μm)')
    marker_legend(g,hs,width=1.65)
    f.save()

def interference(data,root):
    f=Evidence(data,root,'S65',534,[tile(j,i,h=136 if i==2 else 116,left=49)for i in range(3)for j in range(2)])
    a,b,c,d,e,g=f.frames
    chan=f.source('a','evidence/by_channel')
    terms=f.source('b','evidence/shape')
    subset=f.source('cdef','orders/subsets')
    allcases=select(chan,case=base,command=choice)
    inds=np.arange(9)
    a.axvspan(2.5,5.5,fc='#F0F5F8',lw=0,zorder=-4)
    for i,(col,name,key,m)in enumerate(zip([GREY,GREEN,RED],['Carrier','Norm','Envelope'],
            ['centre_stroke','energy_stroke','stroke'],['s','v','o'])):
        vals=sorted(select(allcases,quantity=key),key=lambda r:r['id_P'])
        need(len(vals)==9,'All travelling waves')
        x=inds+(i-1)*.24
        y=[mid(r,'ppm')for r in vals]
        for xx,v in zip(x,y):whisker(a,xx,0.,v,col,.88)
        place(a,x,y,col,m,i==2,3.55)
    zero(a)
    a.set(ylim=(-1770,3860),xlim=(-.67,8.67))
    a.set_xticks(inds,[letter+str(i) for i in [1,2,3]for letter in sid])
    a.set_yticks([-1000,0,1000,2000,3000])
    axis(a,'Input and speed index','Travel difference (ppm)')
    marker_legend(a,[sym(GREY,'s','Carrier'),sym(GREEN,'v','Norm'),sym(RED,'o','Envelope',1)],width=1.0)
    level=select(terms,basis='stroke',quantity='stroke')
    subset=select(subset,basis='stroke')
    for j,(suffix,col,symb)in enumerate([('1_1',INK,'o'),('2_2',GREEN,'v')]):
        rows=[u for u in level if u['P'].endswith(suffix)]
        need(len(rows)==4 and all(int(z['norm_sign'])==1 and int(z['full_sign'])==-1 for z in rows),'Reversal')
        v=one(rows,P=casekey+'_0_'+suffix)
        for i,field in enumerate(['log_norm','log_mag','log_phase','log_total']):
            if i==0:
                z=series(rows,field)*1.e6;pt=float(v[field])*1.e6
                cap=(min(z),max(z))
            else:
                cap=np.array(span(rows,field))*1.e6;pt=mid(v,field)*1.e6
            x=i+(2*j-1)*.16
            b.bar(x,pt,width=.285,facecolor=['#CADBE5','#B5DFD6'][j],edgecolor=col,lw=.68)
            whisker(b,x,*cap,col,1.3)
            place(b,x,pt,col,symb,True,3.9)
    b.set_xticks(range(4),['Norm','Magnitude','Phase','Total'])
    b.set_yticks([-400,-200,0,200,400])
    b.set(xlim=(-.57,3.53),ylim=(-445,423))
    zero(b);axis(b,'Contribution at common carrier','Log ratio (millionths)')
    marker_legend(b,[sym(INK,'o','C2',True),sym(GREEN,'v','L3',True)])
    for j,(letter,suffix) in enumerate([('C2','1_1'),('L3','2_2')]):
        ax=(c,d)[j];ar=(e,g)[j]
        chosen=[r for r in subset if r['P'].endswith(suffix)]
        need(len(chosen)==4*154,'Subset count')
        kk=list(range(-8,0))+list(range(1,9))
        for i,(method,col,m)in enumerate([('one',GREEN,'s'),('omit',VIO,'D')]):
            x,y,lo,hi=[],[],[],[]
            for u in kk:
                w=select(chosen,method=method,n1=u)
                row=one(w,P=casekey+'_0_'+suffix)
                x.append(u+(i-.5)*.24);y.append(mid(row,'gap_ppm'))
                common=span(w,'gap_ppm')
                lo.append(common[0]);hi.append(common[1])
            for xx,y0,y1 in zip(x,lo,hi):whisker(ax,xx,y0,y1,col,1.)
            place(ax,x,y,col,m,i==1,3.6)
        zero(ax)
        ax.set_xlim(-8.72,8.72)
        ax.set_xticks([-8,-6,-4,-2,0,2,4,6,8])
        ax.set_xticklabels(['−8','−6','−4','−2','0','2','4','6','8'])
        limits=((-233,170),(-105,421))[j]
        yt=([-200,-100,0,100],[-100,0,100,200,300,400])[j]
        ax.set_ylim(limits);ax.set_yticks(yt)
        axis(ax,'Signed sideband order',letter+' difference (ppm)')
        marker_legend(ax,[sym(GREEN,'s','Add one'),sym(VIO,'D','Omit one',True)],width=1.12)
        pair=select(chosen,method='two')
        joint=defaultdict(list)
        for r in pair:joint[int(r['n1']),int(r['n2'])].append(int(r['direction']))
        need(len(joint)==120 and all(len(w)==4 and len(set(w))==1 and w[0]for w in joint.values()),'Unresolved sign among cases')
        ar.set_xlim(-.7,14.7);ar.set_ylim(-.7,14.7)
        ar.plot([0,14],[0,14],color=ICE,lw=.6,ls=(0,(2,2)),zorder=1)
        ar.axvspan(6.5,7.5,fc='#EAF3F8',lw=0,zorder=-4)
        ar.axhspan(7.5,8.5,fc='#EAF3F8',lw=0,zorder=-4)
        larger=0
        for (m,n),sig in joint.items():
            x=kk.index(n)-1
            y=kk.index(m)
            need(0<=y<=x<15,'Signed order pairs')
            if sig[0]==-1:
                larger+=1
                place(ar,x,y,VIO,'D',True,4.45)
            else:place(ar,x,y,BLUE,'o',False,3.)
        ar.set_xticks([0,2,4,6,7,9,11,13],[str(x).replace('-','−') for x in (-7,-5,-3,-1,1,3,5,7)])
        ar.set_yticks([0,2,4,6,8,10,12,14],['−8','−6','−4','−2','1','3','5','7'])
        ar.set_xlabel('Larger signed order')
        ar.set_ylabel('Smaller signed order')
        need(larger==(15,1)[j],'Unexpected count')
        ar.text(.042,.9,letter+'     '+str(larger)+' of 120',color=VIO,fontsize=9.9,
                va='center',ha='left',weight='bold',transform=ar.transAxes)
        ar.text(.042,.775,['All include +1','Only −2 and +1'][j],va='center',ha='left',
                fontsize=9.,transform=ar.transAxes)
        marker_legend(ar,[sym(BLUE,'o','P larger'),sym(VIO,'D','Q larger',True)],width=1.25)
    f.save()

def support(data,root):
    f=Evidence(data,root,'S66',358,[tile(j,i,121,179,left=(48 if i==0 else 46),right=9)for i in range(2)for j in range(2)])
    a,b,c,d=f.frames
    levels=f.source('ab','evidence/resolution')
    for j,(ax,key,numbers,against,ylim,yt,xlab)in enumerate([
           (a,'n',(384,576),'against_n768_ppm',(-19.6,14.4),[-15,-10,-5,0,5,10],'Elements'),
           (b,'H',(6,8),'against_H10_ppm',(-.56,.56),[-.5,-.25,0,.25,.5],'Orders on each side')]):
        for i,(name,col,m)in enumerate([('tip',INK,'o'),('elastic',VIO,'D'),('stroke',GREEN,'^')]):
            for u,n in enumerate(numbers):
                r=select(levels,quantity=name,**{key:n})
                need(len(r)==24,'Resolution subset')
                lo,hi=span(r,against)
                xx=u+.21*(i-1)
                whisker(ax,xx,lo,hi,col,1.32)
                place(ax,[xx,xx],[lo,hi],col,m,i==1,4.16)
        zero(ax);ax.set_xticks([0,1],[str(k)for k in numbers])
        ax.set_yticks(yt)
        ax.set(xlim=(-.48,1.48),ylim=ylim)
        axis(ax,xlab,'Peak difference (ppm)')
        marker_legend(ax,[sym(INK,'o','Tip'),sym(VIO,'D','Force',1),sym(GREEN,'^','Travel')])
    for i,k in enumerate(['primary/channels','refined/fine_peaks']):
        data0=f.source('c',k)
        for j,(key,col,m) in enumerate([('tip',INK,'o'),('elastic',VIO,'D'),('stroke',GREEN,'^')]):
            r=select(data0,quantity=key)
            x=np.sort((series(r,'upper')/series(r,'lower')-1)*1.e6)
            need(len(r)==882 and min(x)>0,'Width')
            c.plot(np.log10(x),np.arange(1,len(x)+1)*100/len(x),lw=1.25,color=col,
                    ls=('-', (0,(3.5,2.25)))[i],drawstyle='steps-post')
            ii=np.arange(47+47*j+15*i,len(x)-15,192)
            place(c,np.log10(x[ii]),(ii+1)*100/len(x),col,m,j==1,3.92)
    c.set_xticks([-3,-2,-1,0,1],['0.001','0.01','0.1','1','10'])
    c.set(xlim=(-3.58,1.09),ylim=(-2.,104.))
    c.set_yticks([0,25,50,75,100])
    axis(c,'Relative interval width (ppm)','Cumulative share (%)')
    marker_legend(c,[sym(INK,'o','Tip'),sym(VIO,'D','Force',1),sym(GREEN,'^','Travel'),Line2D([],[],color=GREY,label='Initial',lw=1.2),
                  Line2D([],[],color=GREY,label='Refined',ls=(0,(3.5,2.25)),lw=1.2)],width=1.2,spacing=.60)
    for data0,col,ls in [(f.source('d','primary/solver_check'),BLUE,'-'),(f.source('d','exchange/energy_check'),RED,(0,(4,2)))]:
        x=np.sort([max(float(z)for k,z in row.items() if k.endswith('_rel'))for row in data0])
        need(min(x)>0.,'Log scale')
        d.plot(np.log10(x),np.arange(1,len(x)+1)*100/len(x),lw=1.36,ls=ls,color=col,drawstyle='steps-post')
    d.set_xticks([-15,-14,-13,-12],['1e−15','1e−14','1e−13','1e−12'])
    d.set(xlim=(-15.64,-11.80),ylim=(-2,104))
    d.set_yticks([0,25,50,75,100])
    axis(d,'Relative coefficient difference','Cumulative share (%)')
    marker_legend(d,[Line2D([],[],color=BLUE,label='Port solution',lw=1.2),
                  Line2D([],[],color=RED,label='Full coordinates',ls=(0,(4,2)),lw=1.2)])
    f.save()

def render(data,root):
    data,root=Path(data).resolve(strict=True),Path(root).resolve()
    need(not(root.is_relative_to(H.parent)or H.parent.is_relative_to(root)),'Separate plot tree')
    st.setup(root)
    for script in [demand,interference,support]:script(data,root)
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description='Print-scale vector plots of the device spectra. All data are read from the evaluated cases.')
    p.add_argument('work',type=Path)
    options=p.parse_args()
    render(H.parent/'demand',options.work/'figures')


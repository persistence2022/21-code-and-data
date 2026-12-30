import os,csv,hashlib,shutil,json
from pathlib import Path
from collections import defaultdict
import style as st
from matplotlib.text import Text
from matplotlib.lines import Line2D
import numpy as np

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
                 handletextpad=.50,fontsize=9.)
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
        self.spec={'panels':'abcdef'}
        self.sheet=st.plt.figure(figsize=(self.w/72.,height/72.))
        self.frames=[]
        for tok,rect in zip(self.spec['panels'],box,strict=True):
            x,y,left,top,w,h=rect
            self.sheet.text(x/self.w,1.-y/self.h,'('+tok+')',ha='left',va='center',
                            fontsize=st.PANEL,fontweight='bold')
            self.frames.append(self.sheet.add_axes([left/self.w,1-(top+h)/self.h,w/self.w,h/self.h]))
    def source(self,panels,file):
        path=self.data/(file.split('/')[-1]+'.csv')
        dest=self.directory/'data'/path.name
        dest.parent.mkdir(exist_ok=True)
        need(dest.resolve().is_relative_to((H/'Rendered').resolve()) and dest.resolve()!=path.resolve(),'Output location')
        shutil.copyfile(path,dest)
        rows=read(dest)
        self.entries.append((panels,dest.name,len(rows),'data/'+dest.name,sha(path),sha(dest)))
        return rows
    def save(self):
        directory=self.directory
        with (directory/'data_sources.csv').open('w',encoding='utf8',newline='')as out:
            w=csv.writer(out,lineterminator='\n')
            w.writerow('panels data n source source_sha data_sha'.split())
            w.writerows(self.entries)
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
        records=[]
        for idx,ax in enumerate(self.frames):
            l=ax.get_legend()
            pad=float((l.get_window_extent(renderer).ymin-ax.bbox.ymax)*72/fig.dpi)
            handles=[r.get_window_extent(renderer)for r in l.get_texts()]
            for r in l.legend_handles:
                b=r.get_window_extent(renderer)
                need(all(not b.overlaps(p)for p in handles),'Legend overlap',idx,b.extents,[p.extents for p in handles])
            records.append(dict(panel='abcdef'[idx],legend_clearance_pt=round(pad,3),curves=len(ax.lines)))
        note=dict(panels=records,labels=len(boxes),width_pt=round(self.w,4),height_pt=self.h)
        (directory/'layout.json').write_text(json.dumps(note,indent=2),encoding='utf8')
        stem=directory/directory.name
        fig.savefig(stem.with_suffix('.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'})
        fig.savefig(stem.with_suffix('.svg'),metadata={'Date':None,'Creator':'Matplotlib'})
        if os.name=='nt'and os.environ.get('EXPORT_EMF','1')!='0':
            from emf_backend import export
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
    axis(b,'Increase from tip sample (%)','','x')
    marker_legend(b,[sym(GREY,'s','Same channel'),sym(RED,'o','All channels',True)])
    for ax,key,ylim,yt,ylab in [(c,'elastic',(800,3630),[1000,1500,2000,2500,3000,3500],'Force'),
                     (d,'stroke',(-1660,3680),[-1000,0,1000,2000,3000],'Travel')]:
        groups=select(dif,quantity=key)
        gov=one(which,quantity=key)
        symbols=[]
        for j,(name,col,m)in enumerate(zip(('Collective','Lower','Upper'),colors,shapes)):
            x=[];y=[];bounds=[]
            for slot,omega in enumerate((.75,1.,1.27)):
                vals=select(groups,sector=j+1,Omega=omega)
                need(len(vals)==49,'Distinct settings')
                point=one(vals,command=choice,case=base)
                x.append(slot+(j-1)*.19);y.append(mid(point,'ppm'));bounds.append(span(vals,'ppm'))
                if float(gov['Omega'])==omega and int(gov['sector'])==j+1:
                    ax.plot(x[-1],y[-1],mfc='none',mec=col,marker='o',ms=9.1,mew=.88,zorder=4)
            for xx,lr in zip(x,bounds):whisker(ax,xx,*lr,col,1.22)
            place(ax,x,y,col,m,j!=0,4.6)
            symbols.append(sym(col,m,name,j!=0))
        ax.axvspan(.5,1.5,color='#F1F6F8',lw=0,zorder=-3)
        ax.set_xticks([0,1,2],['0.75','1.00','1.27'])
        ax.set_yticks(yt)
        ax.set(xlim=(-.46,2.46),ylim=ylim)
        if ylim[0]<0:zero(ax)
        axis(ax,'Rotor speed (rad/s)',ylab+' difference (ppm)')
        marker_legend(ax,symbols,width=1.)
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

if __name__=='__main__':
    target=H/'Rendered'
    st.setup(target)
    demand(H.parent/'Figures/Figure_19/data',target)

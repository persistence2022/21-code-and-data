from pathlib import Path
import csv, hashlib, shutil, sys
import xml.etree.ElementTree as ET
from locations import SOURCE
sys.path.insert(0,str(SOURCE/'plots'))
import style as st
from matplotlib.patches import Rectangle,Patch
from matplotlib.lines import Line2D
from matplotlib.text import Text

PANEL='Figure_S64'
CASES=('n576_H8_load0','n576_H8_load100','n576_H8_load500')
FORCES=('0','26.39','131.95')
MODES={'retain':('R','Retain','#DEF2EC',st.GRN),
       'reset':('J','Joint reset','#E4EFF8',st.SKY),
       'separate':('S','Separate resets','#F0E9F6',st.VIO),
       'exclude':('×','Excluded','#FCEADB',st.ORG)}
FACTORS=[('source','Source',st.GREY,'s'),('reference','Reference only',st.GOLD,'^'),
         ('gain','Gain only',st.GRN,'D'),('both','Both',st.ORG,'o')]
import json
def active_caption():
    spec=Path(__file__).resolve().with_name('placements.json')
    (entry,)=(x for x in json.loads(spec.read_text('utf8'))if x['id']=='S64')
    if entry['panels']!='abcde' or not entry['plain'].startswith('Figure S64. '):
        raise ValueError('Caption and panel key')
    return entry['plain']
CAPTION=active_caption()
def need(test,why):
    if not test:raise ValueError(why)
def rows(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def check_source(obs,target):
    need((target/'caption.txt').read_text('utf-8-sig').strip()==CAPTION,'Caption')
    rec=rows(target/'data_sources.csv')
    need(len(rec)==3,'Data source count')
    for r in rec:
        src=obs/r['data'];dst=target/'data'/r['data']
        need(r['source']=='observations/'+src.name and len(rows(src))==int(r['n']) and
             r['data_sha']==r['source_sha']==digest(dst)==digest(src),'Source mismatch')
    fig=ET.parse(target/(PANEL+'.svg'))
    tags=[e.tag.split('}')[-1]for e in fig.iter()]
    need('image' not in tags and tags.count('text')>=60 and tags.count('path')>=50,'Editable vectors')
    need(all((target/(PANEL+ext)).stat().st_size>8192 for ext in ('.pdf','.svg','.emf')),'Output files')
def export_data(obs,target):
    dest=target/'data';dest.mkdir(exist_ok=True,parents=True)
    with (target/'data_sources.csv').open('w',encoding='utf8',newline='')as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('panels data n source source_sha data_sha'.split())
        for panel,key in [('abcd','point_factors'),('e','policy_breaks'),('e','policy_slice')]:
            src=obs/(key+'.csv')
            shutil.copyfile(src,dest/src.name)
            w.writerow([panel,src.name,len(rows(src)),'observations/'+src.name,digest(src),digest(dest/src.name)])
    (target/'caption.txt').write_text(CAPTION+'\n',encoding='utf8')

def render(obs,target):
    target=target.resolve()
    need(not target.is_relative_to(SOURCE.parent),'Choose an external output tree')
    export_data(obs,target)
    data=rows(obs/'point_factors.csv')
    st.setup(target.parent)
    w,h=st.W,501
    fig=st.plt.figure(figsize=(w/72,h/72))
    def panel(x,y,t):
        fig.text(x/w,1-y/h,t,va='center',ha='left',fontsize=st.PANEL,fontweight='bold')
    for j,side in enumerate('PQPP'):
        action=('coarse','fine','fine','joint')[j]
        x0=(j%2)*w/2
        y0=(j//2)*190
        low,high=(-1.68,3.48) if j<2 else (-4.32,1.65)
        panel(x0+3.5,y0+10,'('+('abcd'[j])+')')
        ax=fig.add_axes([(x0+40)/w,1-(y0+151)/h,(w/2-48)/w,125/h])
        ax.set_xlim(-.48,2.48)
        ax.set_ylim(low,high)
        ax.set_xticks([0,1,2],FORCES)
        ax.set_yticks([-1,0,1,2,3] if j<2 else [-4,-3,-2,-1,0,1])
        ax.grid(axis='y')
        ax.set_xlabel('Initial tension (kN)')
        ax.set_ylabel('Excess minus cap (ppm)')
        ax.axhline(0,lw=.85,color=st.INK,ls=(0,(4,2)))
        for x in [.5,1.5]:ax.axvline(x,color=st.ICE,lw=.65,zorder=0)
        ax.text(.035,.942,('P    576 to 768','Q    768 to 576','P    768 to 576','P    576 to 768    Joint')[j],transform=ax.transAxes,
                ha='left',va='center',color=st.SKY if side=='P' else st.VIO,weight='bold',size=st.LABEL)


        for k,case in enumerate(CASES):
            for i,(name,label,color,marker) in enumerate(FACTORS):
                r,=[v for v in data if (v['case'],v['route'],v['command'],v['signs'],v['comparison'])==
                    (case,side,action,'adverse',name)]
                lo,hi=[float(r[v+'_ppm'])for v in ('lower','upper')]
                x=k+(i-1.5)*.195
                need(low<lo<=hi<high,'Range')
                ax.plot(x-.038,(lo+hi)/2,marker=marker,ms=4.4,mec=color,mfc=color,mew=.5,ls='none',zorder=4)
                ax.errorbar(x+.044,(lo+hi)/2,yerr=(hi-lo)/2,fmt='none',ecolor=color,
                            elinewidth=.70,capsize=2.3,capthick=.54,zorder=4)
        handles=[Line2D([],[],linestyle='none',marker=m,mec=c,mfc=c,mew=.5,label=t,ms=4.7)for v,t,c,m in FACTORS]
        fig.legend(handles=handles,loc='center',bbox_to_anchor=((x0+w*.273)/w,1-(y0+10)/h),
                   handlelength=.84,handletextpad=.30,ncol=4,columnspacing=.92,borderpad=0)
    panel(3.5,384,'(e)')
    ax=fig.add_axes([68/w,1-466/h,(w-78)/w,62/h])
    ax.set_xticks(range(919,930))
    ax.set_yticks([0,1,2],FORCES)
    ax.set_xlim(918.5,929.5)
    ax.set_ylim(2.5,-.5)
    ax.set_ylabel('Tension (kN)')
    ax.set_xlabel('Required error half-width (ppm)')
    ax.tick_params(axis='both',length=0,pad=3.6)
    for sp in ax.spines.values():sp.set_visible(False)
    policies=rows(obs/'policy_slice.csv')
    for j,case in enumerate(CASES):
        for q in range(919,930):
            item,=[a for a in policies if a['case']==case and int(a['demand_ppm'])==q]
            letter,desc,bg,ink=MODES[item['policy']]
            ax.add_patch(Rectangle((q-.482,j-.47),.964,.94,fc=bg,ec='none'))
            ax.text(q,j,letter,weight='bold',color=ink,size=10.,ha='center',va='center')
    ax.add_patch(Rectangle((921.505,-.483),.99,2.966,facecolor='none',edgecolor=st.INK,lw=.95,clip_on=False))
    handles=[Patch(facecolor=v[2],edgecolor=v[-1],lw=.7,label=v[0]+'   '+v[1])for v in MODES.values()]
    fig.legend(handles=handles,loc='center',bbox_to_anchor=(.529,1-384/h),ncol=4,handlelength=1.15,columnspacing=2.1,borderpad=0)
    fig.canvas.draw()
    render_context=fig.canvas.get_renderer()
    boxes=[]
    for t in fig.findobj(Text):
        if not t.get_visible()or not t.get_text().strip():continue
        b=t.get_window_extent(render_context)
        if min(b.width,b.height)<1:continue
        left,low,right,high=[s*72/fig.dpi for s in b.extents]
        need(min(left,low,w-right,h-high)>=-.05,'Clipped label '+t.get_text())
        other=[q for p,q in boxes if b.overlaps(p)]
        need(not other,'Colliding labels '+t.get_text()+str(other))
        boxes.append((b,t.get_text()))
    fig.savefig(target/(PANEL+'.pdf'),metadata={'CreationDate':None,'ModDate':None,'Creator':'Matplotlib','Producer':'Matplotlib'})
    fig.savefig(target/(PANEL+'.svg'),metadata={'Date':None,'Creator':'Matplotlib'})
    from emf_backend import export
    export(fig,target/(PANEL+'.emf'))
    st.plt.close(fig)
    print(PANEL,'text extents checked',len(boxes),'all data combinations',len(data),'decision cells',len(policies))
    check_source(obs,target)

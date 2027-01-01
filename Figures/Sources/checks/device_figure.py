import sys,shutil,json,csv
from pathlib import Path
from locations import SOURCE,NUMERICAL,OBS
sys.path.insert(0,str(SOURCE/'plots'))
from style import (Sheet,setup,axes,curve,pts,dash,label,top,tens,linear,face,
                   np,pd,Rectangle,sha,SKY,GRN,VIO,INK,WHITE,ICE,ORG,mark as vertical_reference,LIGHT)
from positive import take

def measured(f,obs,panels,name):
    origin=obs/'device'/(name+'.csv')
    target=f.source/origin.name
    shutil.copyfile(origin,target)
    rows=pd.read_csv(target,keep_default_na=False)
    f.prov.append(dict(panels=panels,data=target.name,n=len(rows),
           source='observations/device/'+target.name,source_sha=sha(origin),data_sha=sha(target)))
    return rows

def draw(work,inputs,obs):
    (work/'logs').mkdir(parents=True,exist_ok=True)
    w=inputs
    setup(work)
    sheet=Sheet('S56',rows=4,h=[149,146,154,174],topspace=[22,22,22,22,23,23,23,23],
                left=[43,47,48,42,42,81,56,59],right=13,bottom=[34,34,34,34,36,36,34,34])
    a,b,c,d,e,g,jj,hh=sheet.ax
    guide=take(sheet,w,'tangent_results','guides','a')
    cond=guide[(guide.n_el==576)&(guide.micro==500)]
    H=8
    src='balance_results/n576_H8_T500'
    m=take(sheet,w,src,'harmonics','bcd')
    bounds=take(sheet,w,src,'spring','cd')
    axes(a,'Guide or anchor index','Transverse force (kN)',(-.43,7.43),(-40.,40.),
         np.arange(8),np.arange(-30.,31.,15.))
    dash(a)
    spectra=[];parts=[]
    for i,(tag,col,mar)in enumerate([('P',SKY,'o'),('Q',VIO,'D')]):
        x=cond.node.to_numpy()+(-.105 if i==0 else .105)
        f=cond[tag+'_N'].values/1.e3
        for xx,yy in zip(x,f):
            a.plot([xx,xx],[0,yy],lw=1.05,color=col)
        pts(a,x,f,tag,col,mar,4.65,i==1)
        sub=m[(m.method==0)&(m.owner==2)&(m.receiver==i)]
        sel=bounds[(bounds.method==0)&(bounds.owner==2)&(bounds.receiver==i)].iloc[0]
        n=sub.order.to_numpy()
        F=(sub.elastic_Re.to_numpy()+1j*sub.elastic_Im.to_numpy())/np.sqrt(3.)
        Y=(sub.u_Re.to_numpy()+1j*sub.u_Im.to_numpy())*1.e6/np.sqrt(3.)
        phi=np.linspace(0.,360.,1441)
        v=np.exp(1j*np.deg2rad(phi[:,None])*n)
        ff=np.abs(v@F);yy=np.abs(v@Y)
        assert ff.max()<=sel.spring_high_N_per_N+1.e-10 and yy.max()<=sel.stroke_high_um_per_N+1.e-10
        spectra.append((tag,col,mar,'-' if not i else '--',abs(F)/abs(F[H])))
        parts.append((tag,col,mar,'-' if not i else '--',ff,yy))
    top(a,2)


    order=np.arange(-4,5)
    axes(b,'Sideband order','Elastic force / carrier',(-4.54,4.54),(1.e-9,7.),
         order,xlab=['≤−4','−3','−2','−1','0','1','2','3','≥4'])
    tens(b,step=2)
    for j,(tag,col,mark,ls,series)in enumerate(spectra):
        y=np.r_[series[n<=-4].sum(),series[abs(n)<=3],series[n>=4].sum()]
        pts(b,order+(-.13 if not j else .13),y,tag,col,mark,4.5,j==1)
    top(b,2)
    for ax,k,ylab in [(c,4,'Elastic force (N/N)'),(d,5,'Device travel (μm/N)')]:
        lo=min(v[k].min()for v in parts);hi=max(v[k].max()for v in parts)
        gap=.105*(hi-lo)
        axes(ax,'Rotor phase (degrees)',ylab,(-6,366),(lo-gap,hi+gap),np.arange(0,361,60))
        linear(ax.yaxis,5)
        for i,z in enumerate(parts):
            tag,col,mar,ls=z[:4]
            j=int(z[k].argmax())
            curve(ax,phi,z[k],tag,col,ls,mar,[j],sz=4.5,filled=i==1)
        top(ax,2)
    factors=measured(sheet,obs,'e','carrier_factor')
    curve(e,factors.carrier_rad_s,factors.gain_MN_per_m,None,INK,lw=1.22)
    for i,(tag,col,mar)in enumerate([('P',SKY,'o'),('Q',VIO,'D')]):
        r=factors[factors.witness==tag].iloc[0]
        x,y=r.carrier_rad_s,r.gain_MN_per_m
        pts(e,[x],[y],tag,col,mar,5.2,i==1)
        label(e,x+.18 if i else x-.18,y-.32 if i else y+.32,format(y,'.4f'),col,
              align='left' if i else 'right',s=9.5)
    axes(e,'Carrier frequency (rad/s)','Force per travel (MN/m)',(4.88,9.13),(1.39,7.04),
         [5,6,7,8,9],[2,3,4,5,6,7])
    top(e,2)
    t=measured(sheet,obs,'f','stroke_force')
    g.grid(False)
    display=t.drop_duplicates(['case']).sort_values('tension_N',kind='stable')
    assert len(display)==5 and len(t)==20
    keys=[(0,0),(0,1),(0,2),(1,2)]
    labels=[]
    for i,z in enumerate(display.itertuples()):
        ne=int(z.case.split('_')[0][1:])
        labels.append(f'{float(z.tension_N)/1.e3:.4f}, {ne}')
        for j,(m0,ow)in enumerate(keys):
            sel=t[(t['case']==z.case)&(t.method==m0)&(t.owner==ow)]
            assert len(sel)==1
            v=sel.iloc[0]
            p='P' if v.force_P_minus_Q_peak_N_per_N>0 else 'Q'
            q='Q' if v.stroke_Q_minus_P_peak_um_per_N>0 else 'P'
            assert (p!=q)==bool(int(v.separated))
            if p!=q:fc=GRN;fg=WHITE
            else:
                col=SKY if p=='P' else VIO
                fc=face(col,.13);fg=col
            g.add_patch(Rectangle((j-.486,4-i-.48),.972,.96,facecolor=fc,edgecolor='none'))
            label(g,j,4-i,p+' · '+q,fg,align='center',weight='bold',s=9.7)
    axes(g,'Setting','Tension (kN), elements',(-.5,3.5),(-.5,4.5),[0,1,2,3],list(range(5)),
         xlab=['P','Q','Joint','Kept'],ylab=labels[::-1])
    label(g,.5,1.104,'Greater force · Greater travel',INK,align='center',relative=True,s=9.5)

    hi=display[display.tension_N>1.e5]
    assert len(hi)==3 and all(t.endswith('T500') for t in display['case'].tolist()[-3:])
    g.add_patch(Rectangle((2.536,-.466),.928,2.932,facecolor='none',edgecolor=ORG,lw=1.12))
    src=measured(sheet,obs,'g','sideband_comparison')
    mode=src[(src['case']=='n576_H8_T500') & (src.method==1) & (src.owner==2)].set_index('terms')
    names=['carrier','lower_only','upper_only','first_pair','all','no_lower','no_upper','no_first_pair']
    tag=['Carrier','Add −1','Add +1','Add ±1','All','Omit −1','Omit +1','Omit ±1']
    order=np.arange(7,-1,-1)
    sub=mode.loc[names]
    assert (sub.stroke_larger=='Q').all() and (sub.force_ratio_high_ppm-sub.force_ratio_low_ppm).max()<.021
    x=.5*(sub.force_ratio_low_ppm.to_numpy()+sub.force_ratio_high_ppm.to_numpy())
    axes(jj,'Force contrast (ppm)','',(-278,151),(-.54,7.54),[-240,-160,-80,0,80],order,ylab=tag)
    vertical_reference(jj,0)
    for pos,nval in zip(order,x):
        jj.plot([0,nval],[pos,pos],color=SKY if nval>0 else VIO,lw=1.25)
    for mask,tag,col,sym,full in ((x>0,'P larger',SKY,'o',False),(x<0,'Q larger',VIO,'D',True)):
        pts(jj,x[mask],order[mask],tag,col,sym,4.8,full)
    top(jj,2)
    data=measured(sheet,obs,'h','carrier_controls')
    data=data[data['case']=='n576_H8_T500']
    keys=['stored','quadratic_narrow','common_P','common_mid','common_Q']
    tag=['Witnesses','Refined','Common P','Midpoint','Common Q']
    order=np.arange(4,-1,-1)
    axes(hh,'Force contrast (ppm)','',(-947,130),(-.5,4.5),[-900,-600,-300,0],order,ylab=tag)
    vertical_reference(hh,0)
    bars=[]
    for name,lab,col,sym,fill in [('carrier','Carrier',INK,'s',False),('all','All orders',GRN,'^',True)]:
        sel=data[data.terms==name].set_index('placement').loc[keys]
        assert (sel.force_high_ppm-sel.force_low_ppm).max()<.021 and (sel.stroke_larger=='Q').all()
        x=(sel.force_low_ppm.to_numpy()+sel.force_high_ppm.to_numpy())*.5
        bars.append(x)
        pts(hh,x,order,lab,col,sym,5.1,fill)
    for pos,x1,x2 in zip(order,*bars):
        hh.plot([x1,x2],[pos,pos],color=LIGHT,lw=1.22)
    top(hh,2)

    del jj._try_inset, hh._try_inset
    sheet.finish()
    layout=work/'logs/layout/Figure_S56.json'
    obj=json.loads(layout.read_text('utf8'))
    assert not obj['issues'],obj['issues']
    return sheet.root,layout

def render(base,inputs,obs):
    work=base/'temporary'/'force_drawing'
    work.mkdir(exist_ok=True,parents=True)
    dest=base/'figures/Figure_S56'
    assert dest.resolve()==dest and work.resolve()==work and base.resolve()==base
    assert not base.is_relative_to(SOURCE.parent) and not SOURCE.parent.is_relative_to(base)
    art,record=draw(work,inputs,obs)
    old=dest/'data_sources.csv'
    if old.exists():
        with old.open(encoding='utf-8-sig')as f:
            before=list(csv.DictReader(f))
        with (art/'data_sources.csv').open(encoding='utf-8-sig')as f:
            after=list(csv.DictReader(f))
        assert len(before)in(3,5,7)and len(after)==7
        assert all(a['data_sha']==b['data_sha'] and a['n']==b['n'] and a['panels']==b['panels']
                   for a,b in zip(before[:3],after[:3],strict=True))
    for f in art.rglob('*'):
        if not f.is_file():continue
        dst=dest/f.relative_to(art)
        dst.parent.mkdir(exist_ok=True,parents=True)
        assert dst.resolve()==dst
        shutil.copyfile(f,dst)
    entry=next(q for q in json.loads((Path(__file__).resolve().parent/'placements.json').read_text('utf8'))
               if q['id']=='S56')
    (dest/'caption.txt').write_text(entry['plain']+'\n',encoding='utf8',newline='\n')
    rec=obs/'device/force_layout.json'
    if obs.is_relative_to(base) and not rec.exists():shutil.copyfile(record,rec)
    if rec.is_file():
        prior=json.loads(rec.read_text('utf8'))
        now=json.loads(record.read_text('utf8'))
        assert not prior['issues'] and now['panels']==prior['panels']
    return dest

if __name__=='__main__':
    render(Path(sys.argv[1]).resolve(),NUMERICAL,OBS)




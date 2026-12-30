from pathlib import Path
import sys,shutil,csv
from style import *
RUN=BASE.parent/'Figures'/'Figure_6'/'data'

H=[15,30,45,60]
HC=[(SKY,'o','-'),(GRN,'s','--'),(GOLD,'^','-.'),(VIO,'D', (0,(2,1.6)))]
HT=[f'{h/100:.2f}'for h in H]
XL='Projected tip offset (m)'
XF='Force error bound (%)'
XS='Distance from root (m)'
YA='Displacement error limit (nm/N)'
YL='Minimax loss (%)'
def source(f,panels,path,name=None,where=None):
    path=RUN/((name or path.replace('/','_'))+'.csv')
    data=pd.read_csv(path,dtype=str,keep_default_na=False)
    for col in data:
        try:data[col]=data[col].replace('',np.nan).astype(float)
        except ValueError:pass
    if where is not None:data=where(data)
    assert len(data)
    target=f.source/path.name
    shutil.copyfile(path,target)
    f.prov.append(dict(panels=panels,data=target.name,n=len(data),source=path.relative_to(RUN).as_posix(),
              source_sha=sha(path),data_sha=sha(target)))
    return data
def cc(df,**kwargs):
    z=np.ones(len(df),bool)
    for k,v in kwargs.items():
        z&=np.isclose(df[k].to_numpy(),v,rtol=1.e-10,atol=1.e-12)if isinstance(v,(int,float))else(df[k].to_numpy()==v)
    assert z.sum()>0,kwargs
    return df.loc[z]
def curve_key(a):
    top(a,4,[key(f'{t} m',c,ls,m)for t,(c,m,ls)in zip(HT,HC)],columnspacing=.85,handlelength=1.42,dx=1.)
def at(a,y,lim,ticks=None):
    axes(a,XL,y,(-.45,3.45),lim,range(4),ticks,HT)
def interval(a,x,l,h,c,m,fill=True,ms=4.6):
    assert h>=l
    a.errorbar(x,.5*(h+l),yerr=.5*(h-l),fmt=m,ms=ms,ls='none',color=c,mec=c,
         mfc=c if fill else WHITE,capsize=2.65,elinewidth=1.16,zorder=5)
def shared(df):
    t=cc(df,owner=2).iloc[0]
    return (t.lower-1)*100.,(t.upper-1)*100.
def legend(a,s,cols=None):
    top(a,cols or len(s),[key(k,c,'none',m,f)for k,c,m,f in s],handlelength=.98,columnspacing=1.01,dx=-1)
def opt(f,channel,h,stage):
    base={'primary':'equal_observations','refined':'equal_observations',
          'integral':'exact_control','length':'exact_control'}.get(stage,'length_effect')
    name=f'{base}/{stage}/{h}/optimum'
    fine=f'length_effect/tight_{stage}/{h}/optimum'
    return source(f,channel,fine if (RUN/(fine.replace('/','_')+'.csv')).exists() else name)

def draw():
    f=Sheet('6',h=[181,182],topspace=[25,26,26,26],bottom=[34,34,34,34],
          left=[45,44,45,45],right=[11,13,12,12])
    a,b,c,d=f.ax
    pr=source(f,'b','displacement/formal/profiles','displacement',lambda x:cc(x,stage='primary'))
    keys1=[('On straight',ORG,'o',False),('On guided',VIO,'D',False),('Shared',GRN,'s',True)]
    keys2=[('Nominal',GREY,'D',False),('Fixed section',ORG,'s',True),('Adjusted',GRN,'o',False)]
    for j,h in enumerate(H):
        st=source(f,'a',f'equal_observations/primary/{h}/static',f'static_{h}',lambda x:cc(x,calibration='fe'))
        u=cc(st,profile=0).iloc[0];v=cc(st,profile=1).iloc[0]
        assert max(abs(u.Caa/v.Caa-1),abs(u.Cta/v.Cta-1),abs(u.beta/v.beta-1))<1.e-10
        pts(a,v.Caa*1e9,v.Cta*1e9,None,ORG,'o',7.6,False)
        pts(a,u.Caa*1e9,u.Cta*1e9,None,VIO,'D',3.45,True,6)
        label(a,u.Caa*1e9+(2.1 if j<3 else -2.2),u.Cta*1e9,HT[j]+' m',INK,'left'if j<3 else'right',s=9.3)
        co,m,l=HC[j];z=cc(pr,tip=h/100)
        curve(b,z.x_m,z.change_nmN,HT[j],co,l,m,(j*43+41,165),sz=3.95)
        tr=source(f,'c',f'equal_observations/primary/{h}/transfer')
        for i in [0,1]:
            r=cc(tr,method=0,owner=i,receiver=1-i).iloc[0]
            interval(c,j+.195*(i-1),r.loss_low_pct,r.loss_high_pct,*keys1[i][1:])
        interval(c,j+.195,*shared(opt(f,'c',h,'primary')),*keys1[2][1:])
        for i,k in enumerate(['integral','length','area']):
            interval(d,j+.195*(i-1),*shared(opt(f,'d',h,k)),*keys2[i][1:])
    axes(a,'Self compliance (nm/N)','Cross compliance (nm/N)',(6.,61.),(403,556),range(10,61,10),[420,450,480,510,540])
    top(a,2,[key('Straight',ORG,'none','o',False,sz=6.95),key('Guided',VIO,'none','D',True,sz=4.)],handlelength=1.12)
    dash(b,0);axes(b,XS,'Displacement difference (nm/N)',(-1,62.75),(-30.,27.),range(0,61,10),[-30,-20,-10,0,10,20])
    curve_key(b)
    for ax,yl,y,tick,k in [(c,'Peak loss (%)',.335,np.arange(0,.31,.05),keys1),(d,YL,.405,np.arange(0,.405,.1),keys2)]:
        at(ax,yl,(.0,y),tick);dash(ax,.1);legend(ax,k)
    f.finish()

if __name__ == '__main__':
    setup(BASE/'Rendered')
    draw()

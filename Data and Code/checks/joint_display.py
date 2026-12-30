from locations import SOURCE
import sys
sys.path.insert(0,str(SOURCE/'plots'))
from implementation import *
def limits(w):
    setup(w/'run')
    sheet=Sheet('S63',rows=3,h=[164,174,169],topspace=23,left=[46,46,46,46,46,46],
                right=[13,13,13,13,13,13],bottom=35)
    a,b,c,d,e,f=sheet.ax
    pre='cross_results'
    v=take(sheet,w,pre,'corners','ab','envelopes')
    z=take(sheet,w,pre+'/'+names[0],'section','cd','section')
    r=take(sheet,w,pre+'/'+names[0],'zeros','cd','crossings')
    q=v[(v.policy=='joint') & (v.case!='pilot')]
    assert len(q)==12
    axes(a,'Initial tension (kN)','Fine minus coarse (ppm)',(-.45,2.45),(-3.55,3.45),
         range(3),range(-3,4),forces)
    axes(b,'Initial tension (kN)','Peak minus cap (ppm)',(-.45,2.45),(-.91,.10),
         range(3),[-.8,-.6,-.4,-.2,0],forces)
    dash(a);dash(b)
    for j,n in enumerate(names):
        for i,(tag,col,m)in enumerate(routes):
            x=j+.115*(2*i-1)
            low=one(q,case=n,grid='C',route=i)
            high=one(q,case=n,grid='F',route=i)
            lo=high.lower_ppm-low.upper_ppm
            hi=high.upper_ppm-low.lower_ppm
            assert (i==0 and lo>0) or (i==1 and hi<0)
            band_mark(a,x,lo,hi,col,m,i==0,.067,4.)
            sel=high if i==0 else low
            band_mark(b,x,sel.lower_ppm,sel.upper_ppm,col,m,i==0,.069,3.7)
    top(a,2,[key(t,c,'none',m,t=='P')for t,c,m in routes],handlelength=1.2)
    top(b,2,[key(t+u,col,'none',m,t=='P') for (t,col,m),u in zip(routes,[' at 768',' at 576'])],
        handlelength=1.2)
    for ax,ppm in zip((c,d),(921,922)):
        axes(ax,'Stiffness offset (N/m)','Carrier excess (ppm)',(-1.22,1.22),(-2.23,1.54),
             [-1.2,-.8,-.4,0,.4,.8,1.2],[-2,-1.5,-1,-.5,0,.5,1,1.5])
        ab=[one(r,route=i,ppm=ppm).crossing_Nm for i in range(2)]
        assert (ab[0]<ab[1])==(ppm==921)
        ax.axvspan(min(ab),max(ab),color=('#E2F2EE'if ppm==921 else'#FCEADB'),lw=0,zorder=.2)
        dash(ax)
        for i,(t,col,m)in enumerate(routes):
            series=z[(z.ppm==ppm)&(z.route==i)]
            assert len(series)==241
            positions=[j0 for j0 in range(19+11*i,len(series),46)
                       if min(abs(float(series.offset_Nm.iloc[j0])-u)for u in ab)>.16]
            curve(ax,series.offset_Nm,series.excess_ppm,t+(' at 768'if i==0 else' at 576'),col,'--'if i else'-',
                  m,positions,filled=i==0)
            pts(ax,[ab[i]],[0.],None,col,m,4.7,i==0)
        label(ax,-1.12,1.16 if ppm==921 else -1.95,str(ppm)+' ppm',INK)
        top(ax,2,handlelength=2.2)
    original=take(sheet,w,pre,'comparison','ef','cap_bounds')
    fresh=take(sheet,w,'calibration','radii','ef','alternative_damping')
    lefts,rights=[],[]
    for j,case in enumerate(names):
        old=one(original,case=case,policy='joint')
        new=one(fresh,case=case)
        assert int(old.feasible_ppm)==int(new.pass_ppm)
        assert int(old.excluded_ppm)==int(new.fail_ppm)==int(new.pass_ppm)+1
        lefts.append(str(int(new.pass_ppm)))
        rights.append(str(int(new.fail_ppm)))
        high=1.e6*(float(new.excluded_minimum)-1.001)
        for ax,first,second in ((e,-old.upper_minus_cap_ppm,new.smallest_pass_margin_ppm),
                               (f,old.least_lower_minus_cap_ppm,high)):
            assert min(first,second)>0
            curve(ax,[j-.135,j+.135],[first,second],None,LIGHT,lw=1.)
            pts(ax,[j-.135],[first],None,GREY,'s',4.6,False)
            pts(ax,[j+.135],[second],None,GRN,'o',4.85,True)
    for ax,ylabel,vals,limits_y,ticks_y in (
            (e,'Clearance bound (ppm)',lefts,(.01,1.),[.01,.03,.1,.3,1.]),
            (f,'Excess bound (ppm)',rights,(.0025,.45),[.003,.01,.03,.1,.3])):
        ax.set_yscale('log')
        ax.yaxis.set_minor_locator(ticker.NullLocator())
        labs=[u+' / '+v for u,v in zip(forces,vals,strict=True)]
        axes(ax,'Tension (kN) / radius (ppm)',ylabel,(-.46,2.46),limits_y,range(3),
             ticks_y,labs,[format(y,'g') for y in ticks_y])
        top(ax,2,[key('Assembled',GREY,'none','s',False),
                  key('Recalibrated',GRN,'none','o',True)],handlelength=1.25)
    for axis in (a,b,c,d,e,f):
        if hasattr(axis,'_try_inset'):
            del axis._try_inset
    sheet.finish()
if __name__=='__main__':limits(Path(sys.argv[1]).resolve())

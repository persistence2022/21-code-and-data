"""Check Figure 1 in the article archive against the mechanical model and input tables."""
from pathlib import Path
from zipfile import ZipFile
import math,csv,io,json
from xml.etree import ElementTree as ET

HERE=Path(__file__).resolve().parent
DATA=HERE.parent
ART=DATA.parent/'Figures'
if (ART/'Main_Manuscript').is_dir():
    ART=ART/'Main_Manuscript'
PPT=ART/'Figure_1'/'Figure_1.pptx'
def rows(path):
    with (DATA/path).open(encoding='utf-8-sig',newline='')as src:
        return list(csv.DictReader(src,strict=True))
def check():
    if not __debug__:raise RuntimeError('Keep assertions enabled')
    with ZipFile(PPT) as f:
        root=ET.fromstring(f.read('ppt/slides/slide1.xml'))
        info=ET.fromstring(f.read('ppt/presentation.xml'))
        assert len(info.find('{*}sldIdLst'))==1
        dims=info.find('{*}sldSz')
        assert (int(dims.get('cx')),int(dims.get('cy')))==(1440*12700,1002*12700)
        ch=ET.fromstring(f.read('ppt/charts/chart1.xml'))
        book,=[p for p in f.namelist()if p.endswith('.xlsx')]
        data=f.read(book)
    for node in root.findall('.//{*}AlternateContent'):
        for sub in node.findall('{*}Fallback'):node.remove(sub)
    assert not root.findall('.//{*}pic') and len(root.findall('.//{*}oMath'))==7
    for g in root.findall('.//{*}grpSp'):
        z=g.find('{*}grpSpPr/{*}xfrm')
        if g.find('.//{*}cNvPr').get('name')!='Parallel terminal':
            assert z[0].attrib==z[2].attrib and z[1].attrib==z[3].attrib and not z.attrib
    shapes={}
    for s in root.iter():
        if s.tag.split('}')[-1]in ('sp','cxnSp','graphicFrame','grpSp'):
            name=s[0][0].get('name')
            assert name not in shapes,name
            shapes[name]=s
    for i in 'abcdef':assert 'Heading '+i in shapes
    def ends(name,arrow=False):
        shape=shapes[name]
        tx=shape.find('{*}spPr/{*}xfrm')
        x,y,w,h=[int(tx[j//2].get(t))/12700 for j,t in enumerate(['x','y','cx','cy'])]
        assert not int(tx.get('rot','0'))
        if tx.get('flipH')=='1':x+=w;w=-w
        if tx.get('flipV')=='1':y+=h;h=-h
        if arrow:assert shape.find('.//{*}tailEnd').get('type')=='triangle'
        return (x,y),(x+w,y+h)
    def centre(name):
        a,b=ends(name)
        return tuple((x+y)/2 for x,y in zip(a,b))
    errors=[]
    def match(pt,goal):
        errors.append(math.dist(pt,goal))
        assert errors[-1]<.002,(pt,goal)
    for j,k in enumerate((0,120,-120)):
        for i,phase in enumerate((0,k,-k)):
            x,y=305+i*58.5,131+62*j
            a,b=ends('B'+str(i+1)+' '+['Collective','Lower','Upper'][j]+' phase',True)
            phi=math.radians(phase)
            match(a,(x,y));match(b,(x+19*math.cos(phi),y-19*math.sin(phi)))
    geo=rows('Figure_1/geometry.csv')
    assert geo==rows('numerical/anchor_results/locked/refined/geometry.csv')
    coords=[];lengths=[];loads=[]
    for j,tag in enumerate('PQ'):
        records=[g for g in geo if int(g['profile'])==j]
        assert [int(g['node'])for g in records]==list(range(8))
        points=[(float(g['x_m']),float(g['e_m']))for g in records]
        coords.append(points)
        lengths.append([math.dist(a,b) for a,b in zip(points,points[1:])])
        xy=[(518+x*411/61.5,221-y*53.5)for x,y in points]
        unit=[(0,0)]+[((x2-x1)/s,(y2-y1)/s)for (x1,y1),(x2,y2),s in zip(points,points[1:],lengths[j])]+[(0,0)]
        for i,g in enumerate(records):
            fx,fy=[unit[i+1][k]-unit[i][k] for k in (0,1)]
            loads.append(math.dist((fx,fy,-fx*points[i][1]),tuple(float(g[s])for s in ('fx','fy','M_m'))))
            name=('Shared station 'if i in (0,1,6,7)else tag+' guide ')+str(i)
            match(centre(name),xy[i])
            if i==7:continue
            name=('Common segment 'if i in (0,6)else tag+' segment ')+str(i+1)
            a,b=ends(name);match(a,xy[i]);match(b,xy[i+1])
    amplitude=math.dist(*[[y for x,y in seq] for seq in coords])/2
    assert abs(amplitude-1.20)<1e-12 and math.dist(*lengths)<1e-12 and max(loads)<1e-12
    for k in ['fx','fy','M_m']:
        for j in (0,7):assert abs(float(geo[j][k])-float(geo[j+8][k]))<1e-12
    st=rows('numerical/anchor_results/locked/refined/static.csv')
    diff=max(abs(float(st[0][k])/float(st[1][k])-1)for k in ('beta','exact_aa','exact_ta'))
    assert diff<1e-12
    values=rows('Figure_1/optimum.csv')
    assert values==rows('numerical/anchor_results/locked/refined/optimum.csv')
    for v,tag in zip(values,['P','Q','Shared'],strict=True):
        k,d=float(v['k_kNm']),float(v['d_kNsm'])
        match(centre('Tuning '+tag),(1045+(k-567.13)*72.6,581-(d-114.710)*227))
    cycles=rows('numerical/results/cycle_checks.csv')
    assert len(cycles)==36
    for j,v in enumerate(cycles):
        a,b=float(v['direct']),float(v['time_gain'])
        assert abs(a/b-1)<1.15e-11 and float(v['spectral_radius'])<1
        match(centre('Time-domain case '+str(j+1)),(51+(a-110)*106.5/60,586-(b-110)*106.5/60))
    exact,=[r for r in rows('numerical/peak_results/summary.csv') if (r['n_el'],r['H'],r['micro'])==('576','8','0')]
    setting=[a for a in rows('numerical/implementation_results/cases.csv')if a['case']=='n576_H8_load0']
    split=[a for a in rows('numerical/radius_results/cases.csv')if a['case']=='n576_H8_load0'and a['policy']=='separate'and a['radius_ppm']=='1000']
    assert {s['route']for s in split}=={'0','1'}
    bounds=[float(exact['absolute_high_pct']),min(float(v['robust_lower_pct'])for v in setting),max(float(v['upper_pct'])for v in split)]
    assert bounds[0]<.1<bounds[1]and bounds[2]<.1
    for j in (0,1):
        pair=['Set '+nm+' edge '+str(j)for nm in 'PQ']
        radii=[(ends(p)[1][0]-ends(p)[0][0])/2 for p in pair]
        assert (math.dist(*[centre(p)for p in pair])<sum(radii))==(not j)
    return finish(data,ch,shapes,centre,match,errors,loads,diff,lengths,amplitude,bounds)
def finish(book,ch,shapes,centre,match,errors,loads,diff,lengths,amplitude,bounds):
    top={v['quantity']:v for v in rows('demand/evidence/envelopes.csv')if v['case']=='n576_H8_T500' and v['command']=='retain'and v['receiver']=='0'}
    grid={}
    for row in rows('demand/exchange/response_grid.csv'):
        if row['id'].startswith('576_8_500_retain_0_'):
            grid.setdefault(round(float(row['omega']),9),[]).append(row)
    assert len(grid)==188 and sum(len(v)==1 for v in grid.values())==27
    def avg(r,k):return (float(r[k+'_lo'])+float(r[k+'_hi']))/2
    with ZipFile(io.BytesIO(book))as z:
        tab=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
        sheet={c.get('r'):float(c.find('{*}v').text)for c in tab.findall('.//{*}c') if c.get('t')not in ('s','inlineStr')}
    def vector(ser,key):
        return [float(p.find('{*}v').text)for p in ser.find('{*}'+key).findall('.//{*}pt')]
    mismatch=[]
    carriers=[round(6.2+j*.025,9)for j in range(57)]
    peaks=[]
    for j,(label,key,ser)in enumerate(zip(['Tip','Force','Travel'],['tip','elastic','stroke'],ch.findall('.//{*}ser'),strict=True)):
        assert abs(float(top[key]['tension_N'])/1000-131.9469)<.00005
        assert top[key]['n']=='576'and top[key]['H']=='8'
        peak=float(top[key]['frequency']);peaks.append(peak)
        x,y=centre(label+' maximum')
        match((x,y),(797+(peak-6.2)*282/1.4,817 if j<2 else 816.3))
        fx=[v.text for v in ser.findall('.//{*}f')]
        col='BCD'[j]
        assert fx==['Sheet1!$'+col+'$1','Sheet1!$A$2:$A$58','Sheet1!$'+col+'$2:$'+col+'$58']
        values=[]
        for i,(w,cx,cy)in enumerate(zip(carriers,vector(ser,'xVal'),vector(ser,'yVal'),strict=True),2):
            group=grid[w]
            assert len(group)==len({v['id']for v in group})==9
            actual=max(float(v[key])if key=='tip'else avg(v,key)for v in group)/avg(top[key],'band')
            mismatch.extend([abs(cx-w),abs(cy-actual),abs(sheet['A'+str(i)]-w),abs(sheet[col+str(i)]-actual)])
            values.append(actual)
        assert abs(carriers[values.index(max(values))]-peak)<.015
    assert max(mismatch)<2.e-13 and peaks[0]<peaks[2]<peaks[1]
    return dict(phase_arrows=9,guide_records=16,segment_count=7,amplitude_m=amplitude,
          largest_length_gap_m=max(abs(a-b)for a,b in zip(*lengths)),largest_action_error=max(loads),
          stationary_max_relative_difference=diff,time_checks=36,settings=3,exact_upper_shared_lower_separate_upper_pct=bounds,
          carrier_samples=57,channels_per_carrier=9,plotted_ordinates=171,peak_carriers_rad_s=peaks,
          max_chart_or_workbook_error=max(mismatch),point_checks=len(errors),max_coordinate_error_pt=max(errors))
if __name__=='__main__':
    print(json.dumps(check(),indent=2))

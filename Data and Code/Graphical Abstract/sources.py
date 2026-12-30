"""Scientific source notes and editable data behind the two chart objects."""
from native import *
import xlsxwriter
import platform,io
formats=existing(A/'properties.py')
write_xml=formats.write

def sources(sl):
    notes=[
       ('Rotor and device','Figs. 1(a) to 1(c), 2(a) and 2(c). The schematic uses the 5 MW blade chord stations. The spring, damper and inerter act in parallel.'),
       ('Cable geometry','Table 2 and Fig. 7(a). Four guide offsets reflect while all seven segment lengths and both terminal actions match. Offsets are enlarged. The reflection amplitude is half the distance between the offset vectors.'),
       ('Stationary tests','Sections 2.3 and 4.1. The first-mode coupling and the static self and cross compliances match. Fig. 7(c) gives the difference in deflection per unit cable tension at 1,079 spanwise stations in the embedded worksheet.'),
       ('Transfer functions','Eq. (28), Fig. 9(a) and Section S13. The static deflections under cable and tip loads have a larger mass-weighted overlap on P than on Q. This separates the transfer slopes.'),
       ('Shared tuning','Section 6.4 and Fig. 16(b) and (c). Peak tip gain is maximized over the stated speeds and carrier band with 576 elements per blade and harmonic order eight. Bounds of 0.15408% to 0.15429% and 0.02997% to 0.03018% give the two rounded estimates.'),
       ('Tuning errors','Sections 6.5 and 6.6, Fig. 17(d), Tables S13 and S14 and Eq. (S54). Both bounds use the larger nominal optimum. Adverse error pairs exclude sharing. The upper bound for separate settings covers the full error square.'),
    ]
    f=sl.notes_slide.notes_text_frame
    f.clear()
    for j,(name,scope) in enumerate(notes):
        p=f.add_paragraph() if j else f.paragraphs[0]
        p.space_after=Pt(3)
        for data,b in [(name+'. ',True),(scope,False)]:
            r=p.add_run();r.text=data
            r.font.size=Pt(10.8);r.font.name=FONT;r.font.bold=b;r.font.color.rgb=rgb(INK)
            r._r.get_or_add_rPr().set('lang','en-US')
    return notes

def worksheets(o,chartkind):
    f=io.BytesIO()
    book=xlsxwriter.Workbook(f,{'in_memory':True,'strings_to_urls':False})
    book.set_properties({'title':'Blade deflection and cable geometry' if chartkind=='curve' else 'Inerter tuning and peak gain','author':''})
    def fmt(**kwargs):
        return book.add_format({'font_name':FONT,'font_size':12,'font_color':'#'+INK,'valign':'vcenter',**kwargs})
    head=fmt(bold=True,font_color='#FFFFFF',bg_color='#'+INK,text_wrap=True)
    common=fmt()
    path=fmt(bold=True,font_color='#'+BLUE)
    series=fmt(num_format='0.0000000000')
    value=fmt(num_format='0.00000000')
    bounds=fmt(num_format='0.0000000000')
    def sheet(title,headers,ww,tab):
        ss=book.add_worksheet(title)
        ss.set_tab_color('#'+tab)
        ss.freeze_panes(1,1);ss.hide_gridlines(2)
        ss.set_default_row(20)
        ss.set_row(0,37,head)
        for j,(txt,w) in enumerate(zip(headers,ww)):
            ss.write_string(0,j,txt,head)
            ss.set_column(j,j,w,common)
        return ss
    if chartkind=='curve':
        g=sheet('Sheet1',['Distance from root (m)','P minus Q in nm/N'],[31,33],BLUE)
        for j,(x,y) in enumerate(o['curve'],1):
            g.write_number(j,0,x,series); g.write_number(j,1,y,series if abs(y)>1e-8 else common)
        n=sheet('Cable paths',['Station','Distance from root (m)','P offset (m)','Q offset (m)','Chord (m)'],[21,29,27,27,26],VIOLET)
        geom=rows(N/'anchor_results/locked/refined/geometry.csv')
        for j,((x,p),(_,q)) in enumerate(zip(*o['paths'])):
            n.write_string(j+1,0,('Root' if j==0 else 'Tip' if j==7 else 'Guide '+str(j)),path)
            for k,c in enumerate((x,p,q,float(geom[j]['chord_m'])),1):n.write_number(j+1,k,c,series)
        g=sheet('Blade chord',['Rotor radius (m)','Chord (m)'],[30,24],BLUE)
        for j,(x,w) in enumerate(o['chord'],1):
            g.write_number(j,0,x,value);g.write_number(j,1,w,value)
        n=sheet('Static fields',['Distance from root (m)','Path P (nm/N)','Path Q (nm/N)'],[30,32,32],TEAL)
        for j,r in enumerate(rows(N/'anchor_results/locked/refined/profiles.csv'),1):
            for c,v in enumerate(['x_m','plus_nmN','minus_nmN']):n.write_number(j,c,float(r[v]),series)
    else:
        g=sheet('Sheet1',['Comparison','Peak gain excess in percent'],[56,37],TEAL)
        names=['Separate settings under errors, upper bound','Shared setting under errors, lower bound',' ','Exact shared setting, larger optimum','Exact shared setting, individual optima']
        v=o['plot_pct']
        for j,(n,p) in enumerate(zip(names,[v[3],v[2],None,v[1],v[0]]),1):
            g.write_string(j,0,n,common)
            if p is not None:g.write_number(j,1,p,bounds)
        g=sheet('Peak excess',['Condition','Reference','Setting','Lower bound (%)','Upper bound (%)','Limit (%)'],[33,25,23,25,25,17],ORANGE)
        for j,r in enumerate([['Exact coefficients','Individual optima','Shared',o['comparison'][0]['low'],o['comparison'][0]['high'],.1],
            ['Exact coefficients','Larger optimum','Shared',o['comparison'][1]['low'],o['comparison'][1]['high'],.1],
            ['Independent errors','Larger optimum','Shared',float(o['robust']['shared_lower']),None,.1],
            ['Independent errors','Larger optimum','Separate',None,float(o['robust']['separate_upper']),.1]],1):
            for k,s in enumerate(r):
                if k<3:g.write_string(j,k,s,common)
                elif s!=None:g.write_number(j,k,s,bounds if k!=5 else common)
        g=sheet('Operating conditions',['Quantity','Value','Unit'],[44,30,20],BLUE)
        for j,(k,n,u0) in enumerate([('Rotor rating',5,'MW'),('Reflection amplitude',1.20,'m'),('Pretension',0,'kN'),('Blade elements',576,''),('Harmonic order',8,''),
            ('Rotor speed',.75,'rad/s'),('Rotor speed',1,'rad/s'),('Rotor speed',1.27,'rad/s'),('Lower carrier frequency',5,'rad/s'),('Upper carrier frequency',9,'rad/s'),
            ('Peak excess limit',.1,'%'),('Stiffness error radius',.1,'%'),('Damping error radius',.1,'%')],1):
            g.write_string(j,0,k,path);g.write_number(j,1,n,common);g.write_string(j,2,u0,common)
    book.close()
    parts=formats.unpack(io.BytesIO(f.getvalue()))
    formats.metadata(parts)
    normalize_fonts(parts)
    return formats.package(parts)

def normalize_fonts(parts):
    for k,b in list(parts.items()):
        if not k.endswith('.xml'):continue
        root=ET.fromstring(b)
        dirty=False
        for a in root.iter():
            if a.get('typeface') is not None:
                if a.get('typeface') not in (FONT,MATH):
                    a.set('typeface',FONT);dirty=True
            if ttype(a)=='font' and a.get('script') is not None and a.get('typeface')!=FONT:
                a.set('typeface',FONT);dirty=True
            if ttype(a)=='font' and a.find('{*}name') is not None and a.find('{*}sz') is not None:
                a.find('{*}name').set('val',FONT)
                for s in a.findall('{*}scheme'):a.remove(s)
                dirty=True
        if dirty:parts[k]=write_xml(root)
def tidy(p,o):
    # Do not alter slide geometry or numerical caches. Preserve native Office fallback parts.
    files=formats.unpack(p)
    formats.metadata(files)
    normalize_fonts(files)
    for key,b in list(files.items()):
        if key.endswith('.xlsx'):
            with z.ZipFile(io.BytesIO(b)) as wk:
                kind='curve' if b'P minus Q' in wk.read('xl/sharedStrings.xml') else 'decision'
                if kind=='decision':assert b'Peak gain excess' in wk.read('xl/sharedStrings.xml')
            files[key]=worksheets(o,kind)
    # Office can write absolute working paths into extension metadata on save.
    for k,b in list(files.items()):
        if k.startswith('ppt/') and k.endswith('.xml') and b'absPath' in b:
            root=ET.fromstring(b)
            for el in root.findall('.//{*}absPath'):
                q=el.getparent();q.remove(el)
                if not len(q):q.getparent().remove(q)
            files[k]=write_xml(root)
    p.write_bytes(formats.package(files))

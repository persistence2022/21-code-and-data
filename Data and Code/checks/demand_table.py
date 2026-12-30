from pathlib import Path
import json,csv,sys,hashlib
from decimal import Decimal
BASE=Path(__file__).resolve().parents[1]
def entries(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def match(rows,**kwargs):
    row,=[r for r in rows if all(r[k]==str(v)for k,v in kwargs.items())]
    return row
def average(row,key):
    a,b=(Decimal(row[key+'_'+c])for c in ('lo','hi'))
    if not 0<a<=b:raise ValueError(key)
    return format((a+b)/2,'.4f')
def digest(f):return hashlib.sha256(f.read_bytes()).hexdigest()
def make(root,destination):
    folder=Path(root).resolve(strict=True)
    dst=Path(destination).resolve()
    for src in (BASE,folder):
        if dst.is_relative_to(src)or src.is_relative_to(dst):raise ValueError('Use a new external folder')
    dst.mkdir(parents=True,exist_ok=True)
    a,b=(folder/'evidence'/(n+'.csv') for n in ('ranking','capacity'))
    rank=entries(a)
    limits=entries(b)
    origin=[['demand/evidence/'+f.name,len(entries(f)),digest(f)]for f in (a,b)]
    rows=[]
    for load in ('100','500'):
        case='n576_H8_T'+load
        for command,label in (('P','P'),('Q','Q'),('joint','Joint'),('retain','Retain')):
            fields=dict(case=case,command=command)
            force=match(rank,**fields,quantity='elastic')
            travel=match(rank,**fields,quantity='stroke')
            tip=match(limits,**fields,basis='tip')
            band=match(limits,**fields,basis='band')
            p=format(Decimal(force['tension_N'])/1000,'.4f')
            rows.append([p,label,average(force,'P'),average(force,'Q'),average(travel,'P'),average(travel,'Q'),
                         average(tip,'switch_MNm'),average(band,'switch_MNm')])
    q=dict(id='7',section='7.2',title='Peak elastic force, device travel and switch ratios for the matched paths',
        headers=['Tension\n(kN)','Command','Force P\n(N/N)','Force Q\n(N/N)','Travel P\n(μm/N)','Travel Q\n(μm/N)','At tip\n(MN/m)','Band\n(MN/m)'],
        widths=[21,23,21,21,21,21,21,21],data=rows,right=2,origins=origin,
        note='Each command acts on both paths at $a=1.20\\,\\text{m}$ with 576 elements and $H=8$. P and Q target the named path. Joint minimizes the worst relative loss. Retain uses the unloaded calibration. Force and travel are separate maxima per unit tip force norm over all nine channels from 5 to 9 rad/s. At tip uses each path at its own tip peak. Band uses separate maxima. Each switch equals the larger force divided by the larger travel across paths. Entries are rounded interval midpoints.')
    (dst/'Table_7.json').write_text(json.dumps(q,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    with (dst/'Table_7.csv').open('w',encoding='utf-8-sig',newline='')as f:
        writer=csv.writer(f)
        writer.writerow(q['headers'])
        writer.writerows(rows)
    return q
def audit(data,destination):
    for f in ['Table_7.json','Table_7.csv']:
        if digest(BASE/'decision_table'/f)!=digest(destination/f):raise ValueError('Table differs '+f)
    print('Device table verified against full-precision response inputs')
if __name__=='__main__':
    import tempfile
    if sys.argv[1]=='audit':
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)
            make(BASE/'demand',path)
            audit(BASE/'demand',path)
    else:
        work=Path(sys.argv[1]).resolve()
        if work.is_relative_to(BASE)or BASE.is_relative_to(work):raise ValueError('Separate work area')
        data=work/'demand' if (work/'demand').is_dir()else BASE/'demand'
        destination=work/'decision_table'
        make(data,destination)
        audit(data,destination)


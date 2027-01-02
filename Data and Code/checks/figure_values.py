from pathlib import Path
from collections import defaultdict
import csv, hashlib, json, math, argparse, sys
from locations import SOURCE, OBS
HERE=Path(__file__).resolve().parent

def need(test,*why):
    if not test:raise ValueError(' '.join(map(str,why)))
def digest(p):
    with p.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as stream:return list(csv.DictReader(stream))
def ordered(p):
    return [q for q in json.loads((HERE/'placements.json').read_text('utf8'))]
def cell(t):
    if t is None:raise ValueError('Ragged table')
    try:
        f=float(t)
        if math.isfinite(f):return f
        return str(f).lower()
    except ValueError:return t
def signature(row,names):
    return tuple(cell(row[k])for k in names)
def relaxed(a,b):
    if a==b:return True
    return isinstance(a,float) and isinstance(b,float) and math.isclose(a,b,rel_tol=2.e-13,abs_tol=0.)
def check_rows(orig,dest,cols,source):
    pos=defaultdict(list)
    for j,u in enumerate(orig):pos[signature(u,cols)].append(j)
    count=0;limit=0.
    for line,item in enumerate(dest,2):
        y=signature(item,cols)
        if pos.get(y):pos[y].pop();continue
        found=None
        for x,v in pos.items():
            if not v:continue
            if all(relaxed(a,b)for a,b in zip(x,y,strict=True)):
                found=x;break
        if found is None:raise ValueError('Unmatched row '+str(line)+' of '+str(source)+' '+str(y)[:95])
        pos[found].pop()
        for a,b in zip(found,y,strict=True):
            if a!=b:
                count+=1
                limit=max(limit,abs(a-b)/max(abs(a),abs(b)))
    return count,limit
FIELDS='figure panels plot_data scientific_source source_rows output_rows fields method changed_numeric_spelling max_relative_deviation source_SHA256 plot_SHA256'.split()
def link_map(figures,items):





    plan=read(HERE/'plot_links.csv')
    names=['figure','panels','data','source','n']
    def key(r):
        return tuple(r[k] for k in names)
    expected={key(r):json.loads(r['columns']) for r in plan}
    need(len(expected)==len(plan) and len(expected)>0,'Repeated or absent registered link')
    seen=set()
    by_id={}
    for v in items:
        label=v['id']
        parent=figures/('Figure_'+label)
        source=parent/'data_sources.csv'
        deps=read(source) if source.is_file() else []
        by_id[label]=deps
        for d in deps:
            token=key(dict(d,figure=label))
            need(token in expected and token not in seen,'Wrong or repeated plot link',label,d['data'])
            seen.add(token)
    need(seen==set(expected),'Missing plot link',sorted(set(expected)-seen)[:1])
    return by_id,expected

def check(figures,data=SOURCE,obs=OBS,demand=HERE.parent/'demand',spectral=HERE.parent/'spectral',
          position=HERE.parent/'carrier_readings',switches=HERE.parent/'switch_review'):
    report=[];seen=set();num=0;values=0
    items=ordered(figures)
    link,expected=link_map(figures,items)
    for v in items:
        label=v['id'];parent=figures/('Figure_'+label)
        need(parent.is_dir(),'Figure folder',parent)
        deps=link[label]
        need(bool(deps)==(label not in ('2','S38')),'Expected source count',label)
        need({t['data']for t in deps}=={f.name for f in(parent/'data').glob('*.csv')},'Unassigned data',label)
        for dep in deps:
            external=dep['source'].startswith('observations/')
            need(not external or label in ('S64','S7','S56'),'Unexpected observation table',label)
            extra=dep['source'].startswith('demand/')
            need(extra==(label in ('19','S65','S66')),'Wrong demand source',label)
            masks=dep['source'].startswith('spectral/')
            need(masks==(label=='S67'),'Unexpected spectral source',label)
            span=dep['source'].startswith('carrier_readings/')
            need(span==(label=='S68'),'Wrong frequency comparison source',label)
            channels=dep['source'].startswith('switch_review/')
            need(channels==(label=='S69'),'Wrong restriction source',label)
            home=switches if channels else position if span else spectral if masks else demand if extra else obs if external else data
            prefix='switch_review/' if channels else 'carrier_readings/' if span else 'spectral/' if masks else 'demand/' if extra else 'observations/' if external else ''
            rel=dep['source'].removeprefix(prefix)
            if rel=='gravity/curves.csv':
                need(label=='S39' and dep['data']=='harmonic_parts.csv','Unexpected gravity source',label)
                home=HERE.parent
                prefix=''
            src=home/rel;dst=parent/'data'/dep['data']
            need(src.resolve().is_relative_to(home.resolve())and dst.resolve().parent==parent.resolve()/'data','Outside source')
            need(digest(src)==dep['source_sha']and digest(dst)==dep['data_sha'],'Plot or source hash',label,dep['data'])
            out=read(dst);n=len(out);m=None;delta=0.;cnt=0
            need(n==int(dep['n']) and n>0,'Row count',label,n,dep['n'])
            fields=list(out[0])
            key=(label,dep['panels'],dep['data'],dep['source'],dep['n'])
            need(fields==expected[key] and all(None not in row and None not in row.values() for row in out),
                 'Column names or incomplete rows',label,dep['data'])
            need(set(dep['panels'].replace(' ',''))<=set(v['panels']),'Panel',label,dep['panels'])
            if dst not in seen:
                seen.add(dst);num+=n;values+=n*len(fields)
            if dep['source_sha']==dep['data_sha']:
                method='identical';m=n
            else:
                raw=read(src);m=len(raw)
                if label=='S45' and dep['data']=='thresholds.csv':
                    if rel.endswith('rotors.csv'):
                        rotor,=[r for r in raw if float(r['MW'])==5]
                        for r in out:
                            calc=float(r['threshold'])/float(rotor['mi'])
                            got=float(r['ratio'])
                            need(relaxed(calc,got),'Inertance normalization')
                            cnt+=int(calc!=got)
                            delta=max(delta,abs(calc-got)/calc)
                        method='threshold divided by nominal inertance'
                    else:
                        need(rel.endswith('projection.csv')and n==3,'Thresholds')
                        cols=[f for f in fields if f!='ratio']
                        need({(int(r['case_id']),float(r['Omega'])) for r in out}=={(1,.75),(1,1.),(1,1.27)},'Operating points')
                        cnt,delta=check_rows(raw,out,cols,rel);method='operating points'
                else:
                    need(set(fields)<=set(raw[0]),'Unexpected derived columns',label,rel)
                    cnt,delta=check_rows(raw,out,fields,rel)
                    method=('all rows' if m==n else 'selected rows')+(' and columns' if len(fields)!=len(raw[0])else '')
            report.append([label,dep['panels'],dst.name,rel if rel=='gravity/curves.csv' else (prefix or 'numerical/')+rel,m,n,len(fields),method,cnt,format(delta,'.17g'),dep['source_sha'],dep['data_sha']])
    from page_mapping import validate as check_mapping
    check_mapping(figures)
    print('Source links',len(report),'distinct plot tables',len(seen),'rows',num,'cells',values,flush=True)
    print('Non-identical CSV pairs',sum(t[7]!='identical'for t in report),'largest numeric difference',max(float(t[9])for t in report))
    return report


def publication(root):
    from page_mapping import decode
    sys.path.insert(0,str(HERE.parent))
    from Vector_check import compare
    base=HERE.parent
    archive=base.parent/'Figures'
    scheme=json.loads((base/'Drawing.json').read_text('utf-8-sig'))
    records=read(SOURCE/'Figure_map.csv')
    traces=scheme['article_data']
    outputs=dict(scheme['outputs'])
    native={'1','2','3','S8','S38'}
    expected={str(i)for i in range(1,21)}|{'S'+str(i)for i in range(1,80)}
    need(len(records)==99 and {r['paper_id']for r in records}==set(traces)==expected,'Article order')
    need((root/'article/Main/Figures').is_dir() and (root/'supplement/Supplement/Figures').is_dir(),
         'Supply the complete output root created by the artwork task')
    links=0
    rows=0
    fields=0
    docs=0
    seen=set()
    largest=0.
    for item in records:
        label=item['paper_id']
        name='Figure_'+label
        plate=traces[label]
        panel=set(item['panels'])
        sub=label.startswith('S')
        target=(root/'supplement/Supplement/Figures' if sub else root/'article/Main/Figures')/name
        for ext in ('.svg','.pdf','.emf')+(('.pptx',)if label in native else ()):
            file=target/(name+ext)
            need(file.resolve(strict=True).is_relative_to(root),'Unexpected drawing path')
            group=archive/('Supplementary_Information' if sub else 'Main_Manuscript')
            compare((group if group.is_dir() else archive)/name/file.name,file)
        need(len(plate)==int(item['source_links']),'Input count',label)
        if label in native:
            for entry in plate:
                src=base/entry['input']
                need(src.resolve(strict=True).is_relative_to(base),'Outside drawing inputs')
                dep=read(src)
                need(len(dep)==entry['rows']and set(entry['columns'])<=set(dep[0]),'Drawing data',label)
                need(set(entry['panels'])<=panel,'Drawing panel',label)
                if not sub:
                    need(digest(base/item['data']/entry['name'])==digest(src),'Drawing basis',label)
                links+=1
            continue
        decode((target/(name+'.emf')).read_bytes())
        docs+=1
        if sub:
            folder=root/'supplement'/outputs[name]
        else:
            folder=(root/'article/operating'/name if label=='20' else root/'article'/Path(*Path(item['program_or_slide']).parts[1:-1])/'Rendered'/name)
        need(folder.resolve(strict=True).is_relative_to(root),'Unexpected plot folder',label)
        index=read(folder/'data_sources.csv')
        need({x['name']for x in plate}=={f.name for f in (folder/'data').glob('*.csv')},'File list',label)
        def token(panels,name,rel,n):
            return panels.replace(' ',''),name,rel,int(n)
        plan={token(x['panels'],x['name'],x['source'],x['rows']):x for x in plate}
        need(len(plan)==len(plate)==len(index),'Association count',label)
        need(set(''.join(x['panels']for x in plate))==panel,'Panel coverage',label)
        for y in index:
            key=token(y['panels'],y['data'],y['source'],y['n'])
            need(key in plan,'Unknown or repeated plot input',label,key)
            rule=plan.pop(key)
            p=folder/'data'/y['data']
            src=base/rule['input']
            need(p.resolve(strict=True).parent==folder.resolve()/'data','Outside plotted data',label)
            need(src.resolve(strict=True).is_relative_to(base),'Outside scientific data',label)
            need(digest(p)==y['data_sha'] and digest(src)==y['source_sha'],'Incorrect scientific link',label,p.name)
            data=read(p)
            need(len(data)==rule['rows'] and data and list(data[0])==rule['columns'],'Column order or length',label,p.name)
            need(all(None not in x and None not in x.values()for x in data),'Incomplete row',label,p.name)
            if p not in seen:
                seen.add(p)
                rows+=len(data)
                fields+=len(data)*len(data[0])
            if y['data_sha']!=y['source_sha']:
                orig=read(src)
                cols=list(data[0])
                if label=='S45' and p.name=='thresholds.csv' and src.name=='rotors.csv':
                    mi,=(float(q['mi'])for q in orig if float(q['MW'])==5.)
                    need(mi>0 and len(data)==3,'Inertance basis')
                    for q in data:
                        calc=float(q['threshold'])/mi
                        got=float(q['ratio'])
                        need(calc>0 and math.isfinite(calc) and relaxed(calc,got),'Derived ratio',label)
                        largest=max(largest,abs(calc-got)/calc)
                else:
                    if label=='S45' and p.name=='thresholds.csv':
                        need(src.name=='projection.csv'and len(data)==3,'Projection input')
                        need({(int(q['case_id']),float(q['Omega']))for q in data}=={(1,.75),(1,1.),(1,1.27)},'Carrier set')
                        cols.remove('ratio')
                    need(set(cols)<=set(orig[0]),'Unknown columns',label)
                    n_alt,error=check_rows(orig,data,cols,src)
                    need(error<=2.e-13,'Numerical mismatch',label,p.name)
                    largest=max(largest,error)
            links+=1
        need(not plan,'Incomplete plot links',label)
    need((links,len(seen),rows,fields,docs)==(500,484,152707,2380013,94),'Manuscript data coverage')
    print('Manuscript figures',len(records),'quantitative mappings',docs,'data links',links,'distinct plot tables',len(seen))
    print('Selected rows',rows,'cells',fields,'largest relative deviation',largest)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('figures',type=Path)
    args=p.parse_args()
    root=args.figures.resolve(strict=True)
    if (root/'article').is_dir() or (root/'supplement').is_dir():
        publication(root)
    elif (root/'Figure_1/Figure_1.pptx').is_file() and not (root/'Figure_1/data_sources.csv').is_file():
        p.error('Use the artwork output root containing article and supplement. The supplied Figures directory holds the vector exports.')
    else:
        check(root)


import argparse,sys,re,json,csv,shutil,hashlib
from pathlib import Path
here=Path(__file__).resolve().parent
def read(f):
    with f.open('r',encoding='utf-8-sig',newline='')as fh:return list(csv.DictReader(fh))
def sha(f):
    with f.open('rb')as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def ready(ok,txt):
    if not ok:raise ValueError(txt)
def placements():
    z=json.loads((here/'placement.json').read_text('utf-8'))
    ready([r['id']for r in z]==[str(i)for i in range(1,19)]+['S'+str(i)for i in range(1,64)],'Manuscript order')
    ready(set(r['plot']for r in z)=={str(i)for i in range(1,29)}|{'S'+str(i)for i in range(1,54)},'Plot order')
    for r in z:
        letters='abc'if r['id']=='1'else'ab' if r['id']=='S38'else'abcd'
        ready(all('('+j+')'in r['caption'] for j in letters),r['id'])
        ready(not re.search('[;:"“”‘’–—、]',r['caption']),r['id'])
    return z
def readable(s):
    a=s.replace('$','').replace(r'^\circ','°')
    return re.sub(r'(?<=[ ,])-(?=\d)', '−',a.replace(r'\varepsilon','ε').replace(r'\ln','ln').replace('(1-ε)','(1−ε)'))
def compose(w):
    base=w/'run'
    out=w/'figures'
    for p in (base,base/'figures',out):
        ready(p.resolve().is_relative_to(w),p)
    report=[]
    for r in placements():
        i,source=r['id'],r['plot']
        old='Figure_'+source;name='Figure_'+i
        raw=base/'figures'/old;new=out/name
        ready(raw.resolve().is_relative_to(base) and new.resolve().is_relative_to(out),new)
        new.mkdir(parents=True,exist_ok=True)
        native='.pptx'if source in ['1','2','3','15','19']else'.svg'
        job=[]
        for extension in (native,'.emf','.pdf'):
            job.append((raw/(old+extension),new/(name+extension)))
        dep=raw/'data_sources.csv'
        if dep.exists():
            job.append((dep,new/dep.name))
            for item in read(dep):
                data=raw/'data'/item['data']
                ready(sha(data)==item['data_sha'],data)
                origin=item['source']
                q=(w if origin.split('/')[0]in ['resolution_results','transition','decision_checks','family_results','threshold_results','coordinate_results','closure_checks','continuum_results','order_results','shooting_results','balance_results','tangent_results','peak_results','scale_results','setpoint_results','sharpen_results','implementation_results','channel_results','error_results','radius_results','mesh_results','reserve_results','border_results','coupling_results','cross_results'] else base)/origin
                ready(q.resolve().is_relative_to(w) and sha(q)==item['source_sha'],q)
                job.append((data,new/'data'/data.name))
        elif source=='1':

            lines=[]
            for panel,f in [('b','geometry'),('c','optimum')]:
                sourcepath=base/'anchor_results/locked/refined'/(f+'.csv')
                job.append((sourcepath,new/'data'/sourcepath.name))
                lines.append([panel,sourcepath.name,len(read(sourcepath)),sourcepath.relative_to(base).as_posix(),sha(sourcepath),sha(sourcepath)])
            with (new/'data_sources.csv').open('w',encoding='utf-8',newline='')as stream:
                writer=csv.writer(stream,lineterminator='\n')
                writer.writerow(['panels','data','n','source','source_sha','data_sha'])
                writer.writerows(lines)
        elif source not in ['2','3']:raise ValueError('Missing provenance '+source)
        for p,q in sorted(set(job)):
            ready(q.resolve().is_relative_to(new)and p.stat().st_size>0,q)
            q.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(p,q)
            ready(sha(p)==sha(q),q)
        (new/'caption.txt').write_text('Figure '+i+'. '+readable(r['caption'])+'\n',encoding='utf-8',newline='\n')
        report.append((i,source,r['section'],(new/(name+native)).relative_to(out).as_posix(),
            sha(new/(name+native)),sha(new/(name+'.pdf')),sha(new/(name+'.emf')),sha(new/'caption.txt')))
    with (w/'figure_manifest.csv').open('w',encoding='utf-8',newline='')as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow(['figure','source_plot','section','native','native_sha','pdf_sha','emf_sha','caption_sha'])
        wr.writerows(report)
    print('Assembled',len(report),'figures, native files, source data, captions, PDF and EMF at',out)
if __name__=='__main__':
    w=Path(sys.argv[1]).resolve()
    if w.is_relative_to(here.parent)or here.parent.is_relative_to(w):raise ValueError('Use an isolated work directory')
    compose(w)

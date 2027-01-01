from pathlib import Path
import os,sys,csv,shutil,subprocess,argparse
from Vector_check import compare,rawhash,preserve_spacing

ROOT=Path(__file__).resolve().parent
ART=ROOT.parent/'Figures'
if (ART/'Main_Manuscript').is_dir():
    ART=ART/'Main_Manuscript'

def run(script,*args,env):
    subprocess.run([sys.executable,'-B','-X','utf8',str(script),*map(str,args)],check=True,env=env,cwd=script.parent)


def append_tables(location,section,out):
    rows=[]
    tables=out/'Tables'
    tables.mkdir(exist_ok=True,parents=True)
    reference=ROOT.parent/'Tables'
    for n in {2:[1],4:[2,3,4],6:[5,6],7:[7]}.get(section,[]):
        key='Table_'+str(n)
        name=key+'.csv'
        if section==6:
            src=location/'Tables'/name
            how='checked against recalculated rows'
        else:
            src,=(location/'Data and Code/Rendered').rglob(name)
            how='regenerated'
        if rawhash(src)!=rawhash(reference/name):raise ValueError('Table differs '+str(n))
        shutil.copyfile(src,tables/name)
        rows.append([key,'.csv',how,0,rawhash(src)])
    return rows

def rebuild(work):
    work=work.resolve()
    if work.is_relative_to(ROOT.parent) or ROOT.parent.is_relative_to(work):
        raise ValueError('Use a new work directory outside the article and its inputs')
    if not __debug__ or os.name!='nt':
        raise ValueError('Use Windows with assertions enabled for the three vector formats')
    work.mkdir(parents=True,exist_ok=True)
    if list(work.iterdir()):
        raise ValueError('Use an empty work directory')
    scratch=work/'scratch'
    scratch.mkdir()
    env=dict(os.environ,OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',MKL_NUM_THREADS='1',
             NUMEXPR_NUM_THREADS='1',MPLBACKEND='Agg',PYTHONDONTWRITEBYTECODE='1',
             MPLCONFIGDIR=str(scratch/'mpl'),PYTHONUTF8='1',EXPORT_EMF='1',P21_EMF='1',
             TEMP=str(scratch),TMP=str(scratch),TMPDIR=str(scratch))
    run(ROOT/'Figure_1/check_figure.py',env=env)
    out=work/'Main'
    results=[]
    for i in (1,2,3):
        name=f'Figure_{i}'
        dst=out/'Figures'/name
        shutil.copytree(ART/name,dst)
        for item in sorted(dst.iterdir()):
            if rawhash(item)!=rawhash(ART/name/item.name):raise ValueError(name)
            results.append([name,item.suffix,'native source or export',0,rawhash(item)])
    for section,indices in [(2,[4]),(3,[5,6]),(4,[7,8,9]),(5,[10,11,12]),(6,list(range(13,19))),(7,[19])]:
        section_id=f'Section_{section}'
        print('Rebuilding',section_id,flush=True)
        location=work/section_id
        shutil.copytree(ROOT/'Article'/section_id,location)
        folder=location/'Data and Code'
        for script in (['Table_1.py','Figure_4.py'] if section==2 else ['Rebuild.py']):
            run(folder/script,env=env)
        results.extend(append_tables(location,section,out))
        for i in indices:
            name=f'Figure_{i}'
            dst=out/'Figures'/name
            dst.mkdir(parents=True)
            for ext in ('.pdf','.svg','.emf'):
                found=[f for f in location.rglob(name+ext)]
                if len(found)!=1:raise ValueError((section_id,name,ext,found))
                f=dst/(name+ext)
                shutil.copyfile(found[0],f)
                preserve_spacing(f)
                status,diff=compare(ART/name/f.name,f)
                results.append([name,ext,status,diff,rawhash(f)])
    run(ROOT/'design/operating_figures.py','--work',work/'operating','--part','article',env=env)
    name='Figure_20'
    dst=out/'Figures'/name
    dst.mkdir(parents=True)
    for ext in ('.pdf','.svg','.emf'):
        f=dst/(name+ext)
        shutil.copyfile(work/'operating'/name/f.name,f)
        preserve_spacing(f)
        status,diff=compare(ART/name/f.name,f)
        results.append([name,ext,status,diff,rawhash(f)])
    if len([r for r in results if r[2] in ('exact','device fields only')])!=51:
        raise ValueError('Missing vector outputs')
    if sum(r[1]=='.csv'for r in results)!=7:raise ValueError('Missing article tables')
    with (out/'Artwork.csv').open('w',newline='',encoding='utf-8-sig') as stream:
        writer=csv.writer(stream)
        writer.writerow(['Name','Format','Match','Device records','SHA256'])
        writer.writerows(results)
    print('Checked seven tables and completed 17 quantitative figures. Three native PowerPoint illustrations retained.')

if __name__=='__main__':
    p=argparse.ArgumentParser(description='Rebuild the article tables and quantitative figures from their input records.')
    p.add_argument('--work',type=Path,required=True)
    rebuild(p.parse_args().work)

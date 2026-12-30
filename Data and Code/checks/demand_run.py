import os,sys,shutil,datetime as dt,tempfile
from pathlib import Path
from demand_scan import (BASE,HERE,generate,read,emit,sha,need,identity)
from demand_refine import compute as refined
from demand_local import compute as locate
from demand_exchange import compute as exchange
from demand_summary import interval_report
from demand_audit import check

ARCHIVE=HERE.parent/'demand'

def message(*s):
    print(dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'),*s,flush=True)

def compare(root):
    def files(base):return {p.relative_to(base) for p in base.rglob('*') if p.is_file()}
    expected=files(ARCHIVE)
    actual=files(root)
    need(expected==actual,('Demand inventory',sorted(str(x)for x in expected^actual)))
    for f in sorted(actual):
        if f.name=='paired_cost.csv':
            def timing(v):
                return [(r['id'],float(r['omega']),r['replicate'],r['first'])for r in read(v/f)]
            need(timing(root)==timing(ARCHIVE),'Timing design')
        else:need(sha(root/f)==sha(ARCHIVE/f),('Demand results changed',str(f)))
    message('Numerical tables matched',len(actual)-1,'and paired timing keys matched')

def dependence(data):
    return (identity(data,'full'),{f.name:sha(f)for f in sorted(HERE.glob('demand_*.py')) if 'figure'not in f.name})

def build(work,data,workers):
    work=Path(work).resolve()
    need(work==Path(work).absolute() and not (work.is_relative_to(HERE.parent) or HERE.parent.is_relative_to(work)),
         'Work area must be separate')
    work.mkdir(exist_ok=True,parents=True)
    target=work/'demand'
    cache=work/'demand_cache'
    need(not target.exists()and not target.is_symlink(),'Use a work folder with no finished demand results')
    need(cache.resolve()==cache and not cache.is_symlink(),'Separate regular cache')
    cache.mkdir(exist_ok=True)
    snapshot=dependence(data)
    with tempfile.TemporaryDirectory(dir=work,prefix='device_')as temp:
        dest=Path(temp)/'tables'
        a,b,c,h=[dest/x for x in ('primary','refined','exchange','tip')]
        message('Output-specific enclosures')
        generate(data,a,cache/'primary',workers=workers)
        timing=[r for f in sorted((cache/'primary').glob('mesh*/profile.csv')) for r in read(f)]
        emit(dest/'paired_cost.csv',timing)
        message('Independent projection and tighter certificates')
        refined(data,b,cache/'refined',workers=workers)
        message('All candidate tip peak tiles')
        locate(data,a,b,h,workers)
        message('Full beam checks and crossed spectra')
        exchange(data,b,c)
        interval_report(a,b,c,h,dest/'evidence')
        import demand_orders
        demand_orders.compute(c,dest/'orders')
        need(snapshot==dependence(data),'Data or code changed during the study')
        check(dest,data)
        dest.rename(target)
    message('Verified study written',target)

def main():
    import argparse
    p=argparse.ArgumentParser(description='Run the complete output-specific frequency study or verify its retained records.')
    p.add_argument('mode',choices=('audit','replay','build','compare'))
    p.add_argument('--work',type=Path)
    p.add_argument('--workers',type=int,default=2)
    a=p.parse_args()
    if a.mode=='audit':return check(ARCHIVE,BASE)
    need(a.work is not None and a.work.resolve()==a.work.absolute() and a.workers>=1,'Work directory and worker count')
    w=a.work.resolve()
    if a.mode=='replay':

        build(w,BASE,a.workers)
        compare(w/'demand')
    else:


        from validation import project
        data=project(w)
        if a.mode=='build':build(w,data,a.workers)
        else:
            check(w/'demand',data)
            compare(w/'demand')
if __name__=='__main__':main()


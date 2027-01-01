from pathlib import Path
import csv,hashlib,math,sys
root=Path(__file__).resolve().parents[1]
def group(name):
    if name.startswith('speed_'):return 'speed-coverage'
    if name.startswith('distance_'):return 'distance'
    if name.startswith('transfer_'):return 'policy-transfer'
    if name.startswith('control_'):return 'policy-controls'
    if name=='information'or name.startswith('policy_'):return 'information'
    if name in ('floquet','interior')or name.startswith('frontier'):return 'frontier'
    if name in ('constant','integrations'):return 'periodic-response'
    if name in ('interference','resolution'):return 'mechanisms'
    if name.startswith('precision_'):return 'precision'
    if name=='concentration'or name.startswith('cap'):return 'concentration'
    raise ValueError(name)
def sha(f):
    with f.open('rb')as h:return hashlib.file_digest(h,'sha256').hexdigest()
def check(f,g):
    if not g.is_file()or g.is_symlink():raise FileNotFoundError(g)
    if sha(f)==sha(g):return 'identical'
    with f.open(encoding='utf-8-sig',newline='')as a,g.open(encoding='utf-8-sig',newline='')as b:
        first=csv.reader(a,strict=True)
        other=csv.reader(b,strict=True)
        head=next(first)
        if head!=next(other):raise ValueError(('Fields',g))
        for i,(r,s) in enumerate(zip(first,other,strict=True),2):
            if r==s:continue
            for column,u,v in zip(head,r,s,strict=True):
                if u==v:continue
                try:
                    x,y=float(u),float(v)
                except ValueError:
                    raise ValueError((g,i,column,u,v))
                if not (math.isfinite(x)and math.isfinite(y)and math.isclose(x,y,rel_tol=2.e-12,abs_tol=1.e-14)):
                    raise ValueError((g,i,column,u,v))
    return 'within tolerance'
def compare(folder,only=None):
    totals={}
    for area in ('operating','design'):
        for p in sorted((root/area/'results').glob('*.csv')):
            kind='operating'if area=='operating'else group(p.stem)
            if only and kind!=only:continue
            q=(folder if only else folder/kind)/p.name
            state=check(p,q)
            totals[kind]=totals.get(kind,0)+1
            print(kind,p.name,state)
    required={'operating':34,'frontier':14,'precision':5,'concentration':21,'periodic-response':2,'mechanisms':2,'information':8,'policy-transfer':8,'policy-controls':7,'distance':7,'speed-coverage':3}
    if only:required={only:required[only]}
    if totals!=required:raise ValueError(totals)
    print('Checked',sum(totals.values()),'files',totals)
if __name__=='__main__':compare(Path(sys.argv[1]).resolve(strict=True),sys.argv[2]if len(sys.argv)>2 else None)

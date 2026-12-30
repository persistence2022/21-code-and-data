from pathlib import Path
import argparse, csv, hashlib, json, os, platform, shutil, subprocess, sys
from importlib.metadata import version

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent

def fileid(path):
    if not path or not path.is_file():return ''
    with path.open('rb')as f:return hashlib.file_digest(f,'sha256').hexdigest()

def identity(value):return hashlib.sha256(value.encode('utf8')).hexdigest()

def query(name):
    req=ROOT/('requirements.txt' if name=='solver' else 'requirements-office.txt')
    names=[n for n in req.read_text('utf8').splitlines() if n and not n.startswith('#')]
    items={'Python':identity(platform.python_version())}
    items.update((n,identity(version(n))) for n in names)
    return items

def snapshot(matlab,office):
    current={'solver':query('solver')}
    current['runtime']={'system':identity(platform.platform())}
    exe=shutil.which(matlab)
    if exe:
        program=Path(exe).resolve()
        current['runtime']['MATLAB']=fileid(program)
        current['runtime']['MATLAB manifest']=fileid(program.parent.parent/'VersionInfo.xml')
    if office:
        o=subprocess.run([office,'-B',str(Path(__file__).resolve()),'--probe'],capture_output=True,
                         check=True,text=True,encoding='utf8')
        current['drawing']=json.loads(o.stdout)
        installations=Path(os.environ.get('ProgramFiles','C:/Program Files'))/'Microsoft Office/root'
        apps=list(installations.glob('Office*/POWERPNT.EXE'))
        current['drawing']['PowerPoint']=fileid(apps[0])if len(apps)==1 else ''
        fonts=Path(os.environ.get('WINDIR','C:/Windows'))/'Fonts'
        for face in ('times','timesbd','timesi','timesbi'):
            current['drawing'][face]=fileid(fonts/(face+'.ttf'))
    return {(group,name):digest for group,d in current.items() for name,digest in d.items()}

def main():
    ap=argparse.ArgumentParser(description='Compare the selected interpreters and native tools with the recorded identities.')
    ap.add_argument('--matlab',default='matlab')
    ap.add_argument('--office-python')
    ap.add_argument('--workers',type=int,default=1)
    ap.add_argument('--probe',action='store_true')
    args=ap.parse_args()
    if args.probe:
        print(json.dumps(query('drawing')))
        return
    found=snapshot(args.matlab,args.office_python)
    bad=[]
    with (ROOT/'environment.csv').open(encoding='utf-8-sig',newline='')as f:
        for row in csv.DictReader(f):
            key=row['role'],row['component']
            if key[0]=='drawing' and not args.office_python:
                print(*key,'not requested')
                continue
            ok=found.get(key)==row['identity'] and bool(row['identity'])
            print(*key,'match' if ok else 'different or missing')
            if not ok:bad.append(key)
    if bad:raise SystemExit('The selected environment differs. Check the named components before comparing results.')
    print('Requested execution identities match. This check does not launch native applications.')
if __name__=='__main__':main()

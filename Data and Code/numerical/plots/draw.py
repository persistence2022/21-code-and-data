from pathlib import Path
import sys
import style
import mainfig as main
import supplement as sup
def draw(root,keys=()):
    style.setup(root)
    names=[n[1:]for mod in (main,sup)for n in vars(mod) if n.startswith('f')and n[1:].lstrip('S').isdigit()]
    if 'S5' in (keys if keys else names):
        import shutil
        gravity=Path(__file__).resolve().parents[2]/'gravity/curves.csv'
        target=style.file('harmonic_parts')
        if style.HOME==style.BASE or target.resolve()!=target:
            raise ValueError('Select an isolated drawing directory')
        if not target.exists():
            target.parent.mkdir(parents=True,exist_ok=True)
            with gravity.open('rb') as src,target.open('xb') as dst:
                shutil.copyfileobj(src,dst)
        if not target.is_file() or style.sha(target)!=style.sha(gravity):
            raise ValueError('Check the independent gravity curves for Figure S39')
    for key in (keys if keys else names):
        mod=sup if key.startswith('S') else main
        getattr(mod,'f'+key)()
if __name__=='__main__':
    draw(Path(sys.argv[1]) if len(sys.argv)>1 else style.BASE,sys.argv[2:])


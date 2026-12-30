from pathlib import Path
import csv,math
from decimal import Decimal, getcontext
getcontext().prec = 56
D=Decimal
ROOT=Path(__file__).resolve().parent
DATA=ROOT/'Inputs'
OUT=ROOT/'Rendered'/'Calculations'
FIG=ROOT.parent/'Figures'
TAB=ROOT.parent/'Tables'
TENSIONS=('0','26.3894','131.9469')
CASES=['n576_H8_load'+str(x) for x in (0,100,500)]
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:
        return list(csv.DictReader(f,strict=True))
def data(n,stem):
    return read(FIG/('Figure_'+str(n))/'data'/(stem+'.csv'))
def subset(rows,**criteria):
    return [x for x in rows if all(x[k]==str(v) for k,v in criteria.items())]
def one(rows,**criteria):
    x,=subset(rows,**criteria)
    return x
def emit(name,rows):
    OUT.mkdir(exist_ok=True,parents=True)
    with (OUT/(name+'.csv')).open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
    print(name,len(rows))
def require(condition,message):
    if not condition:raise ValueError(message)
def near(x,y,tol=1.e-10):
    if not math.isclose(float(x),float(y),rel_tol=0.,abs_tol=tol):
        raise ValueError((x,y,tol))

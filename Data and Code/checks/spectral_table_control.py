import csv
import json
from decimal import Decimal,ROUND_FLOOR
from pathlib import Path
import sys
import tempfile
from spectral_table import digest,entries,spread,require,BASE
from demand_table import table_labels

FILS=['Table_S17.csv','Table_S17.json']
KEYS={'C2':'add(+1)','L3':'add(-2,+1)','U2':'add(-1)'}

def nearest(array,column):

    val=min(max(Decimal(0),Decimal(r[column+'_lo']),-Decimal(r[column+'_hi'])) for r in array)
    return str(val.quantize(Decimal('0.0001'),rounding=ROUND_FLOOR))

def make(src,dst):
    title,remark=table_labels('S17')
    src=Path(src).resolve(strict=True)
    dst=Path(dst).resolve()
    for z in (BASE,src):
        require(not(dst.is_relative_to(z)or z.is_relative_to(dst)),'Use a separate area')
    dst.mkdir(parents=True,exist_ok=True)
    cases=entries(src/'paired.csv')
    by=entries(src/'summary.csv')
    require(len(by)==108 and len(cases)==9936,'Group count')
    lines=[]
    for tag,key in KEYS.items():
        for h in ('6','8','10'):
            group=[r for r in cases if r['channel']==tag and r['H']==h]
            require(len(group)==1104 and len({(r['n'],r['command'],r['prestrain'],r['key'])for r in group})==1104,
                    'Resolution pairing')
            items=[]
            for label in ('joint','retain'):
                subset=[v for v in group if v['key']==key and v['command']==label]
                require(len(subset)==6,'Two loads at three meshes')
                items.extend(spread(subset,'free'))
            changes=sum(int(v['fixed'])*int(v['free'])<0 for v in group)
            require(changes==sum(int(v['changed']) for v in by if v['channel']==tag and v['H']==h),
                    'Changes of ranking')
            lines.append([tag,h,*items,nearest(group,'fixed'),nearest(group,'free'),str(changes)])
    info=dict(id='S17',section='S17.5.3',title=title,
        headers=['Input','Cutoff','Joint\nlow','Joint\nhigh','Retain\nlow','Retain\nhigh','Fixed\ngap','Free\ngap','Shifts'],
        widths=[15,16,22,22,22,22,18,18,15],data=lines,right=1,
        origins=[['common_orders/'+n,len(x),digest(src/n)]for n,x in [('paired.csv',cases),('summary.csv',by)]],
        note=(remark))
    for f in FILS:
        require((dst/f).resolve()==dst/f,'Redirected table')
    with (dst/FILS[0]).open('w',encoding='utf-8-sig',newline='')as handle:
        w=csv.writer(handle)
        w.writerow(info['headers'])
        w.writerows(lines)
    (dst/FILS[1]).write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    return info

def check(dst):
    for f in FILS:
        require((dst/f).resolve()==dst/f and digest(dst/f)==digest(BASE/'decision_table'/f),'Control table mismatch')
    print('Control table matches signed comparisons')

if __name__=='__main__':
    if sys.argv[1]=='audit':
        with tempfile.TemporaryDirectory()as tmp:
            make(BASE/'common_orders',Path(tmp))
            check(Path(tmp))
    else:
        w=Path(sys.argv[1]).resolve(strict=True)
        dst=w/'decision_table'
        require(dst.resolve()==dst,'Redirected table path')
        make((w if (w/'common_orders').is_dir()else BASE)/'common_orders',dst)
        check(dst)

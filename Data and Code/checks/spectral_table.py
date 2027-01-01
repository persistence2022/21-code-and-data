import csv
import sys
import tempfile
import json
from decimal import Decimal,ROUND_FLOOR,ROUND_CEILING
from pathlib import Path
from demand_table import digest,entries,table_labels
from spectral_angles import require

from locations import ROOT as BASE
ARTIFACTS=['Table_S16.csv','Table_S16.json']
COLUMNS=['Input','Carrier\nlow','Carrier\nhigh','Full\nlow','Full\nhigh','Add\none','Add\ntwo','Omit\none','Peak\nshift']

def spread(rows,prefix):
    v=min(Decimal(r[prefix+'_lo'])for r in rows)
    w=max(Decimal(r[prefix+'_hi'])for r in rows)
    require(v<=w and v*w>0,'Carrier or full band signed range')
    return [str(x.quantize(Decimal('0.0001'),rounding=mode)).replace('-','−')
           for x,mode in [(v,ROUND_FLOOR),(w,ROUND_CEILING)]]

def make(root,destination):
    title,remark=table_labels('S16')
    src=Path(root).resolve(strict=True)
    dst=Path(destination).resolve()
    for z in (BASE,src):
        require(not(dst.is_relative_to(z)or z.is_relative_to(dst)),'Use a separate area')
    dst.mkdir(parents=True,exist_ok=True)
    summary=entries(src/'outcome.csv')
    pairs=entries(src/'comparison.csv')
    require(len(summary)==36 and len(pairs)==5544,'Number of observations')
    lines=[]
    for j in '123':
        for kind in 'CLU':
            code=kind+j
            subset=[r for r in summary if r['channel']==code]
            cases=[r for r in pairs if r['channel']==code]
            require(len(subset)==4 and len(cases)==616 and all(int(r['unresolved_either'])==0 for r in subset),
                    'Resolved contrasts')
            require(len({(r['P'],r['Q'],r['mask'])for r in cases})==616,'Comparison keys')
            full={(r['P'],r['Q']):int(r['free'])for r in cases if r['method']=='complete'}
            carrier={(r['P'],r['Q']):int(r['free'])for r in cases if r['method']=='carrier'}
            counts=[]
            for label in ('one','two','omit'):
                ref=full if label=='omit'else carrier
                count=sum(int(r['free'])*ref[r['P'],r['Q']]<0 for r in cases if r['method']==label)
                require(count==sum(int(v['free_'+label])for v in subset),'Reconstruction count')
                counts.append(str(count))
            moved=sum(int(r['free'])*int(r['fixed'])<0 for r in cases)
            require(moved==sum(int(v['differences'])for v in subset),'Protocol count')
            lines.append([code,*spread(subset,'carrier'),*spread(subset,'full'),*counts,str(moved)])

    info=dict(id='S16',section='S17.5.2',headers=COLUMNS,data=lines,right=1,
        title=title,
        widths=[16,24,24,24,24,14,14,14,16],note=remark,
        origins=[['spectral/'+n,len(records),digest(src/n)]for n,records in
                  [('outcome.csv',summary),('comparison.csv',pairs)]])
    for name in ARTIFACTS:
        require((dst/name).resolve()==dst/name,'Redirected table output')
    with (dst/ARTIFACTS[0]).open('w',encoding='utf-8-sig',newline='')as handle:
        w=csv.writer(handle)
        w.writerow(COLUMNS)
        w.writerows(lines)
    (dst/ARTIFACTS[1]).write_text(json.dumps(info,ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    return info

def verify(dest):
    for f in ARTIFACTS:
        path=Path(dest)/f
        require(path.resolve()==path and path.is_file()and digest(BASE/'decision_table'/f)==digest(path),
                'Travel table discrepancy in '+f)
    print('Checked nine channels of the travel table')

def main():
    if sys.argv[1]=='audit':
        with tempfile.TemporaryDirectory() as temp:
            make(BASE/'spectral',Path(temp))
            verify(Path(temp))
        return
    work=Path(sys.argv[1]).resolve(strict=True)
    source=work/'spectral' if (work/'spectral').is_dir()else BASE/'spectral'
    out=work/'decision_table'
    require(out.resolve()==out,'Separate table directory')
    make(source,out)
    verify(out)

if __name__=='__main__':
    main()

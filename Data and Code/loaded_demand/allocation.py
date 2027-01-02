import argparse
from concurrent.futures import ProcessPoolExecutor
from itertools import product
from pathlib import Path
import tempfile
from demands import (DATA,N,SPEEDS,FAMILIES,LABELS,LIMITS,policy,need,load,systems,
                     np,output,envelope,Band,TARGET)

CASE='n576_H8_T500'

def channels(job):
    path,om,y,p,settings=job
    out=[]
    for name,(k,d)in settings.items():
        bands=[Band(y,p,k,d,j)for j in range(3)]
        for fam in FAMILIES:
            cells,lo,hi=envelope(bands,TARGET,fam)
            for j,title in enumerate(LABELS):
                out.append(dict(setting=name,path=path,Omega=om,k_kNm=k,d_kNsm=d,
                                family=fam,quantity=title,low=lo[:,j].max(),high=hi[:,j].max(),
                                intervals=len(cells)))
    return out

def archived():
    rows=[]
    for f in FAMILIES:
        raw=load(DATA/'operating/results'/(f+'_peaks.csv'))
        for r in raw:
            if r['case']!=CASE or r['external']!='0' or r['command'] not in ('P','Q','retain'):continue
            rows.append(dict(setting=r['command'],path=r['path'],Omega=float(r['Omega']),
                             k_kNm=float(r['k_kNm']),d_kNsm=float(r['d_kNsm']),family=f,
                             quantity=r['quantity'],low=float(r['lower']),high=float(r['upper']),
                             intervals=int(r['intervals'])))
    need(len(rows)==72,'Nominal points')
    return rows

def compare(rows):
    contrasts=dict(retain=('retain','retain'),shared_P=('P','P'),shared_Q=('Q','Q'),
                   nominal_split=('P','Q'),common_centre_P=('PP','PP'),common_centre_Q=('QQ','QQ'),
                   stiffness_only_P=('PP','QP'),damping_only_P=('PP','PQ'),
                   stiffness_only_Q=('PQ','QQ'),damping_only_Q=('QP','QQ'),
                   split_centre=('PP','QQ'),swapped_centre=('QQ','PP'))
    out=[]
    for (name,choices),fam in product(contrasts.items(),FAMILIES):
        record=dict(rule=name,family=fam,P_setting=choices[0],Q_setting=choices[1])
        for label in LABELS:
            top=[]
            for i,path in enumerate('PQ'):
                choices_ij=[r for r in rows if r['setting']==choices[i] and r['path']==path and
                            r['family']==fam and r['quantity']==label]
                need(sorted(z['Omega']for z in choices_ij)==list(SPEEDS),'Speed domain')
                for key in ('k_kNm','d_kNsm'):
                    vals={r[key]for r in choices_ij}
                    need(len(vals)==1,'Same instruction')
                    record[path+'_'+key]=vals.pop()
                pair=np.array([max(r[key]for r in choices_ij)for key in ('low','high')])
                top.append(pair)
                record[label+'_'+path+'_lo'],record[label+'_'+path+'_hi']=pair
            delta=top[0]-top[1][::-1]
            record[label+'_margin_lo'],record[label+'_margin_hi']=delta
            record[label+'_path']='P' if delta[0]>0 else ('Q' if delta[1]<0 else 'open')
            record[label+'_lo'],record[label+'_hi']=np.maximum(*top)
        for a,b in [('lo','hi'),('hi','lo')]:
            record['input_N_'+a]=min(LIMITS[j]/record[q+'_'+b]for j,q in enumerate(LABELS))
        out.append(record)
    return out

def run(folder,file,jobs):
    c={key:row.mean(axis=0)for key,row in policy(file).items()}
    settings={i+j:(c[i][0],c[j][1])for i,j in product('PQ',repeat=2)}
    with tempfile.TemporaryDirectory()as work:
        _,z,_=systems(N,Path(work),576,500,(8,))
    tasks=[(a,w,z.system[i][w],z.sets[i],settings)for i,a in enumerate('PQ')for w in SPEEDS]
    rows=archived()
    with ProcessPoolExecutor(max_workers=jobs)as pool:
        for data in pool.map(channels,tasks):rows+=data
    folder.mkdir(parents=True,exist_ok=True)
    output(folder,'nominal_channels',rows)
    out=compare(rows)
    output(folder,'nominal_comparison',out)
    for r in out:
        print(r['rule'],r['family'],r['elastic_path'],r['stroke_path'],
              round(r['stroke_margin_lo'],7),round(r['stroke_margin_hi'],7))

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--commands',type=Path,default=DATA/'loaded_tuning'/'commands.csv')
    parser.add_argument('--jobs',type=int,default=4,choices=range(1,7))
    a=parser.parse_args()
    if a.output.resolve().is_relative_to(DATA):raise ValueError('Use a separate destination')
    run(a.output,a.commands,a.jobs)


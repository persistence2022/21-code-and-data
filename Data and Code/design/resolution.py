from pathlib import Path
import sys,re
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from port_basis import load,save,need
from collections import defaultdict
from itertools import product
def compare(current,reference):
    a={}
    for metric in ('elastic','stroke','switch','input'):
        delta=[1.e6*(float(current[metric+'_'+u])/float(reference[metric+'_'+v])-1)for u,v in (('lo','hi'),('hi','lo'))]
        a.update({metric+'_lo':delta[0],metric+'_hi':delta[1],metric+'_max':max(map(abs,delta))})
    return a
def run(folder,caps):
    group=defaultdict(dict)
    settings={(r['case'],r['command']):tuple(r[c]for c in ('tension_N','k_kNm','d_kNsm'))for r in load(folder/'sizing.csv')}
    for tag in ('sector','equal','local','combined','cap600','cap700','cap800','cap900','cap975'):
        for row in load((caps if tag.startswith('cap')else folder)/(tag+'_limits.csv')):
            n,h,_=map(int,re.findall(r'\d+',row['case']))
            key=(tag,row['external'],*settings[row['case'],row['command']])
            need((n,h)not in group[key],'Unique numerical setting')
            group[key][n,h]=row
    sampled=[]
    for (tag,b,t,k,d),cells in group.items():
        if len(cells)==1:continue
        need(len(cells)==9,'Mesh and order')
        for (n,h),r in cells.items():
            tests=[('mesh',768,h),('order',n,10),('combined',768,10)]
            for mode,nr,hr in tests:
                if (n,h)==(nr,hr):continue
                ref=cells[nr,hr]
                errs=compare(r,ref)
                sampled.append(dict(load=tag,external=b,pretension_N=t,k_kNm=k,d_kNsm=d,n=n,H=h,
                         case=r['case'],command=r['command'],reference_case=ref['case'],ref_command=ref['command'],
                         contrast=mode,n_ref=nr,H_ref=hr,**errs))
    need(len(sampled)==9*2*2*2*20,'Comparisons')
    save('resolution.csv',sampled)
    for mode in ('mesh','order','combined'):
        for tag in (None,'combined'):
            values=[x for x in sampled if x['contrast']==mode and (tag is None or x['load']==tag)]
            print(mode,tag,len(values),*[max(x[f+'_max']for x in values)for f in ('elastic','stroke','switch','input')])
if __name__=='__main__':run(*(Path(u).resolve()for u in sys.argv[1:]))
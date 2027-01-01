from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'operating'))
from joint import *
LABELS=['separate_coarse','separate_fine','separate_joint','separate_tight','common_tight','measured']
def command(cfg):
    r,digits=cfg
    m=geometry(int(r['n'])//48)
    i='PQ'.index(r['path'])
    kd=np.array([float(f"{float(r[h]):.{digits}f}") for h in ['k','d']])
    scope=dict(id=r['id'],scope=r['scope'],policy=r['policy'],decimals=digits)
    return study(m,i,kd,float(r['spring_radius']),float(r['bias']),float(r['mass_radius']),scope,
                 calibration=float(r['calibration']),tol=8.e-9)
def reserve(settings,thresholds):
    rows=[]
    by_id={s['pass_id']:s for s in thresholds}
    for key in LABELS:
        r=max((x for x in settings if x['id']==key),key=lambda x:float(x['excess_U']))
        high=float(r['excess_U'])
        accept=1.e6*(1000-high)/(2001000+high)
        need(high<1000 and accept>0,'Printed command above target')
        item=by_id.get(key)
        if item is not None:
            low=float(item['lower_excess'])
            reject=1.e6*(low-1000)/(2001000+low)
            need(low>1000 and reject>0,'Adjacent test')
        rows.append(dict(id=key,grid=r['n'],path=r['path'],upper_excess=high,
            gain_error_inclusive_ppm=accept,next_test=item['exclusion_id'] if item else '',
            next_excess_lower=low if item else '',gain_error_strict_ppm=reject if item else ''))
    return rows
def run(folder,small=False):
    entries=[p for p in load(folder/'joint.csv')if p['id']in LABELS]
    if small:entries=entries[:1]
    need(len(entries)==(1 if small else 20),'Commands')
    dst=[]
    with ProcessPoolExecutor(max_workers=jobs())as pool:
        for digits in [4,5,6,8]:
            blocks=list(pool.map(command,[(s,digits)for s in entries]))
            dst+=blocks
            unconfirmed={a[0]['id']for a,*_ in blocks if not a[0]['feasible']}
            print('Rounding',digits,len(entries),sorted(unconfirmed),flush=True)
            if not unconfirmed:break
            entries=[p for p in entries if p['id']in unconfirmed]
    for name,group in zip(('settings','channels','corners','segments'),zip(*dst),strict=True):
        save('precision_'+name+'.csv',list(itertools.chain.from_iterable(group)))
    need(not unconfirmed,'Printed command precision')
    if not small:save('precision_reserve.csv',reserve(load(D/'precision_settings.csv'),load(folder/'tradeoffs.csv')))
if __name__=='__main__':run(Path(sys.argv[1]).resolve(),'--small'in sys.argv)

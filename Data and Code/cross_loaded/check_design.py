import csv
import math
import sys
from pathlib import Path

data = Path(__file__).resolve().parents[1]
root = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else data

def read(file):
    with file.open(encoding='utf-8-sig', newline='') as h:
        return list(csv.DictReader(h))

def check(condition, detail):
    if not condition:
        raise ValueError(detail)

def values(rows, key):
    return [float(r[key]) for r in rows]

def validate():
    folder = root/'cross_loaded'/'results'
    unequal = root/'blade_errors'/'results'
    series = read(folder/'summary.csv')
    check(len(series) == 6, 'Design count')
    for family, safe, reject in [('sector',624.4,624.5), ('combined',374.6,374.8)]:
        group = [r for r in series if r['family']==family]
        check({x['case'] for x in group}=={'base','fixed','refit'}, 'Models')
        for r in group:
            check(float(r['guide_abs_kN'])>33.959 and float(r['overlap_ppm'])<0.014, 'Observation')
            check(all(float(r[n])>1000 for n in ('path_only','inertance_only','no_information')), 'Exclusion')
            check(float(r['policy_high'])<893.689 and float(r['stress50'])<993.7834, 'Policy')
            check(r['force_path']==r['stroke_path']=='P', 'Route')
            check(float(r['force_speed'])==1.27 and float(r['stroke_speed'])==0.75, 'Rotor speed')
            for key in ('lo','hi'):
                limit=min(18000/float(r['force_gain_'+key]),5000/float(r['travel_gain_'+key]))
                check(math.isclose(limit,float(r['fine_high' if key=='lo' else 'fine_low']),rel_tol=1e-10), 'Input units')
            check(float(r['probe_N'])==safe and float(r['force_N'])<18000 and float(r['travel_mm'])<5,'Admissible probe')
            check(float(r['witness_N'])==reject and float(r['witness_force_N'])>18000,'Exceeded probe')
        print(family,min(values(group,'fine_low')),min(values(group,'fine_high')))
    for model,n in [('base',694),('fixed',744),('refit',744)]:
        check(len(read(folder/model/'demand'/'local_partition.csv'))==n, 'Partition '+model)
        if model!='base':
            for key,count in [('projection',36),('responses',36)]:
                check(len(read(folder/model/'tip'/(key+'.csv')))>=count, key)
    tests = read(unequal/'cyclic.csv')
    for model in ('baseline','fixed','refit'):
        states = {int(r['index']):r for r in tests if r['mesh']==model and int(r['index'])<64}
        check(len(states)==64, 'Assignments')
        check({i for i,r in states.items() if float(r['force1_N'])>18000}=={1,2,3,11,17,18,19,25,26,27}, 'Violations')
        check([k for k in ('k1','k2','k3','d1','d2','d3') if states[0][k]!=states[2][k]]==['d2'], 'Perturbation')
    tower = read(unequal/'tower.csv')
    for h in ('8','10','12'):
        rigid = [r for r in tower if r['H']==h and r['moving_tower']=='0']
        check(len(rigid)==4 and max(values(rigid,'force_N'))-min(values(rigid,'force_N'))<1e-7, 'Tower')
    probes=read(unequal/'corners.csv')
    check(len(probes)==384 and 38.6472<max(values(probes,'separation_ppm'))<38.6474, 'Transfer operator')
    print('Joint transfer and blade error tests passed')

if __name__ == '__main__':
    validate()


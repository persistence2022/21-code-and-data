from pathlib import Path
from decimal import Decimal
import argparse
from local_envelope import load, save, envelope, require
DATA=Path(__file__).resolve().parents[1]
BASE=DATA/'numerical/balance_results/n576_H8_T500'

def summary(root):
    entries=[]
    for case in ('base','fixed','refit'):
        if case=='base':
            directory=root/'base'
            tip=DATA/'loaded_tuning'
            forces=DATA/'loaded_demand/results'
            geom=load(BASE/'observations.csv')
            delta=0.
            n,H=576,8
        else:
            directory=root/case
            tip=directory/'tip'
            forces=directory/'demand'
            geom=load(directory/'diagnostics.csv')
            delta=float(geom[0]['shift_m'])
            n,H=768,10
        overlap=1.e6*max(float(abs(a-b)/(a+b))for a,b in ((Decimal(geom[0][k]),Decimal(geom[1][k])) for k in ('beta','Cta','Caa')))
        require(load(tip/'commands.csv')==load(DATA/'loaded_tuning/commands.csv'),'Fixed control law')
        guide=min(abs(float(r['reaction_kN']))for r in load(tip/'observation.csv'))
        fine=envelope(forces,directory/'demand')
        coarse={r['family']:r for r in load(forces/'limits.csv') if r['path']=='both'}
        witnesses=load(forces/'witnesses.csv')
        ex={r['data']:float(r['lower_ppm'])for r in load(tip/'exclusions.csv')}
        pol,=load(tip/'policy.csv')
        low,up=[float(pol[k])for k in ('lower_at_policy','upper_ppm')]
        cert=1.e6*(1000.-up)/(2001000.+up)
        stress=(1.e6+up)*(1.e6+50)/(1.e6-50)-1.e6
        require(ex['both']<=low<=up and min(ex[k]for k in ('no_information','path_only','inertance_only'))>1000.,'Decision bounds')
        for r in fine:
            fam=r['family']
            c=coarse[fam]
            w=max((q for q in witnesses if q['family']==fam and q['quantity']=='elastic'),key=lambda x:float(x['amplitude']))
            v=624.5 if fam=='sector'else 374.8
            result=dict(case=case,family=fam,n=n,H=H,shift_m=delta,guide_abs_kN=guide,overlap_ppm=overlap,
                   no_information=ex['no_information'],path_only=ex['path_only'],inertance_only=ex['inertance_only'],
                   both_lower=ex['both'],policy_low=low,policy_high=up,margin_ppm=cert,stress50=stress,
                   coarse_low=c['input_N_lower'],coarse_high=c['input_N_upper'],
                   fine_low=r['input_N_lower'],fine_high=r['input_N_upper'],
                   force_gain_lo=r['elastic_lower'],force_gain_hi=r['elastic_upper'],
                   travel_gain_lo=r['stroke_lower'],travel_gain_hi=r['stroke_upper'],
                   force_N=r['force_ceiling_N'],travel_mm=r['travel_ceiling_mm'],witness_N=v,witness_force_N=v*float(w['amplitude']),
                   switch_lo=r['switch_MNm_lower'],switch_hi=r['switch_MNm_upper'],probe_N=r['probe_N'],tension_floor_N=r['tension_floor_N'],
                   force_path=r['elastic_path'],stroke_path=r['stroke_path'],force_speed=r['elastic_Omega'],stroke_speed=r['stroke_Omega'],
                   witness_carrier=w['omega'],witness_azimuth=w['azimuth'],
                   witness_share=max(float(w[f'blade{i}_re'])**2+float(w[f'blade{i}_im'])**2 for i in (1,2,3)))
            entries.append(result)
    save(root,'summary',entries)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('output',type=Path)
    r=p.parse_args().output.resolve()
    if r.is_relative_to(DATA):raise ValueError('Use external recalculation files')
    summary(r)


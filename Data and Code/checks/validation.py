from pathlib import Path
import argparse
import csv
import hashlib
import io
import json
import os
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
SOURCE=BASE/'numerical'
REFERENCE=BASE/'observations'

def require(test,why):
    if not test:raise ValueError(why)

def sha(file):
    with file.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def table(path):
    with path.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))

def emit(path,payload,save):
    if save and not path.exists():
        path.parent.mkdir(exist_ok=True,parents=True)
        with path.open('xb') as out:out.write(payload)
    require(path.read_bytes()==payload,'Reconstructed file '+path.name)

def record(path,head,rows,save):
    s=io.StringIO(newline='')
    w=csv.writer(s)
    w.writerow(head)
    w.writerows(rows)
    emit(path,s.getvalue().encode('utf-8-sig'),save)

def csv_records(path,items,save):
    head=list(items[0])
    require(all(list(row)==head for row in items),path.name)
    record(path,head,[r.values() for r in items],save)

def source_layout():
    rows=table(HERE/'layout.csv')
    require(len(rows)==len({r['path']for r in rows})==4480,'Incomplete input map')
    for entry in rows:
        rel=entry['path']
        parts=Path(rel).parts
        require(parts and not Path(rel).anchor and '..' not in parts and
                entry['tree'] in ('run','work','source'),'Invalid layout')
        if entry['tree']=='source':
            require(sha(SOURCE/rel)==entry['input_key'],'Changed source '+rel)
    return rows

def project(work):


    root=work/'control_tree'
    require(root.resolve()==root,'Projection cannot be a link')
    for row in source_layout():
        home={'source':SOURCE,'run':work/'run','work':work}[row['tree']]
        rel=row['path']
        src,dest=home/rel,root/rel
        require(src.resolve()==src and dest.resolve()==dest,'Link in projection')
        if not dest.exists():
            dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copyfile(src,dest)
        require(sha(src)==sha(dest),'Use a fresh work tree for changed evidence '+rel)
    return root

def timings(work,observations,labels,save):


    logs=sorted((work/'workflow_logs').glob('*/cross_grid.log'))
    require(logs,'Missing cross-grid timings')
    lines=logs[-1].read_text(encoding='utf-8-sig').splitlines()
    for name in labels:
        group=[line for line in lines if line.startswith('reference and primed scan times '+name+' ')]
        require(len(group)==4,'Expected four timing pairs for '+name)
        record(observations/'timing'/(name+'.csv'),'case grid scan reference_seconds primed_seconds'.split(),[row.split()[-5:] for row in group],save)

def control_cases(data,obs,workers):
    import cross_tolerance as ct
    import paired_readout as pr
    archive=obs/'scans'
    evidence=ct.audit(data)
    def case(label):
        casepath=archive/label
        if not (casepath/'run.json').exists():
            require(not casepath.exists(),'A partial case remains in '+str(casepath))
            subprocess.run([sys.executable,'-B','-u',str(HERE/'full_scan_check.py'),label,
                            '--work',str(archive)],check=True)
        ct.paired(data,evidence,archive,label)

    subprocess.run([sys.executable,'-B',str(HERE/'full_scan_check.py'),'unit'],check=True)
    case('pilot')
    pr.report(data,obs,('pilot',),archive=archive)
    with ThreadPoolExecutor(max_workers=min(workers,len(ct.FORMAL))) as pool:
        list(pool.map(case,ct.FORMAL))

def ramp_identity(obs,save):

    payload=subprocess.check_output([sys.executable,'-B',str(HERE/'guide_derivative.py'),'--json'])
    allrows=json.loads(payload)
    require([(key,len(rows)) for key,rows in allrows]==[('ramp_exact',25),('ramp_station',144),
             ('two_guides',32)],'Derivative evidence')
    for key,rows in allrows:
        csv_records(obs/'geometry'/(key+'.csv'),rows,save)

def guide_location(obs,save):
    payload=subprocess.check_output([sys.executable,'-B',str(HERE/'guide_placement.py'),'--json'])
    groups=json.loads(payload)
    require(groups[0][0]=='station_trace'and len(groups[0][1])>247,'Stationary trace')
    require([(key,len(rows)) for key,rows in groups[1:]]==[('guide_shooting',2),('shooting_points',40),
             ('station_enclosures',40),('beam_enclosures',2),('placement_pairs',153),('placement_counts',3)],
             'Guide placement')
    for key,rows in groups:
        csv_records(obs/'geometry'/(key+'.csv'),rows,save)

def force_stroke(data,obs,save):
    import device_order
    one,both,curve=device_order.calculate(data)
    joint=[r for r in both if r['matched_joint']]
    require(len(joint)==sum(x['separated']for x in joint)==5,'Joint command comparisons')
    require(all(v['increasing'] for v in both),'Monotonicity on the carrier band')
    require(all(v['stroke_P_over_Q']<1<v['force_P_over_Q'] for v in joint),'Carrier sign')
    given=[v for v in both if v['sector_P']!=v['sector_Q']]
    other=[v for v in both if v['sector_P']==v['sector_Q']]
    require(len(given)==12 and all(x['separated']for x in given),'Cross-channel comparison')
    require(len(other)==8 and all(x['force_P_minus_Q_peak_N_per_N']*
                      x['stroke_Q_minus_P_peak_um_per_N']<0 for x in other),'Same-channel comparison')
    for name,rows in [('harmonic_check',one),('stroke_force',both),('carrier_factor',curve)]:
        csv_records(obs/'device'/(name+'.csv'),rows,save)
    print('Elastic force and travel',len(one),sum(x['orders']for x in one),len(joint),len(other))

def scientific(data,obs,save):
    import chain_check, cross_tolerance as ct, paired_readout as pr, policy
    import joint_identity, dual_review, continuous_checks, conditional_fields
    import tower_report
    force_stroke(data,obs,save)
    import carrier_check
    carrier_check.run(data,obs,save,csv_records,emit)
    tower_report.analyse(obs/'tower',data)
    if data!=SOURCE:chain_check.verify(data)
    continuous_checks.verify(data)
    dual_review.verify(data)
    entries=conditional_fields.inspect()
    if data!=SOURCE:
        record(obs/'conditional.csv',['table','field_type','source_rows','cells','fields','rule'],entries,save)
    hdr=json.loads((HERE/'identity_headers.json').read_text('utf8'))
    for k,values in joint_identity.run().items():
        require(all(len(row)==len(hdr[k])for row in values),'Identities '+k)
        record(obs/('model_'+k+'.csv'),hdr[k],values,save)
    ct.verify(data,obs/'scans')

    pr.report(data,obs,('pilot',),archive=obs/'scans')
    moves,parts,costs=pr.report(data,obs,ct.FORMAL,write=save,archive=obs/'scans')
    counts=[sum(int(v[k])for v in costs if v['subset']=='all')
            for k in ['peaks','channels','unprimed_calls','primed_calls']]
    require(counts==[96,864,85088,26530],'Full peak comparisons')
    summary,decisions=policy.partition(data)
    four=policy.counters(moves,parts)
    for name,group in [('policy_breaks',summary),('policy_slice',decisions),('point_factors',four)]:
        csv_records(obs/(name+'.csv'),group,save)

    import claim_values
    claims=claim_values.calculate(data,obs)
    require(len(claims)==77,'Numerical claim ledger')
    csv_records(obs/'claim_values.csv',claims,save)
    import contrast_values
    extra=contrast_values.calculate(data)
    require(len(extra)==48 and {t['claim'] for t in extra}=={'C'+str(i) for i in range(21,28)},'Extended contrasts')
    csv_records(obs/'contrast_values.csv',extra,save)
    ramp_identity(obs,save)
    guide_location(obs,save)

def compare(obs):


    files=set(p.relative_to(REFERENCE) for p in REFERENCE.rglob('*.csv'))
    observed=set(p.relative_to(obs) for p in obs.rglob('*.csv') if 'work' not in p.relative_to(obs).parts and p.name!='conditional.csv')
    require(files==observed,'Control inventory differs')
    for f in sorted(files):
        if f.parent.name=='timing':
            def timing_rows(p):
                return [(r['case'],r['grid'],r['scan']) for r in table(p/f) if min(float(r['reference_seconds']),float(r['primed_seconds']))>0]
            require(len(timing_rows(REFERENCE))==4 and timing_rows(REFERENCE)==timing_rows(obs),'Timing pairs')
        elif f.name in ('cost.csv','peak_cost.csv'):
            ignore={'seconds','rescan_unprimed_elapsed_s','paired_unprimed_s','paired_primed_s'}
            def stable(p):return [{k:v for k,v in a.items() if k not in ignore} for a in table(p/f)]
            require(stable(REFERENCE)==stable(obs),'Control '+str(f))
        else:require(sha(REFERENCE/f)==sha(obs/f),'Control '+str(f))
    print('Independent result comparisons',len(files))

def main():
    ap=argparse.ArgumentParser(description='Build independent checks from the current run or audit the reference evidence.')
    ap.add_argument('mode',choices=['audit','build','compare'])
    ap.add_argument('--work',type=Path)
    ap.add_argument('--workers',type=int,default=1)
    a=ap.parse_args()
    save=a.mode=='build'
    require(not sys.flags.optimize and a.workers>=1,'Use enabled assertions and positive worker count')
    if a.mode=='audit':
        source_layout()
        data,obs=SOURCE,REFERENCE
    else:
        require(a.work,'Working directory')
        work=a.work.resolve(strict=True)
        require(not work.is_relative_to(BASE) and not BASE.is_relative_to(work),'Separate working directory')
        data,obs=project(work),work/'controls'
        require(obs.resolve()==obs,'Control directory link')
    os.environ.update(CABLE_ANALYSIS_TREE=str(data),CABLE_CONTROLS=str(obs))
    if a.mode!='audit':
        from cross_tolerance import LABELS
        timings(work,obs,LABELS,save)
        if save:control_cases(data,obs,a.workers)
    scientific(data,obs,save)
    if not save:
        import review_readings
        review_readings.verify(data,obs)
    if a.mode=='compare':compare(obs)
    if a.mode!='audit':
        from exchange_figure import render, check_source
        if save:
            render(obs,work/'figures'/'Figure_S64')
            subprocess.run([sys.executable,'-B',str(HERE/'station_figure.py'),str(work)],check=True)
            subprocess.run([sys.executable,'-B',str(HERE/'device_figure.py'),str(work)],check=True)
            from demand_figure import render as draw_device
            draw_device(work/'demand',work/'figures')
            from spectral_figure import render as draw_spectral
            draw_spectral(work/'spectral',work/'figures')
            from frequency_figure import render as draw_frequency
            draw_frequency(work/'carrier_readings',work/'figures')
            from channel_figure import render as draw_channels
            draw_channels(work/'switch_review',work/'figures')
        require((obs/'device/force_layout.json').is_file(),'Force and stroke drawing geometry')
        require((obs/'geometry/station_layout.json').is_file(),'Station drawing geometry')
        check_source(obs,work/'figures'/'Figure_S64')
        import figure_values
        figure_values.check(work/'figures',data,obs,work/'demand',work/'spectral',work/'carrier_readings',work/'switch_review')
    print('Completed',a.mode)

if __name__=='__main__':main()



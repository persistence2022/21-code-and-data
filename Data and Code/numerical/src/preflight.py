from pathlib import Path
import time,platform,os,sys,hashlib,csv,json
from importlib import metadata
import numpy as np
from cycle_check import BASE,independent_projection,cycle,direct

def digest(f):
    with f.open('rb') as src:return hashlib.file_digest(src,'sha256').hexdigest()
def write(folder,stem,header,rows):
    with (folder/(stem+'.csv')).open('w',encoding='utf8',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
def run(folder):
    folder=Path(folder)
    cfg=json.loads((BASE/'config'/'study.json').read_text(encoding='utf8'))
    np.random.seed(cfg['random_seed'])
    rows=[]
    for q in csv.DictReader((BASE/'config'/'inputs.csv').open(encoding='utf-8-sig')):
        f=BASE/'input'/q['file']; X=np.loadtxt(f,delimiter=',',skiprows=1,ndmin=2)
        assert X.shape==(int(q['rows']),int(q['columns']))
        assert np.isfinite(X).all() and digest(f)==q['sha256'],f.name
        if f.stem not in ('shapes','assembly10'):
            assert (np.diff(X[:,0])>0).all()
        if f.stem.startswith(('blade','tower')):
            assert np.all(X[:,1:3]>0)
        if f.stem=='candidates':
            assert (X[:,0]==np.arange(1,65)).all() and (X[:,1]>=0).all() and (X[:,2]>0).all()
            assert len(np.unique(X[:,1:],axis=0))==64
        rows.append([q['file'],*X.shape,np.isfinite(X).sum(),digest(f)])
    write(folder,'input_check',['file','rows','columns','finite_entries','sha256'],rows)


    model=cfg['model'];ref=cfg['reference']
    assert model['beta_in']==.047291655534648 and model['beta_out']==.009559727689317
    assert model['mi_kg']==82912.09757158830 and model['diameter_m']==.04
    assert model['E_Pa']==2.1e11 and model['cable_density']==7850
    assert [model[x] for x in ('M_T_kg','K_T_N_m','C_T_N_s_m')]==[403748,1839990,17238.2]
    assert ref['inertance_ratio']==[.95,1,1.07,1.14] and ref['speeds_rad_s']==[.75,1,1.27]
    assert ref['k_bounds_N_m']==[0,500000] and ref['d_bounds_N_s_m']==[80000,210000]
    assert ref['carrier_rad_s']==[5,9] and cfg['threads']==1
    a=independent_projection()
    write(folder,'python_projection',['M','K','S','G','H','C'],[a])
    print('QC',len(rows),'inputs. Python projection',a)
    import ports,gravity_beam,modal_check
    modal_check.unit_checks();ports.test();gravity_beam.test()
    p=a
    om=1.27;k=127740.;d=130492.;w=7.45;mi=model['mi_kg']*1.07
    f,g,x,y=direct(p,om,mi,k,d,w,8)
    num=cycle(p,om,mi,k,d,w,[0,1,-1][np.argmax(y)])
    print('Primary DOP853 cycle',num,'direct',f)
    assert abs(num[0]/f-1)<1e-6 and num[1]<1
    write(folder,'python_tests',['operator','sector','cross','time_gain','radius','condition','closure','tail','evaluations'],[[f,g,x,*num]])
if __name__=='__main__':run(sys.argv[1])

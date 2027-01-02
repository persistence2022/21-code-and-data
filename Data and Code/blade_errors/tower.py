from independent import (np, Path, argparse, tempfile, B, N, systems, cases, load, save,
    direct, params, change_order, metrics, norm)

def run(dest):
    cmd=load(B/'loaded_tuning/commands.csv')
    with tempfile.TemporaryDirectory()as folder:
        _,b,ratio=systems(N,Path(folder),576,500,(8,))
    c,=[x for x in cases() if x['probe']=='elastic_sector']
    p=b.sets[0]
    mi,k,d=params(c,cmd,p,ratio)
    r=[]
    for H in (8,10,12):
        for flag in (1,0):
            y=change_order(b.system[0][c['speed']],H)
            if not flag:
                y.full_P=y.full_P.copy()
                y.full_P[:,2]=0.
            phase=np.exp(1j*y.orders*c['azimuth'])
            for ix in (0,2,3,19):
                _,dk,dd=list(metrics())[ix]
                q,e=direct(y,p,mi,k*(1.+1.e-6*dk),d*(1.+1.e-6*dd),c['carrier'],2)
                f,t=abs(q[1:,0]@phase)
                r.append(dict(H=H,moving_tower=flag,index=ix,force_N=f*624.4,stroke_mm=t*.6244,
                            tip_umN=norm(q[0]),input_N=18000/f,residual=e))
    for h in (8,10,12):
        sub=[v['force_N'] for v in r if v['H']==h and not v['moving_tower']]
        if max(sub)-min(sub)>1.e-7:raise ArithmeticError('Decoupling')
    save(dest/'tower.csv',r)

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('destination',type=Path)
    dest=parser.parse_args().destination.resolve()
    if dest.is_relative_to(B) or not dest.is_dir():raise ValueError('Specify output of independent.py')
    run(dest)


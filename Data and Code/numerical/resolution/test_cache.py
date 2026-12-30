from model import *
import tempfile
import operator_store

def run(home,dest,small):
    rows=[]
    with tempfile.TemporaryDirectory(prefix='unit_')as temp:
        os.environ['P21_OPEN_OPERATORS']=temp
        root=Path(temp)
        for div,h in ([(2,3)] if small else [(2,3),(12,8)]):
            if div==2:
                b=bc.assemble_rotor(2)
                y=bc.Energy(b,1.27,4,h,bc.curvature(b,2))
            else:
                geom=locked(home,div)
                y=bc.Energy(geom.b,1.27,4,h,geom.paths[0]['base'])
            w=7.3271484375
            key=lambda f:operator_store.key(y,f,bc.beta,bc._direct)
            original=key(w)
            assert original!=key(np.nextafter(w,np.inf))
            old=y.full_P[1,1]
            y.full_P[1,1]=np.nextafter(old,np.inf)
            assert original!=key(w)
            y.full_P[1,1]=old
            assert original==key(w)
            t=tic();a=bc._direct(y,w);slow=tic()-t
            t=tic();b=bc.complete(y,w);cold=tic()-t
            for u,v in zip(a,b):assert np.array_equal(u,v)
            timing=[]
            for i in range(7):
                t=tic();again=bc.complete(y,w);timing.append(tic()-t)
                for u,v in zip(a,again):assert np.array_equal(u,v)
            if div==2:
                f=root/original[:2]/(original+'.npz')
                f.write_bytes(b'incomplete')
                for u,v in zip(a,bc.complete(y,w)):assert np.array_equal(u,v)
            rows.append(dict(div=div,H=h,identical=1,perturbed_keys_rejected=2,corruption_test=int(div==2),
                    direct_s=slow,store_s=cold,hit_median_s=np.median(timing),hit_min_s=min(timing),hit_max_s=max(timing)))
    save(dest,'cache',rows)
if __name__=='__main__':run(Path(sys.argv[1]),Path(sys.argv[2]),'--small'in sys.argv)


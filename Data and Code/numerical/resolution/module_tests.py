from model import *
import geometry_test,reference,decomposition,preload
if __name__=='__main__':
    rows=[]
    for name,test in [('two_segments',geometry_test.unit),('reference_lp',reference.test),
         ('complex_accounting',decomposition.unit),('length_hessian',preload.unit)]:
        test();rows.append(dict(module=name,passed=1))
    save(Path(sys.argv[1]),'identities',rows)


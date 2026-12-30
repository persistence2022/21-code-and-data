import sys
from pathlib import Path
from demand_scan import BASE, cached, digest
from spectral_run import equal_files
from spectral_angles import require
from frequency_run import dependencies
from frequency_finish import sign
from frequency_conditions import MESHES, STRAINS


def restore(w, folder, origin):
    require(not w.is_relative_to(BASE.parent) and not BASE.parent.is_relative_to(w), 'Work tree')
    if origin=='build':
        from validation import project
        data, source = project(w), w
    elif origin=='replay':
        data, source = BASE, BASE.parent
    else:
        raise ValueError('Task must be a build or workflow replay')
    require(folder in ('carrier','peak_position'), 'Intermediate target')
    if folder=='carrier':
        def identify():
            return dependencies(data,source)
        cache=w/'carrier_cache'
    else:
        def identify():
            return sign(data,source,w)
        cache=w/'position_cache'
    key=identify()
    require((w/folder).resolve()==w/folder and cache.resolve()==cache and
            not (w/'carrier_readings').exists(),'Use an unfinished carrier job')
    for n in MESHES:
        for t in STRAINS:
            name=f'case_{n}_{t}'
            r=cache/name
            require(r.is_dir() and r.resolve()==r and cached(r,digest([key,n,t])),
                    'Changed or absent checkpoint '+name)
            equal_files(r/'data',w/folder/name)
    equal_files(BASE.parent/folder,w/folder)
    require(identify()==key,'The data changed during the restart check')
    print('Restored',folder,'from verified results and six matching checkpoints',flush=True)


if __name__=='__main__':
    restore(Path(sys.argv[1]).resolve(strict=True), sys.argv[2], sys.argv[3])


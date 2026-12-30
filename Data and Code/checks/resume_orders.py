from pathlib import Path
import sys
from spectral_run import ARCHIVE, audit, equal_files, signature
from demand_scan import BASE, cached, digest
from spectral_angles import require


def verify(work, origin):
    root = work / 'spectral'
    cache = work / 'spectral_cache'
    require(root.is_dir() and root.resolve() == root and cache.is_dir() and cache.resolve() == cache,
            'Both completed spectral outputs and their checkpoints are required')
    require(not (work / 'common_orders').exists(), 'Signed-order results already exist')
    if origin == 'build':
        from validation import project
        data, source = project(work), work / 'demand'
    elif origin == 'replay':
        data, source = BASE, BASE.parent / 'demand'
    else:
        raise ValueError('Choose the numerical or supplied inputs')
    dependencies = signature(data, source)
    for t in (100, 500):
        tag = 'strain' + str(t)
        receipt = cache / tag
        require(receipt.resolve() == receipt and cached(receipt, digest([dependencies, t])),
                'Incompatible frequency search checkpoint ' + tag)
        equal_files(receipt / 'data', root / tag)
    equal_files(ARCHIVE, root)
    audit(root, source)
    require(dependencies == signature(data, source), 'Dependencies changed during the checks')
    print('Verified first study. Continuing with the unfinished resolution checks.', flush=True)


if __name__ == '__main__':
    verify(Path(sys.argv[1]).resolve(strict=True), sys.argv[2])


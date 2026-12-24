"""Expand the two compact certificates to NPZ for the original checker."""
import os
from pathlib import Path
import sys


if __name__ == '__main__':
    if len(sys.argv) != 2:
        raise SystemExit('usage: materialize.py NEW_DIRECTORY')
    base = Path(__file__).resolve().parent
    sys.path.insert(0,str(base))
    os.environ['OPENBLAS_NUM_THREADS'] = '1'
    import numpy as np
    from exact import upstream

    dst = Path(sys.argv[1])
    dst.mkdir()
    for label,t5 in [('zero',0),('negative',-1)]:
        with np.load(base/(label+'.npz'),allow_pickle=False) as f:
            data = {k:f[k] for k in sorted(f.files)}
        target = dst/(label+'.npz')
        upstream(data,t5,target)
        print(target.name,target.stat().st_size,'bytes')

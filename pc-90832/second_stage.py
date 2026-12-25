"""Fixed two-phase design. The pilot is never consulted for estimation of the complement."""
import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np
from scipy.linalg import eigh_tridiagonal

E_REF = -50.811570181906
BETA = 1 / (8.617333262e-5 * 200)
K = 58


def mult(d):
    return (1 if d['nu'] == d['nd'] else 2) * int(d['d4_mult'])


def seedcode(d):
    return d['nu'] * 10000 + d['nd'] * 100 + d['irrep'] * 10 + d['tf'] + 2


def design(data):
    # This routine depends on the pilot only. Fix the selected set, sample counts,
    # supplemental spin sectors and accuracy parameters before new draws.
    sectors = {}
    for part in ('survey', 'prod', 'highsz'):
        for path in sorted((data / ('p015_' + part)).glob('s_*.json')):
            sectors[path.name] = json.loads(path.read_bytes())
    if len(sectors) != 265:
        raise ValueError('incomplete pilot')
    weights = {}
    for name, d in sectors.items():
        w = []
        for ch in d['ftlm']:
            ev, v = eigh_tridiagonal(ch['al'], ch['be'])
            w.append(np.dot(v[0] ** 2, np.exp(-BETA * (ev - E_REF))))
        weights[name] = float(np.mean(w)) * d['dim_rem'] * mult(d)
    selected = sorted(weights, key=weights.get, reverse=True)[:K]
    for i in range(5):
        sectors[f's_9_6_{i}_0.json'] = dict(nu=9, nd=6, irrep=i, tf=0, evals=[],
                                           dim=11453376 * (2 if i == 4 else 1))
    return sectors, weights, selected


def ftlm_count(d):
    if d['nu'] == 9 and d['nd'] == 6:
        return 6
    lo = mult(d) * math.exp(-BETA * (min(d['ftlm_emin']) - E_REF))
    if lo >= 1e-5:
        return 12
    if lo >= 1e-7 or d['nu'] + d['nd'] == 15:
        return 8
    return 4


def tasks(data):
    sectors, weights, selected = design(data)
    for name, d in sectors.items():
        nu, nd, irr, tf = (d[k] for k in ('nu', 'nd', 'irrep', 'tf'))
        code = seedcode(d)
        if name not in selected:
            r = ftlm_count(d)
            yield ('fresh', name, d, ['--do_s2', '0', '--ftlm_m', '130', '--ftlm_r', str(r),
                                      '--seed', str(8100000000 + code)])
        if d['evals'] and d['evals'][-1] - E_REF > 0.150:
            yield ('buffer', name, d, ['--do_s2', '1', '--dyn_from', str(len(d['evals'])-1),
                                       '--de_gf', '0.19', '--dyn_steps', '180',
                                       '--seed', str(8200000000 + code)])
    # Accuracy strata set by pilot rank, not the observed equation-of-motion error.
    controls = ('s_10_10_1_p1.json', 's_11_11_1_p1.json', 's_11_11_4_p1.json',
                's_12_10_3_0.json', 's_10_10_2_m1.json')
    for name in selected:
        d = sectors[name]
        idx = selected.index(name)
        if idx < 6 or name in controls:
            eom = int(d['dim'] < 24000000)
            yield ('tight', name, d, ['--do_s2', '0', '--ltlm_r', '2', '--ltlm_m1', '180',
                                      '--ltlm_m2', '200', '--ltlm_kmax', '12',
                                      '--ltlm_wcut', '1e-4', '--ltlm_bin', '1e-4',
                                      '--ltlm_eom', str(eom), '--seed', str(5026000000+seedcode(d))])
        if name in controls or name in ('s_11_11_4_m1.json', 's_10_10_3_p1.json', 's_11_10_2_0.json'):
            yield ('control', name, d, ['--do_s2', '0', '--ltlm_r', '1', '--ltlm_m1', '120',
                                        '--ltlm_m2', '120', '--ltlm_kmax', '10',
                                        '--ltlm_wcut', '1e-3', '--ltlm_bin', '1e-3',
                                        '--ltlm_eom', '1', '--seed', str(5026000000+seedcode(d))])


def run_task(job, data, vec_dir, exe, params, env):
    part, name, d, args = job
    subdir = data / part
    subdir.mkdir(exist_ok=True)
    path = subdir / name
    if path.exists():
        return
    tmp = path.with_suffix('.pending')
    cmd = [str(exe), 'sector', '--params', str(params), '--out', str(tmp),
           '--nev', '0', '--e_ref', repr(E_REF), '--nu', str(d['nu']), '--nd', str(d['nd']),
           '--irr', str(d['irrep']), '--tf', str(d['tf'])] + args
    if d['evals']:
        cmd += ['--load_vecs', str(vec_dir / Path(name).with_suffix('.bin'))]
    subprocess.run(cmd, env=env, check=True)
    out = json.loads(tmp.read_bytes())
    if len(out['evals']) != len(d['evals']) or any(abs(x-y)>1e-9 for x,y in zip(out['evals'], d['evals'])):
        raise ValueError('locked space mismatch: ' + name)
    os.replace(tmp, path)

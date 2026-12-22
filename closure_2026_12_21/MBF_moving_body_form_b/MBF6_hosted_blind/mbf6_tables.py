"""MBF6: collect the run outputs into one table (mbf6_tables.out). Reads only this folder's .json files."""
import glob
import json
import numpy as np

YR = 3.15576e7
rows = []
for f in [x for x in sorted(glob.glob('mbf6_dyn_*.json')) + sorted(glob.glob('mbf6_mutate_*.json')) if not x.endswith('_partial.json')]:
    d = json.load(open(f))
    H = d['history']
    nl = len(d['radii'])
    fe = np.array([h['fE'][:nl] for h in H])
    ts = np.array([h['t'] for h in H])
    maxdev = float(np.abs(fe - 1).max())
    # time when fE first drops below 0.5 at each graded radius
    thalf = []
    for k in range(nl):
        i = np.nonzero(fe[:, k] < 0.5)[0]
        thalf.append(float(ts[i[0]] * d['T_s'] / YR) if i.size else None)
    rs = d['r_s_code']
    rs_phys = None
    if rs is not None:
        rs_phys = rs * d['rM_m'] / (1.495978707e14 if d['body'] == 'WB' else 3.0856775814913673e16)
    rows.append(dict(file=f, body=d['body'], foot=d['footing'], mode=d['mode'], reading=d['reading'],
                     start=d['start'], jitter=d['jitter'], t_end_yr=d['t_end'] * d['T_s'] / YR,
                     names=d['radii_names'], fE=d['fE_final'], fI=d['fI_final'], max_dev_fE=maxdev,
                     r_s=rs_phys, r_s_unit='kAU' if d['body'] == 'WB' else 'pc',
                     t_half_yr=thalf, t90_yr=d['t90_yr'], A_final=d['A_final'] / d['x_e'] if d['x_e'] else 0,
                     max_x=d['max_x'], q_abs=d.get('q_absorbed_into_core'), flagged=d['flagged_cells_total']))
lines = []
for r in rows:
    fe = ' '.join(f"{n}:{a:.4f}" for n, a in zip(r['names'], r['fE']))
    fi = ' '.join(f"{n}:{a:.4f}" for n, a in zip(r['names'], r['fI']))
    th = ' '.join(f"{n}:{(a / 1e3 if a else float('nan')):.1f}kyr" for n, a in zip(r['names'], r['t_half_yr']))
    t9 = ' '.join(f"{n}:{a / 1e3:.1f}kyr" for n, a in zip(r['names'], r['t90_yr']))
    rs = f"{r['r_s']:.3f} {r['r_s_unit']}" if r['r_s'] is not None else 'none (f_EFE >= 0.5 on 0.1-30 r_M)'
    lines.append(f"{r['file']}\n   span {r['t_end_yr'] / 1e3:.0f} kyr | f_EFE {fe} | f_iso {fi} | max|f_EFE-1| over run {r['max_dev_fE']:.2e}\n"
                 f"   r_s {rs} | t(f_EFE<0.5) {th} | t90 {t9} | A/g_ext end {r['A_final']:.3f} | max x {r['max_x']:.1f} | "
                 f"absorbed {r['q_abs']} | SS cells merged {r['flagged']}")
txt = "\n".join(lines)
print(txt)
open('mbf6_tables.out', 'w').write(txt + "\n")
json.dump(rows, open('mbf6_tables.json', 'w'), indent=1)

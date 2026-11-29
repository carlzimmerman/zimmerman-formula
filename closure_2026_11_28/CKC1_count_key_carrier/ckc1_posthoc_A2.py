"""CKC1 amendment A2 (POST HOC, reported only): the A3 pressure line read through SLR1 H8 instead of SHK1's T2.
Hot-supported charge inside R_k counted as extra mass on the exact field (FORMAL_MECHANISM Prop. 2 reading):
phi * C_law(R_k) <= f_H8 = 0.33 (canonical) / 0.19 (alt) M_b. Gamma_max = phi (v_f^2/2) / e_res, r_min = 1 + 2/Gamma_max.
Run: OMP_NUM_THREADS=1 nice -n 19 python3 -I -B ckc1_posthoc_A2.py -> ckc1_posthoc_A2.out / .json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import json
from pathlib import Path
HERE = Path(__file__).resolve().parent
u1 = json.loads((HERE / 'ckc1.json').read_text())['U1']
fH8 = {'canonical': 0.33, 'alt': 0.19}
res, lines = {}, []
for f in fH8:
    Cs = [v['C_law'] for k, v in u1.items() if k.startswith(f)]
    for er in [0.39, 0.56]:
        phis = [fH8[f] / C for C in Cs]
        rmins = [1 + 2 / (p * 0.5 / er) for p in phis]
        res[f'{f}|{er}'] = dict(C_law_range=[min(Cs), max(Cs)], phi_range=[min(phis), max(phis)], r_min_range=[min(rmins), max(rmins)])
        lines.append(f'{f} e_res {er}: C_law {min(Cs):.2f}-{max(Cs):.2f} M_b, phi_max {min(phis):.4f}-{max(phis):.4f}, r_min {min(rmins):.0f}-{max(rmins):.0f}')
(HERE / 'ckc1_posthoc_A2.out').write_text('\n'.join(lines) + '\n')
(HERE / 'ckc1_posthoc_A2.json').write_text(json.dumps(res, indent=1))
print('\n'.join(lines))

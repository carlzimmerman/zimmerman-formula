"""SDA1, added check, not in the frozen rules: the bowl of an M33-like disc in the set-up of Banik et al. 2020 (arXiv:2011.12293, Sec. 4.4: 6.5e9 Msun, 0.07 a0 along the spin axis, a0 1.2e-10; their QUMOND simulation gives about -0.15 kpc at 10 kpc, their hand formula -0.061). Rings of one exponential disc; theirs has stars 4.7e9 Msun with 1.78 kpc and gas 1.8e9 with 4 kpc, so the scale length is bracketed. Settled discs. python3 -B sda1_m33.py -> .out"""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sda1_ring import r15
import numpy as np, warnings; warnings.filterwarnings("ignore", message=".*matmul.*"); sd = r15.sd; O = open(os.path.join(HERE, "sda1_m33.out"), "w")
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
GM = 6.6743e-11 * 1.98892e30 * 6.5e9; KPC = 3.0856775814913673e19; A = 1.2e-10; eN = 4.6e-3; M = r15.Mesh()
for Rd in (1.78, 2.4, 3.0, 4.0):
    q = GM / (A * (Rd * KPC) ** 2); x = np.array([0.0, 10 / Rd]); b = sd.basis(x)
    SN, SL, E = sd.system(q, eN); S = SN + SL; S = 0.5 * (S + S.T); S -= np.diag(S.sum(1)); m = np.array([(sd.fields(0 * sd.R, q, 0.0, False)[0] * bb * sd.dV).sum() for bb in sd.BR]); z = np.linalg.pinv(S, rcond=1e-9) @ (E - m * E.sum()); hQ = float((b.T @ z)[1] - (b.T @ z)[0]) * Rd
    d = r15.rings(M, q, 0.2); zA = r15.B_of(d, True)[1] * 0.07; hA = float((b.T @ zA)[1] - (b.T @ zA)[0]) * Rd
    P(f"scale length {Rd:.2f} kpc, q {q:.2f}: height at 10 kpc over the centre, QUMOND form {hQ:+.3f} kpc (whole outside pull {E.sum()+eN:.4f} a0), AQUAL {hA:+.3f} kpc")
P("Published, QUMOND simulation: about -0.15 kpc. Minus: away from the outside pull.")

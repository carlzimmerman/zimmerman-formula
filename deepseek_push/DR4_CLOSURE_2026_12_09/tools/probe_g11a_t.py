import importlib.util, math
import numpy as np
from scipy.integrate import quad

spec = importlib.util.spec_from_file_location('E', 'closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout_eval.py')
E = importlib.util.module_from_spec(spec); spec.loader.exec_module(E)
L = np.load('closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz')
FOOTL = list(L['foots']); VARS = list(L['variants']); LMG = L['LMG']; ZG = L['ZG']
G = 6.67430e-11; MS = 1.98892e30; MPC = 3.0856775814913673e22; PC = 3.0856775814913673e16

def esd(f, lg, lam, Rs=(0.561, 0.762, 1.037), z=0.3):
    zi = int(np.argmin(abs(ZG - z))); i = int(np.argmin(abs(LMG - lg)))
    fi = FOOTL.index(f); vi = VARS.index('c')
    p = {k: float(L[k][fi, vi, i, zi]) for k in E.KEYS}
    p['t'] = p['t'] * lam
    Mb = 10**lg * MS; rM = p['rM']
    def dMdr(r):
        h = 1e-6 * r
        return Mb * (float(E.M3(p, (r+h)/rM)) - float(E.M3(p, (r-h)/rM))) / (2*h)
    Mc_tot = Mb * float(E.M3(p, 2*p['xta']))
    brk = [p['xset']*rM, p['xta']*rM]
    out = []
    for Rm in Rs:
        R = Rm * MPC
        def Mcyl(R):
            pts = [b for b in brk if b > R]; lo = R; s = 0.0
            for hi in pts + [1.0001*p['xta']*rM]:
                if hi > lo:
                    s += quad(lambda r: dMdr(r)*math.sqrt(max(0.0, 1-(R/r)**2)), lo, hi, limit=400)[0]
                lo = hi
            return Mb + Mc_tot - s
        h = 1e-3*R
        Sig = (Mcyl(R+h)-Mcyl(R-h))/(2*h)/(2*math.pi*R)
        out.append((Mcyl(R)/(math.pi*R*R) - Sig)*PC**2/MS)
    return np.array(out)

for lg in (10.0, 10.5, 11.0):
    base = esd('canonical', lg, 1.0)
    print(f'lg {lg} lambda 1: {base[0]:.4f} {base[1]:.4f} {base[2]:.4f}')
    for lam in (1.1, 1.25, 1.5, 2.0, 3.0):
        v = esd('canonical', lg, lam)
        print(f'  lam {lam}: ratio {v/base}  dex {np.log10(v/base)}')
    print()

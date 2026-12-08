"""TWA1 addendum A1 (information, no word): the key-variation (S') quadrupole at the Sun for TSS1's smooth screen
S = 1/(1 + (K/T*)^n), K = 2GM/r^3 + T_host, at SGS1 A1's joined-line points (n = 1) and at canonical T* 1e-25 (n = 1/2).
Same integral as d3 (D):
  T_zz(0) = (1/4pi)(1/2) Int S'(K) [Int (36 sin^2 th - 24) W_Q(|g|) 2pi sin th dth] r^-3 dr,
with g = the Sun's Newtonian pull plus the Milky Way's uniform Newtonian field (2.32e-10 inverted by the law).
Q2 = 1.5 |T_zz| (CW1's convention: Q2 = 3 C2, T_zz = 2 C2), so this corrects d3 (D)'s printed ratios, which compared
|T_zz| with Hees's Q2 line; the corrected d3 numbers are printed too. Adopts nothing. kappa = 1/2 and 5.41 FITTED.
Writes twa1_a1_smooth_shell.out / .json.
"""
import os, sys, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import twa1_geom as TG
HERE = os.path.dirname(os.path.abspath(__file__))
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)
G, MS = 6.6743e-11, 1.98892e30
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
HEES, PARK, T_HOST, GCAS = 9.0e-27, 5.2e-27, 9.078628914060305e-30, 2.32e-10
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
thg = np.linspace(0, np.pi, 1441); cf = 36 * np.sin(thg)**2 - 24
_tr = np.trapezoid if hasattr(np, 'trapezoid') else np.trapz

def wq_table(a0):
    # W_Q(g)/a0^2 = Int_0^{y} 2 y' (nu(y') - 1) dy', tabulated on a log grid of y = g/a0
    ys = np.logspace(-6, 8, 6001)
    integ = 2 * ys * (nu(ys) - 1)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(ys))])
    cum += 2 * (np.sqrt(ys[0]) * ys[0] ** 0.5) * 0  # below 1e-6: 2 y^(1/2) y dy, negligible
    return lambda g: a0**2 * np.interp(np.log(g / a0), np.log(ys), cum)

def tzz(f, T, Sp_fn, rlo, rhi, nr):
    a0 = A0[f]; W = wq_table(a0); geN = GCAS**2 / (a0 + GCAS)
    rg = np.geomspace(rlo, rhi, nr); vals = []
    for rv in rg:
        gs = G * MS / rv**2
        gm = np.sqrt(gs**2 + geN**2 - 2 * gs * geN * np.cos(thg))
        ang = _tr(cf * W(gm) * 2 * np.pi * np.sin(thg), thg)
        vals.append(Sp_fn(2 * G * MS / rv**3) * ang / rv**3)
    return (1 / (4 * np.pi)) * 0.5 * _tr(np.array(vals), rg)

def Sp_smooth(T, n, host=True):
    def f(K):
        x = (K + (T_HOST if host else 0.0)) / T
        return -n * x**(n - 1) / T / (1 + x**n)**2
    return f
def Sp_step(T, eps=0.1):
    def f(K):
        u = (K - T) / (eps * T); h = 1e-6
        return (TG.s_num(u + h) - TG.s_num(u - h)) / (2 * h) / (eps * T)
    return f

res = {}
# control: d3 (D)'s step value at canonical 3.65e-26 (T_zz -1.567e-27)
T = 3.65e-26; rs = (2 * G * MS / T) ** (1 / 3)
c = tzz('canonical', T, Sp_step(T), (2 * G * MS / (1.1 * T)) ** (1 / 3), rs, 801)
P(f"control: eps-step, canonical 3.65e-26: T_zz {c:+.3e} (d3 (D) printed -1.567e-27)")
res['control_step_Tzz'] = c
P("correction to d3 (D) / RESULT.md: Q2 = 1.5 |T_zz|, so the step's shell term is 1.5x the printed ratios:")
d3 = json.load(open(os.path.join(HERE, 'twa1_d3_static.json')))['D_shell_quadrupole_info']
res['d3_corrected'] = {}
for f, rows in d3.items():
    for r in rows:
        q = 1.5 * abs(r['Tzz_shell'])
        res['d3_corrected'].setdefault(f, []).append(dict(Tstar=r['Tstar'], Q2=q, hees=q / HEES, park=q / PARK))
        P(f"   [{f}] T* {r['Tstar']:.3e}: Q2 {q:.3e} = {q/HEES:.3f} x Hees = {q/PARK:.3f} x Park")
# the smooth screen
PTS = [('canonical', 1, 3.65e-26, 0.293), ('canonical', 1, 4.22e-26, 0.333), ('alt', 1, 2.98e-26, 0.283),
       ('alt', 1, 3.16e-26, 0.299), ('canonical', 0.5, 1.0e-25, 1.45)]
res['smooth'] = []
for f, n, T, tpl_park in PTS:
    rs = (2 * G * MS / T) ** (1 / 3)
    t1 = tzz(f, T, Sp_smooth(T, n), rs / 300, rs * 300, 2401)
    t2 = tzz(f, T, Sp_smooth(T, n), rs / 1000, rs * 1000, 4001)       # range / resolution check
    q = 1.5 * abs(t1); tpl = tpl_park * PARK
    row = dict(footing=f, n=n, Tstar=T, Tzz=t1, Tzz_wide=t2, conv_rel=abs(t2 - t1) / abs(t1), Q2_shell=q,
               shell_park=q / PARK, shell_hees=q / HEES, template_park=tpl_park,
               total_aligned_park=(tpl + q) / PARK, total_aligned_hees=(tpl + q) / HEES,
               total_opposed_park=abs(tpl - q) / PARK)
    res['smooth'].append(row)
    P(f"[{f}] n {n} T* {T:.3g}: key-variation Q2 {q:.3e} = {q/PARK:.3f} x Park ({q/HEES:.3f} x Hees) [range check rel {row['conv_rel']:.1e}]; "
      f"template {tpl_park:.3f} x Park -> total {row['total_aligned_park']:.3f} x Park / {row['total_aligned_hees']:.3f} x Hees if aligned, "
      f"{row['total_opposed_park']:.3f} x Park if opposed")
P("sign: the template's Q2 sign is not stored by SGS1/TSS1 (|Q2| only), so both the aligned (upper) and opposed totals are printed.")
json.dump(res, open(os.path.join(HERE, 'twa1_a1_smooth_shell.json'), 'w'), indent=1)
open(os.path.join(HERE, 'twa1_a1_smooth_shell.out'), 'w').write("\n".join(out) + "\n")

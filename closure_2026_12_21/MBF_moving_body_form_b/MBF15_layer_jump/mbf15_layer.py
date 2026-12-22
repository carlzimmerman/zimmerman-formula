"""MBF15: check of the layer claim (FROZEN_CRITERIA_LAYER_CLAIM_ADDENDUM.md, steps 1 to 6).
mu_K = 0, mu(x) = x/(1+x); F(E) = a0 E/(a0+|E|) (hold flux), G(E) = E|E|/(a0+|E|); a = -grad phi + grad Xi.
Inputs: x_e per system and footing from MBF5_hosted_numerics/mbf5_systems.json. No grid solve.
MBF15_MUTATE=1: the charge feels -grad phi only (drop +grad Xi); the step-1 check must then fail.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, math
import numpy as np
import sympy as sp
trapz = getattr(np, 'trapezoid', None) or np.trapz

MUT = os.environ.get('MBF15_MUTATE') == '1'
HERE = os.path.dirname(os.path.abspath(__file__))
checks = []
def check(name, ok, info=''):
    checks.append((name, bool(ok)))
    print(f"CHECK {name}: {'PASS' if ok else 'FAIL'} {info}")

# ---------- step 1: jump identity (E > 0 branch and E < 0 branch, symbolic) ----------
a0, s = sp.symbols('a0 s', positive=True)
Ein, Eout, pin, pout = sp.symbols('E_in E_out p_in p_out', real=True)
def Fs(E, sgn): return a0*E/(a0 + sgn*E)
def Gs(E, sgn): return E*(sgn*E)/(a0 + sgn*E)
for si in (1, -1):
    for so in (1, -1):
        accel = (lambda p, E: -p) if MUT else (lambda p, E: -p + E)
        # impose Poisson jump p_out = p_in + s and hold jump F(E_out) = F(E_in) + s
        sub = {pout: pin + (Fs(Eout, so) - Fs(Ein, si))}
        jump = sp.simplify((accel(pout, Eout) - accel(pin, Ein)).subs(sub) - (Gs(Eout, so) - Gs(Ein, si)))
        check(f"step1 jump identity, sign(E_in)={si:+d} sign(E_out)={so:+d}", jump == 0, f"residual {jump}")
E = sp.symbols('E', positive=True)
check("split E = F + G (E>0)", sp.simplify(Fs(E,1)+Gs(E,1)-E) == 0)
dF = sp.simplify(sp.diff(Fs(E,1), E)); dG = sp.simplify(sp.diff(Gs(E,1), E))
print("dF/dE =", dF, "   dG/dE =", dG)
check("F strictly increasing (E>0; odd)", sp.simplify(dF - a0**2/(a0+E)**2) == 0)
check("G strictly increasing (E>0; odd, slope 0 only at E=0)", sp.simplify(dG - E*(E+2*a0)/(a0+E)**2) == 0)

# ---------- step 2, any shape: tangential field Et continuous, normal flux F_n = mu-complement times E_n ----------
En, Et = sp.symbols('E_n E_t', real=True)
rr = sp.sqrt(En**2 + Et**2)
Fn = a0*En/(a0 + rr); Gn_ = En*rr/(a0 + rr)
dFn = sp.simplify(sp.diff(Fn, En)); dGn = sp.simplify(sp.diff(Gn_, En))
# both derivatives have the sign of a positive expression: check numerically on a grid (a0 = 1)
fF = sp.lambdify((En, Et), dFn.subs(a0, 1)); fG = sp.lambdify((En, Et), dGn.subs(a0, 1))
grid = np.linspace(-20, 20, 801)
EE, TT = np.meshgrid(grid, grid[grid != 0])
check("step2 general shape: dF_n/dE_n > 0 at fixed E_t != 0", np.all(fF(EE, TT) > 0))
check("step2 general shape: dG_n/dE_n > 0 at fixed E_t != 0", np.all(fG(EE, TT) > 0))
print("dF_n/dE_n =", dFn, "\ndG_n/dE_n =", dGn)

# ---------- MBF4's layer: interior uniform field and the needed sigma ----------
r, th, R, g, mue, s0, A = sp.symbols('r theta R g mu_e sigma0 A', positive=True)
Gn = sp.symbols('G_N', positive=True)
phi_in = -sp.Rational(4,3)*sp.pi*Gn*s0*r*sp.cos(th)
phi_out = -sp.Rational(4,3)*sp.pi*Gn*s0*R**3*sp.cos(th)/r**2
lap = lambda f: sp.simplify(sp.diff(r**2*sp.diff(f, r), r)/r**2 + sp.diff(sp.sin(th)*sp.diff(f, th), th)/(r**2*sp.sin(th)))
check("layer potential harmonic inside and outside", lap(phi_in) == 0 and lap(phi_out) == 0)
check("phi continuous at R", sp.simplify((phi_in - phi_out).subs(r, R)) == 0)
djump = sp.simplify((sp.diff(phi_out, r) - sp.diff(phi_in, r)).subs(r, R))
check("[d_r phi] = 4 pi G sigma0 cos(theta)", sp.simplify(djump - 4*sp.pi*Gn*s0*sp.cos(th)) == 0)
# z toward the host; host: grad phi = -g z; layer interior: grad phi_z = -(4/3) pi G sigma0; A = mu_e g z
gradXi_uniform = -g - sp.Rational(4,3)*sp.pi*Gn*s0 + mue*g
s0_needed = sp.solve(gradXi_uniform, s0)[0]
check("sigma0 needed = -3 (1 - mu_e) g / (4 pi G)", sp.simplify(s0_needed + 3*(1-mue)*g/(4*sp.pi*Gn)) == 0, f"{s0_needed}")

# ---------- numerics per system ----------
d = json.load(open(os.path.join(HERE, '..', 'MBF5_hosted_numerics', 'mbf5_systems.json')))['systems']
rows = []
for key in ['WB|canonical', 'WB|alt', 'Pal4|canonical', 'Pal4|alt', 'Pal3|canonical', 'Pal3|alt', 'Draco|canonical', 'Draco|alt']:
    v = d[key]
    xes = v['xe_list'] if 'xe_list' in v else [v['xe']]
    for xe in xes:
        rows.append((key, xe))

def Finv(f):  # a0 = 1 units
    return f/(1 - abs(f))
def Gf(Ev): return Ev*abs(Ev)/(1 + abs(Ev))
def Ff(Ev): return Ev/(1 + abs(Ev))

print("\nstep 6 and the jump size, a0 = 1 units; c = cos(theta) toward the host; layer at R = r_t,law (x_i = x_e)")
print("system|footing  x_e   far-side share  host-side share  total unsourceable  parent symmetric form | [a_n]/g at c = -1, -0.5, 0, +0.5, +1 (nan = not sourceable; the jump diverges toward the bound)")
res = []
for key, xe in rows:
    far = max(0.0, 1 - 1/(3*xe))/2
    host = max(0.0, 1 - (1 + 2*xe)/(3*xe))/2
    sym = max(0.0, 1 - 1/(3*xe))     # parent's |cos| > 1/(3 x_e) on both sides
    cs = np.linspace(-1, 1, 20001)
    Fin = Ff(xe)
    Fout = xe*(1 - 3*cs)/(1 + xe)
    ok = np.abs(Fout) < 1
    # brute-force share check
    share_num = 1 - ok.mean()
    jumps = np.full_like(cs, np.nan)
    Eo = np.array([Finv(f) for f in Fout[ok]])
    jumps[ok] = (Gf(Eo) - Gf(xe))/xe          # in units of g = x_e a0
    cpts = [-1.0, -0.5, 0.0, 0.5, 1.0]
    jpts = []
    for c in cpts:
        fo = xe*(1 - 3*c)/(1 + xe)
        jpts.append(float('nan') if abs(fo) >= 1 else (Gf(Finv(fo)) - Gf(xe))/xe)
    check(f"{key} x_e={xe:.4f} share brute force = analytic", abs(share_num - (far + host)) < 2e-4, f"{share_num:.4f} vs {far+host:.4f}")
    # sign rule: sign of jump = sign of sigma = sign(-cos)
    sg = np.sign(jumps[ok]) == np.sign(-cs[ok]) 
    sg = sg | (np.abs(cs[ok]) < 1e-9)
    check(f"{key} x_e={xe:.4f} sign([a_n]) = sign(sigma) on sourceable surface", sg.all())
    print(f"{key:16s} {xe:.4f}  {far:.3f}  {host:.3f}  {far+host:.3f}  {sym:.3f} | " + "  ".join(f"{j:+.3f}" for j in jpts))
    res.append(dict(system=key, x_e=xe, far_share=far, host_share=host, total_unsourceable=far+host,
                    parent_symmetric_share=sym, jump_over_g_at_c=dict(zip([str(c) for c in cpts], [None if math.isnan(j) else j for j in jpts])),
                    word='SOURCING-BOUND-BITES' if far + host > 0 else 'SOURCING-BOUND-CLEAR'))

# ---------- step 4: thickness-resolved layer, 1-D profile ----------
print("\nstep 4: thick one-signed layer (sin^2 profile), mass-weighted acceleration as a fraction of the way from a_in to a_out")
for key, xe in [('Pal4|canonical', d['Pal4|canonical']['xe']), ('WB|canonical', d['WB|canonical']['xe_list'][0])]:
    for c in (-1.0, -0.5, 0.5, 1.0):
        Fin = Ff(xe); Fout = xe*(1 - 3*c)/(1 + xe)
        if abs(Fout) >= 1:
            print(f"  {key} c={c:+.1f}: not sourceable"); continue
        u = np.linspace(0, 1, 4001)
        prof = np.sin(np.pi*u)**2; cum = np.concatenate([[0], np.cumsum((prof[1:]+prof[:-1])/2*np.diff(u))]); cum /= cum[-1]
        Fs_ = Fin + (Fout - Fin)*cum
        Es_ = np.array([Finv(f) for f in Fs_])
        a_ = (-(Fs_ - Fin) + (Es_ - xe)) if MUT is False else (-(Fs_ - Fin))   # a - a_in, using d_n phi - F = const
        w = prof/trapz(prof, u)
        mean = trapz(w*a_, u)
        frac = mean/a_[-1]
        mono = np.all(np.diff(a_)*np.sign(a_[-1]) >= -1e-15)
        check(f"step4 {key} c={c:+.1f}: interior strictly between, monotone", (0 < frac < 1) and mono, f"fraction {frac:.3f}")
        print(f"  {key} c={c:+.1f}: [a_n]/g = {a_[-1]/xe:+.3f}, mass-weighted fraction {frac:.3f}")

# ---------- step 5: gap, deep limit, l = 0..3 modes ----------
Rr, Aa, C0 = sp.symbols('R A C0', positive=True)
ok5 = True
for l in range(0, 4):
    al, bl = sp.symbols('al bl')
    u = al*r**l + bl*r**(-l-1)
    target_v = (Aa*Rr if l == 1 else (C0 if l == 0 else 0))
    target_d = (Aa if l == 1 else 0)
    sol = sp.solve([u.subs(r, Rr) - target_v, sp.diff(u, r).subs(r, Rr) - target_d], [al, bl], dict=True)[0]
    exp_al = (Aa if l == 1 else (C0 if l == 0 else 0))
    ok5 &= sp.simplify(sol[bl]) == 0 and sp.simplify(sol[al] - exp_al) == 0
check("step5 deep-limit gap: Cauchy data A.x + C fix Xi - phi = A.x + C (modes l = 0..3)", ok5)

out = dict(mutate=MUT, checks_pass=all(c for _, c in checks), n_checks=len(checks), n_fail=sum(1 for _, c in checks if not c), systems=res)
json.dump(out, open(os.path.join(HERE, 'mbf15_layer_MUTATE.json' if MUT else 'mbf15_layer.json'), 'w'), indent=1)
print(f"\n{len(checks)} checks, {out['n_fail']} FAIL")

"""DBI1 sympy check: the record DBI formulas used in DBI1.lean, re-derived from K.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.
K(Q) = (2 mu^2/lam)(1 - sqrt(1 - lam (Q-1)^2)) (CODEX mixed_clock eq.; KR1). n = K'(Q), c_ad^2 = K'/(Q K'') (c = 1).
Checks: (1) Q = 1 + eps s(w), w = sqrt(lam) n/(2 mu^2), eps = lam^(-1/2); (2) c_ad^2 = eps w/[(1+w^2)^(3/2)(1+eps s)];
(3) held clock: dh/dn = c_ad^2/n equals d ln Q/dn, so h = ln(Q/Q_e); (4) eps -> 0: c_ad^2/eps -> w/(1+w^2)^(3/2)
(DeepSeek B2 form, q_max = eps) and depth/eps -> s(w_F) - s(w_e)."""
import sympy as sp
q, mu, lam, w, eps, we, wF = sp.symbols('q mu lam w eps w_e w_F', positive=True)
Q = 1 + q
K = 2 * mu**2 / lam * (1 - sp.sqrt(1 - lam * q**2))
K1 = sp.diff(K, q); K2 = sp.diff(K, q, 2)
n = sp.simplify(K1)
cad2 = sp.simplify(K1 / (Q * K2))
# invert: w = sqrt(lam) n/(2 mu^2) -> q
qw = sp.solve(sp.Eq(sp.sqrt(lam) * n / (2 * mu**2), w), q)
ok = True
print('K\' =', n, '; c_ad^2 =', cad2, '; q(w) =', qw)
qsol = [s_ for s_ in qw if s_.is_positive is not False][0]
s = w / sp.sqrt(1 + w**2)
sub = {lam: 1 / eps**2}
r1 = sp.simplify((Q.subs(q, qsol) - (1 + eps * s)).subs(sub))
r2 = sp.simplify((cad2.subs(q, qsol) - eps * w / ((1 + w**2)**sp.Rational(3, 2) * (1 + eps * s))).subs(sub))
# (3) dh/dn = c_ad^2/n vs d lnQ/dn along q: both via chain rule dq/dn = 1/K''
r3 = sp.simplify(cad2 / n - (1 / Q) / K2)
lim1 = sp.limit(eps * w / ((1 + w**2)**sp.Rational(3, 2) * (1 + eps * s)) / eps, eps, 0)
sF = wF / sp.sqrt(1 + wF**2); se = we / sp.sqrt(1 + we**2)
lim2 = sp.limit(sp.log((1 + eps * sF) / (1 + eps * se)) / eps, eps, 0)
r4 = sp.simplify(lim1 - w / (1 + w**2)**sp.Rational(3, 2)); r5 = sp.simplify(lim2 - (sF - se))
for lab, r in [('(1) Q = 1 + eps s(w)', r1), ('(2) c_ad^2 closed form', r2), ('(3) c_ad^2/n = dlnQ/dn', r3),
               ('(4a) eps->0 sound speed = B2 form', r4), ('(4b) eps->0 depth = q_max (s_F - s_e)', r5)]:
    print(f'{lab}: residual {r} ->', 'OK' if r == 0 else 'FAIL'); ok &= (r == 0)
print('ALL OK' if ok else 'FAILED')
raise SystemExit(0 if ok else 1)

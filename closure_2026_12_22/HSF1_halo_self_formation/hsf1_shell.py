"""HSF1, after the word, no line: where the charge sits that does not fit into the static halo. python3 -B hsf1_shell.py. Core = held region; lump = the largest gain of charge over a tenth of a decade in radius beyond the core. Writes hsf1_shell.out"""
import sys; sys.dont_write_bytecode = True
from hsf1_lib import *
from hsf1_lib import L_mu
OUT = []
def P(s): OUT.append(s); print(s, flush=True)
P("HSF1: charge outside the core. For each run, over the last 4 Gyr: core edge now (kpc, R_s in brackets), charge in the core and in 0.6 to 1.6 times the lump's radius (M_b), radius of the lump (median, smallest, largest, kpc), its speed over circular (root mean square), clock's push over pull on it (median), charge between core and lump (M_b)")
for f in A0:
    for m in (9, 10, 11):
        for c, tg, st in (("STEP", 1.5, "X3"), ("POWER", 1.5, "X3"), ("STEP", 1.5, "X1"), ("POWER", 6.0, "X1")):
            R = run(m, f, c, tg, 0.3, st, nout=400, maxit=40 if m == 11 else 15); Rs, Qs = static(m, f, 6.3e-3); rows = []; e = np.geomspace(2, 1000, 28)
            for k in np.where(R["t"] > R["t"].max() - 4)[0]:
                o = R["out"][k]; w = profile(o, R["p"], R["xR"], f, L_mu(R["p"], float(aoft(R["t"][k] / TU))), 0.8, "S"); h = held(w[3], w[4], w[5], w[6], f); r = o[:, 0]; M = o[:, 2]; own = np.diff(np.append(0, M)); q, _ = np.histogram(r, e, weights=own); q[e[1:] < max(h, 5) * 1.2] = 0; q[e[1:] > 400] = 0; j = int(np.argmax(q)); i = (r > e[j]) & (r <= e[j + 1])
                if not i.any(): continue
                rl = np.average(r[i], weights=own[i]); vl = np.average(o[i, 1], weights=own[i]); g = np.average(o[i, 5], weights=own[i]); u = np.average(o[i, 3], weights=own[i]); rows.append((h, np.interp(h, r, M) if h else 0, q[max(j - 2, 0):j + 3].sum(), rl, vl / np.sqrt(g * A0[f] * rl), u / g, max(np.interp(0.6 * rl, r, M) - np.interp(max(h, 1), r, M), 0)))
            a = np.array(rows)
            if len(a): P(f"{f} 1e{m} {c} {tg}/0.3/{st}: core {a[-1,0]:.0f} ({Rs:.0f}) kpc, {np.median(a[:,1])/10.**m:.1f} | lump {np.median(a[:,2])/10.**m:.1f} at {np.median(a[:,3]):.0f} ({a[:,3].min():.0f} to {a[:,3].max():.0f}) kpc, speed {np.sqrt(np.mean(a[:,4]**2)):.2f}, push over pull {np.median(a[:,5]):.2f} | between {np.median(a[:,6])/10.**m:.2f}")
open(f"{HERE}/hsf1_shell.out", "w").write("\n".join(OUT) + "\n")

"""OPR7B gate G8: the switch, followed with round shells (b7_shell.c). python3 -B b7_switch.py <control|run> [foot]. No data.
Static start: a round galaxy (Hernquist, scale 1.5 kpc (M/1e10)^0.3) with the charge that puts it on the law, cut at 5.41 M_b or at the largest halo the late clock holds. (b) starts: A 2 w before the switch's middle; B when mu has come down to 30 per Mpc; C with mu_L from the start (no switch: the control of (b)). (c) a cold uniform cloud of the same charge, at rest at 3 times the halo's radius, mu_L.
The word asks for 10 Gyr without a crossing. Energy: mechanical energy plus the clock's field changes only by -(dln mu/dt) int S^2 W r^2 dr (paid by the charge's rest energy)."""
import sys, ctypes as C; from b7_core import *; import subprocess
so = SC + "/b7s.so"; src = HERE + "/b7_shell.c"
if not os.path.exists(so) or os.path.getmtime(so) < os.path.getmtime(src): subprocess.check_call(["clang", "-O3", "-ffast-math", "-fno-finite-math-only", "-shared", "-fPIC", "-o", so, src, "-lm"], stderr=subprocess.DEVNULL)
Z = C.CDLL(so); dd, ii, PD, PI = C.c_double, C.c_int, C.POINTER(C.c_double), C.POINTER(C.c_int); Z.grid.argtypes = [dd, dd]; Z.accel.argtypes = [ii, PD, PD, dd, dd, dd, dd, PD, dd]; Z.accel.restype = ii; Z.evolve.restype = dd; Z.evolve.argtypes = [ii, PD, PD, PD, dd, dd, dd, dd, ii, PD, PD, dd, dd, dd, dd, ii, PD, PI, dd, PI, PD]
GYR = 3.15576e16; ak = lambda a0: a0 / KPC * GYR ** 2; Z.leftover.restype = dd; Z.grid(0.1, 3000.0)
lz = np.linspace(np.log(1 / 30.), np.log(3.0), 6000); E = np.sqrt(0.315 * np.exp(-3 * lz) + 0.685); H0 = 67.4 / 977.792; tt = 2 / (3 * H0 * np.sqrt(0.315)) * np.exp(1.5 * lz[0]) + np.r_[0, np.cumsum(0.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(lz))] / H0
def lmu(muL, zs, w): return np.log(muL / 1e3) + 0.5 * np.log(8.9e6 / muL) * (1 - np.tanh((lz + np.log(1 + zs)) / w))
def body(M, a0): return KM * M / a0, 1.5 * (M / 1e10) ** 0.3                                  # G M/a0 in kpc^2, scale
def static(M, a0, qtot, n=80):
    m, b = body(M, a0); r = np.geomspace(0.05, 2000, 40000); nb = m * (r / (r + b)) ** 2 / r ** 2; Q = r * r * (law(nb) - nb); Rq = np.interp(qtot * m, Q, r); q = np.full(n, qtot * m / n); return np.interp(np.cumsum(q) - 0.5 * q, Q, r), q, Rq   # each shell sits where the law's halo holds the charge inside it plus half its own
P_ = lambda a: a.ctypes.data_as(PD)
def go(R, q, M, a0, th, T, LM, t0, t1, off=1.0, v=None, cfl=0.1, dt=0.01, nout=400):
    m, b = body(M, a0); R = R.copy(); v = np.zeros_like(R) if v is None else v.copy(); out = np.zeros((nout + 3) * (len(R) + 2)); bud = np.zeros((nout + 3) * 6); nu = C.c_int(); fl = C.c_int(); tc = Z.evolve(len(R), P_(R), P_(v), P_(q), m, b, th, ak(a0), len(T), P_(T), P_(LM), t0, t1, cfl, dt, nout, P_(out), C.byref(nu), off, C.byref(fl), P_(bud)); return tc, out.reshape(-1, len(R) + 2)[: nu.value], fl.value, bud.reshape(-1, 6)[: nu.value]
def judge(out, q, M, a0, t1):
    """time-averaged pull over the law's in the last Gyr, inner 80 per cent of the charge (dex, largest)"""
    m, b = body(M, a0); w = out[:, 0] > t1 - 1; Q = np.cumsum(q) - 0.5 * q; k = Q <= 0.8 * q.sum(); R = out[w][:, 2:]; nb = m * (R / (R + b)) ** 2 / R ** 2; g = nb + Q / R ** 2; return float(np.max(np.abs(np.log10(g / law(nb)).mean(0))[k]))
if __name__ == "__main__":
    md = sys.argv[1]; foot = sys.argv[2] if len(sys.argv) > 2 else "canonical"; a0 = A0[foot]; O = []; P = lambda s: (O.append(s), print(s, flush=True)); bad = 0
    const = lambda mu: np.full(len(tt), np.log(mu / 1e3))
    def bal(B):
        """largest miss of: kinetic + gravity + clock's field - work of the switch = constant, over the largest change of any one part"""
        T = B[:, 0] + B[:, 1] + B[:, 2] - B[:, 4]; return float(np.max(np.abs(T - T[0])) / max(max(np.ptp(B[:, i]) for i in (0, 1, 2, 4)), 1e-30)), float(np.max(np.abs(T - T[0])) / np.max(np.abs(B[:, :3])))
    if md == "control":
        for M, mu in ((1e10, 6.3), (1e11, 4.0)):
            R, q, Rq = static(M, a0, 5.41); a = np.empty(len(R)); m, b = body(M, a0); Z.accel(len(R), P_(R), P_(q), m, b, mu / 1e3, 0.8, P_(a), 1.0); g = m / (R + b) ** 2 + (np.cumsum(q) - 0.5 * q) / R ** 2; lv = np.max(np.abs(a / g)); P(f"static halo {M:.0e}, 5.41 M_b to {Rq:.1f} kpc, mu {mu}: leftover pull over the pull, largest {lv:.1e}")
            tc, o, fl, B = go(R, q, M, a0, 0.8, tt, const(mu), 4.0, 14.0); mv = np.max(np.abs(o[:, 2:] / R - 1)); eb = np.max(np.abs(B[:, :3].sum(1) - B[0, :3].sum())) / np.max(np.abs(B[:, :3])); bad |= tc >= 0 or mv > 0.02 or fl > 0; P(f"   followed 10 Gyr: crossing {'none' if tc < 0 else f'{tc-4:.2f} Gyr after the start'}; shells moved by at most {mv:.1e}; energy kept to {eb:.1e}; unsolved steps {fl}")
        R, q, Rq = static(1e10, a0, 5.41); R2 = R * 1.03; tc, o, fl, B = go(R2, q, 1e10, a0, 0.8, tt, const(6.3), 4.0, 14.0); e = bal(B); bad |= e[1] > 0.01; P(f"stretched by 3 per cent, followed: crossing {'none' if tc < 0 else f'{tc-4:.2f} Gyr'}; energy kept to {e[1]:.1e} of the largest part")
        lm = np.log(6.3e-3) + np.log(3) * 0.5 * (1 - np.tanh((tt - 6) / 0.5)); tc, o, fl, B = go(R, q, 1e10, a0, 0.8, tt, lm, 4.0, 14.0); e = bal(B); P(f"mu falling from 18.9 to 6.3 at 6 Gyr: crossing {'none' if tc < 0 else f'{tc-4:.2f} Gyr'}; energy with the switch's work {e[0]:.1e} of the largest change, {e[1]:.1e} of the largest part; work {B[-1, 4]:.3e}, field energy {B[0, 2]:.3e} to {B[-1, 2]:.3e}"); bad |= e[0] > 0.01
        tc, o, fl, B = go(R, q, 1e10, a0, 0.8, tt, const(6.3), 4.0, 14.0, off=0.0); bad |= not tc >= 0; P(f"SABOTAGE, the clock's own support switched off: {'crosses after %.3f Gyr (caught)' % (tc - 4) if tc >= 0 else 'no crossing (NOT CAUGHT)'}")
        P("KNOWN ANSWER " + ("FAIL" if bad else "PASS"))
    else:
        import json; REC = []
        for muL, zs, w in ((4.0, 1.5, 0.05), (6.3, 1.5, 0.05), (4.0, 1.5, 0.1)):
            LM = lmu(muL, zs, w); la = -np.log(1 + zs); tA = np.interp(la - 2 * w, lz, tt); tB = np.interp(-np.log(30 / 1e3), -LM, tt)
            for M in (1e10, 1e11):
                X = edge(M, a0, muL, 0.8)[2]
                for nm, qt in (("5.41", 5.41), ("largest", X)):
                    R, q, Rq = static(M, a0, qt); m, b = body(M, a0); rho = q.sum() / (4 / 3 * np.pi * Rq ** 3); s = f"{foot} mu_L {muL} z_s {zs} w {w} M {M:.0e} charge {nm} ({qt:.1f} M_b, {Rq:.0f} kpc):"
                    for st, t0, lm in (("A", tA, LM), ("B", tB, LM), ("C", tB, const(muL))):
                        tc, o, fl, B = go(R, q, M, a0, 0.8, tt, lm, t0, t0 + 10); REC.append(dict(mu=muL, zs=zs, w=w, M=M, charge=nm, start=st, tc=(tc - t0 if tc >= 0 else None), dex=(None if tc >= 0 else judge(o, q, M, a0, t0 + 10)))); s += f"  {st} " + (f"crosses after {tc-t0:.3f} Gyr (mu then {np.exp(np.interp(tc, tt, lm))*1e3:.3g})" if tc >= 0 else f"no crossing in 10 Gyr, off the law by {judge(o, q, M, a0, t0+10):.3f} dex") + f" (energy {bal(B)[1]:.0e}, negative ripples {Z.negpiv()})" + (f" [{fl} unsolved]" if fl else "")
                    Rc = 3 * Rq * ((np.arange(len(R)) + 0.5) / len(R)) ** (1 / 3); qc = np.full(len(R), q.sum() / len(R)); tc, o, fl, B = go(Rc, qc, M, a0, 0.8, tt, const(muL), 0, 10); REC.append(dict(mu=muL, zs=zs, w=w, M=M, charge=nm, start="c", tc=(tc if tc >= 0 else None), dex=(None if tc >= 0 else judge(o, qc, M, a0, 10)))); s += "  (c) " + (f"crosses after {tc:.3f} Gyr" if tc >= 0 else f"no crossing, off by {judge(o, qc, M, a0, 10):.3f} dex"); P(s)
        S_ = [r for r in REC if r["start"] in "ABc"]; good = [r for r in S_ if r["tc"] is None and r["dex"] <= 0.1]; both = {(r["mu"], r["zs"], r["w"], r["start"], r["charge"]) for r in good if r["M"] == 1e10} & {(r["mu"], r["zs"], r["w"], r["start"], r["charge"]) for r in good if r["M"] == 1e11}; ended = [r for r in S_ if r["tc"] is None]
        word = "PASS" if both else ("FAIL" if len(ended) == len(S_) else "NOT EVALUABLE"); P(f"G8 {foot}: {len(S_)} histories through or after the switch, {len(S_) - len(ended)} cross shells, {len(good)} keep a halo on the law, {len(both)} of them at both masses -> {word}"); json.dump(dict(word=word, runs=REC), open(HERE + f"/b7_switch_{foot}.json", "w"), indent=0)
    open(HERE + f"/b7_switch_{md}_{foot}.out", "w").write("\n".join(O) + "\n")

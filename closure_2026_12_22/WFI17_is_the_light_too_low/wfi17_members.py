"""WFI17 part 3, POST HOC (after the climb with source bin was seen on every sample): are members of the lens's own surroundings mixed into KiDS's near source bins? Lenses hide sources of every bin alike, members come on top in the near bins only: so the counts of a bin over those of the two farthest bins measure the share of members. Planted: a share of members with no bending, put into the sums.
python3 -W ignore -B wfi17_members.py -> wfi17_members.out, .json"""
from wfi17_others import *; HERE = os.path.dirname(os.path.abspath(__file__)); OUT = []; J = {}
def P_(s=""): print(s, flush=True); OUT.append(s)
fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); o = Oth("kids"); s = Survey("kids"); A0 = s.amps(); f0 = fit([s], [A0], 0)
def share(O, R, z_groups=slice(None)):
    """counts over random per [bin, ring], bins 1 to 6, with their Poisson errors, then over the two farthest bins"""
    n, r = O[..., 2].sum((0, 1))[3:], R[..., 2].sum((0, 1))[3:] / NRD; N_ = O[..., 3].sum((0, 1))[3:]; c = n / np.maximum(r, 1e-9); far = n[4:].sum(0) / r[4:].sum(0); return c, np.where(N_ > 0, c / far, 1.), np.where(N_ > 0, 1.15 / np.sqrt(np.maximum(N_, 1)) * c / far, 9.)
for lab, ms in (("lone lenses", slice(5, 8)), ("lone, 10.6 to 10.9", slice(5, 6)), ("lone, 10.9 to 11.2", slice(6, 7)), ("lone, above 11.2", slice(7, 8)), ("other galaxies above 10.6", slice(2, 5)), ("others above 10.9", slice(3, 5))):
    O, R = o.O[:, ms].sum(0), o.R[:, ms].sum(0); c, q, e = share(O, R); P_(f"{lab}: sources in KiDS's bins 2 to 6 over those of bins 5 and 6, by ring to 1 Mpc:"); [P_(f"    bin {b + 1}: {fm(q[b])}  +- {fm(e[b][:3])} ...; 60 to 300 kpc {np.average(q[b][:IN], weights=e[b][:IN] ** -2.):.3f} +- {(e[b][:IN] ** -2.).sum() ** -.5:.3f}") for b in range(1, 6)]
def corrected(s, per_class=True, half=False, plant=None):
    """amplitudes with every bin's rings raised by its members' share (counts over the two far bins, not below 1), measured per class; plant: share put in first [bin, ring]"""
    B = []
    for ce in s.cells: ms = slice(5 + ce["c"], 6 + ce["c"]) if per_class else slice(5, 8); c, q, e = share(o.O[:, ms].sum(0), o.R[:, ms].sum(0)); k = q[ce["b"]] if ce["b"] < 4 else np.ones(NR); B.append(k)
    new = []
    for ce, k in zip(s.cells, B):
        d = dict(ce); k = k if plant is None else plant[ce["b"]]
        if plant is not None: d["num"] = d["num"] / k; d["rn"] = d["rn"]
        d["num"] = d["num"] * k; d["crs"] = d["crs"] * k; new.append(d)
    keep = s.cells; s.cells = new; A = s.amps(); s.cells = keep; return A
A1 = corrected(s); f1 = fit([s], [A1], 0); P_(f"KiDS, lone lenses: f as it was {f0['f0']:.3f} +- {f0['e']:.3f} (by class {fm(f0['f'])}); members counted out by class {f1['f0']:.3f} +- {f1['e']:.3f} (by class {fm(f1['f'])}): factor {f1['f0'] / f0['f0']:.3f}")
A2 = corrected(s, False); f2 = fit([s], [A2], 0); P_(f"   members counted out, one share for all classes: {f2['f0']:.3f}, factor {f2['f0'] / f0['f0']:.3f}")
for lab, A in (("before", A0), ("after", A1)):
    r = []
    for b in range(1, 6): k = [i for i, ce in enumerate(s.cells) if ce["b"] == b]; f = f0 if lab == "before" else f1; w = 1 / A[k, 1] ** 2; m = np.array([f["f"][s.cells[i]["c"]] for i in k]); r.append(f"{(w * A[k, 0] * m).sum() / (w * m * m).sum():.2f}+-{(w * m * m).sum() ** -.5:.2f}")
    P_(f"   bins 2 to 6 over the class means, {lab}: {' '.join(r)}; free faults: s {fit([s], [A], 1, prior=False)['x'][0]:+.3f} +- {fit([s], [A], 1, prior=False)['ex'][0]:.3f}, d {fit([s], [A], 2, prior=False)['x'][0]:+.3f} +- {fit([s], [A], 2, prior=False)['ex'][0]:.3f}")
J = dict(factor=f1["f0"] / f0["f0"], byclass=(f1["f"] / f0["f"]).tolist(), one=f2["f0"] / f0["f0"])
P_("(DECADE's members are counted out in WFI7 already, addendum A2, by 1.05 to 1.3 in the near bins.)"); json.dump(J, open(os.path.join(HERE, "wfi17_members.json"), "w"), indent=0); open(os.path.join(HERE, "wfi17_members.out"), "w").write("\n".join(OUT) + "\n")

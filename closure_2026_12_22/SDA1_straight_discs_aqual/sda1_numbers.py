"""SDA1: every computed number in the paper comes from an output file. python3 -B sda1_numbers.py fill (writes the values into \\V{key}{...} of the .tex) ; check (exit 1 if one differs or is unknown) ; mutate (spoils each value in turn: each must be caught)."""
import re, sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); TEX = os.path.join(HERE, "straight_discs_aqual_2026.tex"); S = "../../closure_2026_12_21/SYN_joins_and_outside_equations/"
num = r"([+-]?[0-9.]+)"; sg = lambda d: lambda s: ("$-$" if float(s) < 0 else "$+$") + f"{abs(float(s)):.{d}f}"; fx = lambda d: lambda s: f"{float(s):.{d}f}"; ab = lambda d: lambda s: f"{abs(float(s)):.{d}f}"; pct = lambda s: f"{100*float(s):.0f}"; big = lambda s: f"{int(float(s)):,}"
D = {}; C = {}
def text(f): return C.setdefault(f, open(os.path.join(HERE, f), encoding="utf-8").read())
for f, a in (("canonical", "c"), ("alt", "a"), ("usual", "u")):
    F = f"sda1_fit2_real_{f}.out"; X = f"sda1_extra_{f}.out"
    for tag, k in (("settled, borrowed pull, simple", "base"), ("neighbours move, simple", "mov"), ("AQUAL pulls, simple", "aq"), ("ALL AT ONCE, simple", "alls"), ("ALL AT ONCE, standard", "allst"), ("ALL AT ONCE, rar", "allr")):
        p = rf"WORD {f} \| {re.escape(tag)}: [A-Z ]+ \(z {num}; A {num} \+- {num}\); with chance errors [A-Z ]+ \(z {num}; below {num} at 5 errors\)"
        for i, (x, fm) in enumerate((("z", fx(1)), ("A", sg(3)), ("e", fx(3)), ("l", fx(1)), ("up", fx(2)))): D[f"{k}{a}_{x}"] = (F, p, i + 1, fm)
    for tag, k in (("alone", "lone"), ("pairs to 4", "pair"), ("groups of 5 or more", "grp"), ("simple, i band", "iband"), ("simple, strongest 1 per cent out", "top1"), ("simple, speeds x 2", "sp2"), ("strongest 10 per cent out", "top10"), ("no close neighbour on the sky", "nocl"), ("discs 0.8 times as large again", "sz8"), ("own mass x 2", "heavy"), ("pulls x 0.7", "p7"), ("pulls x 0.5", "half"), ("size 0.8, own mass 2 and pull 0.7 together", "pile")):
        p = rf"   {re.escape(tag)}: A = {num} \+- {num} .*?\(0\.55 - A\)/error {num}; \([0-9.]+ - A\)/error {num}; A below {num} at 5 errors; (\d+) discs"
        for i, (x, fm) in enumerate((("A", sg(3)), ("e", fx(3)), ("z", fx(1)), ("l", fx(1)), ("up", fx(2)), ("n", big))): D[f"{k}{a}_{x}"] = (F, p, i + 1, fm)
    D[f"nk{a}"] = (F, rf"kept \[(\d+), (\d+), (\d+)\]", 3, big); D[f"sbl{a}"], D[f"sb55{a}"], D[f"sb1{a}"] = ((F, rf"no signs used .*?: at [0-9.]+ {num}, at 0\.55 {num}, at 1\.00 {num}", i, ab(0)) for i in (1, 2, 3))
    D[f"first{a}"] = (f"sda1_fit_real_{f}.out", rf"WORD {f} \| ALL AT ONCE, simple: [A-Z ]+  \(z {num}", 1, fx(1)); D[f"gbz{a}"] = (X, rf"g_b 1e-13 .*?\(0\.55 - A\)/error {num}", 1, fx(1)); D[f"nodir{a}"] = (X, rf"m/s\^2 = {num} a0 at 3 errors", 1, fx(3))
    for i, x in enumerate(("lo", "mid", "hi")): D[f"per{a}_{x}"] = (X, rf"slowest ring period \[{num}, {num}, {num}\] Gyr", i + 1, fx(1)); D[f"wq{a}_{x}"] = (X, rf"\(16, 50, 84\): q \[{num}, {num}, {num}\]", i + 1, fx(2)); D[f"wR{a}_{x}"] = (X, rf"\], R_d \[{num}, {num}, {num}\] kpc", i + 1, fx(1))
Fc, Xc, S2 = "sda1_fit2_real_canonical.out", "sda1_extra_canonical.out", "sda1_scatter2.out"
D["per_lo"], D["per_hi"] = D["perc_lo"], D["perc_hi"]; D["turn"] = (Fc, rf"start flat, h 0\.2: slope {num}; sign turned for {num}", 2, pct); D["wt10c"], D["wt10a"] = ((f"sda1_fit2_real_{f}.out", rf"strongest tenth of the forecasts {num}", 1, pct) for f in ("canonical", "alt"))
D["mockr"] = ("sda1_fit2_mock_canonical.out", rf"A put in 0: .*?\(ratio {num}\)", 1, fx(1)); D["gbaxis"] = (Xc, rf"g_b 1e-13 \(the law's pull of it {num} a0\)", 1, lambda s: f"{float(s)/3**0.5:.3f}"); D["gbpull"] = (Xc, rf"g_b 1e-13 \(the law's pull of it {num} a0\)", 1, fx(2)); D["gbkeep"] = (Xc, rf"g_b 1e-13 .*?kept, median {num}", 1, fx(2))
D["lam"] = (S2, rf"FACTOR {num}", 1, fx(2)); D["plc"] = ("sda1_fit2_mutate_canonical.out", rf"all at once, simple, start flat, h 0\.2: A = {num} \+- [0-9.]+ \(likelihood {num}", 1, fx(2)); D["ple"] = (D["plc"][0], D["plc"][1], 2, fx(2))
Bc = "sda1_blind_compare.out"; D["blg"] = (Bc, rf"growing pull: largest difference {num}", 1, lambda s: f"{100*float(s):.1f}"); D["blm"], D["blr"] = ((Bc, rf"size: first median {num} .*?, blind {num} ", i, fx(3)) for i in (1, 2)); D["bld"] = (Bc, rf"disc by disc: median difference {num}", 1, lambda s: f"{100*float(s):.0f}"); D["unst"] = (Bc, r"above 0\.1 of the pull for (\d+) of", 1, big); D["axw"], D["axo"] = ((Bc, rf"along the axis {num} and {num}", i, fx(3)) for i in (1, 2))
for h, k in (("0.1", "k1"), ("0.2", "k2"), ("0.3", "k3")): D[k] = ("sda1_size.out", rf"blur sigma 0\.14, height {re.escape(h)}: half-light semi-major axis {num}", 1, fx(2))
D["Rd2"] = (Fc, rf"height 0\.2: R_d \(16, 50, 84\) \[\s*{num}\s+{num}\s+{num}", 2, fx(1)); D["q2"] = (Fc, rf"height 0\.2: R_d .*?, q \[\s*{num}\s+{num}\s+{num}", 2, fx(1)); D["b2st"], D["b2ra"] = ((Fc, rf"{l}: bend per pull over the simple curve's, h 0\.2 \(16, 50, 84\) \[\s*{num}\s+{num}\s+{num}", 2, fx(2)) for l in ("standard", "rar"))
p = rf"whole vector, median {num}, 16 to 84 \[\s*{num}\s+{num}"; D["ratc"], D["ratc_lo"], D["ratc_hi"] = (("sda1_fit_real_canonical.out", p, i, fx(3)) for i in (1, 2, 3))
for j in range(5): D[f"raxc_{j+1}"] = (Fc, r"by fifth of the forecast: median \[\s*" + r"\s+".join([num] * 5), j + 1, fx(3))
R = S + "SYN15_law_alone_bends/repeat/REPORT.md"
for j, r in enumerate((0, 1, 2, 3, 5, 8)): D[f"push_0.3_{r}"] = (R, r"\nq 0\.3 h 0\.1 ampl [0-9.]+ push \[\s*" + r"\s+".join([num] * 6), j + 1, fx(2)); D[f"z_0.3_{r}"] = (R, r"\nq 0\.3 h 0\.1 ampl .*? Z \[\s*" + r"\s+".join([num] * 6), j + 1, ab(1))
for Rs, x in ((r"1\.78", "lo"), (r"4\.00", "hi")): D[f"m33_q_{x}"], D[f"m33_a_{x}"] = (("sda1_m33.out", rf"scale length {Rs}.*?QUMOND form {num} kpc.*?AQUAL {num} kpc", i, ab(2)) for i in (1, 2))
def full(foot):
    """distance of the full prediction, shrunk by chance errors alone, in the kindest of the six cases"""
    L = float(re.search(rf"FACTOR {num}", text(S2)).group(1)); Z = re.findall(rf"   all at once, simple, start \w+, h [0-9.]+: A = {num} \+- {num}", text(f"sda1_fit2_real_{foot}.out")); assert len(Z) == 6; return f"{min((L-float(A))/float(e) for A, e in Z):.1f}"
def value(k):
    if k == "low": return f"{0.55 * float(value('lam')):.2f}"
    if k == "need": return f"{float(value('lam')) / float(value('allsc_up')):.1f}"
    if k in ("fullc", "fulla"): return full({"c": "canonical", "a": "alt"}[k[-1]])
    f, p, g, fmt = D[k]; m = re.search(p, text(f), re.S if "REPORT" in f else 0); assert m, f"{k}: not found in {f}"; return fmt(m.group(g))
PAT = re.compile(r"\\V\{([^{}]+)\}\{([^{}]*)\}")
def check(t, say=True):
    bad = 0
    for m in PAT.finditer(t):
        if m.group(1) == "key": continue
        try: v = value(m.group(1))
        except (KeyError, AssertionError) as e: v = None; print("UNKNOWN", e) if say else None
        if v != m.group(2): bad += 1; print(f"DIFFERS {m.group(1)}: paper {m.group(2)!r}, source {v!r}") if say else None
    return bad
if __name__ == "__main__":
    t = open(TEX, encoding="utf-8").read(); n = len([m for m in PAT.finditer(t) if m.group(1) != "key"])
    if sys.argv[1] == "fill": u = PAT.sub(lambda m: m.group(0) if m.group(1) == "key" else "\\V{%s}{%s}" % (m.group(1), value(m.group(1))), t); open(TEX, "w", encoding="utf-8").write(u); print(f"{n} numbers written")
    elif sys.argv[1] == "check": b = check(t); print(f"{n-b} of {n} numbers agree with their sources"); sys.exit(b > 0)
    else:
        ms = [m for m in PAT.finditer(t) if m.group(1) != "key"]; c = 0
        for m in ms: d = re.search(r"\d(?=\D*$)", m.group(2)); i = m.start(2) + d.start(); c += check(t[:i] + str((int(t[i]) + 1) % 10) + t[i + 1:], False) == 1
        print(f"{c} of {len(ms)} spoiled numbers caught"); sys.exit(0 if c == len(ms) else 2)

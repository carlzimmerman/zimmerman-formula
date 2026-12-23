"""OLR1 second program, last step: old, repaired and plain scores of the two blind programs side by side, read from their own printed outputs in second_work/out; no fit. For CLF5's joint step the lane's clf5_joint.py is run in the copy once per set and only its lines for the second program are kept.
python3 -W ignore -B s_words.py. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from s_common import *
import re, json, shutil, subprocess
O = os.path.join(WORK, "out"); SETS = [k for k in ("a", "rule", "rule2", "plain") if os.path.exists(f"{O}/{k}_kwh2b_real.out") or k == "a"]; NAME = dict(a="old", rule="REPAIRED", rule2="repaired, second draw", plain="plain places"); L = []; CL = os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")
def P(s=""): print(s, flush=True); L.append(s)
T = {k: open(f"{O}/{'a_clf5b' if k == 'a' else k + '_clf5b_real'}.out").read() for k in SETS}; K = {k: open(f"{O}/{'a_kwh2b' if k == 'a' else k + '_kwh2b_real'}.out").read() for k in SETS}; H = {k: open(f"{O}/{k}_kwh2b_checks.out").read() for k in SETS}
P("1. CLF5's blind program, its own pairs. Columns: " + " | ".join(NAME[k] for k in SETS)); P("chi-square of ordinary halos, 44 rings, main row: " + " | ".join(re.search(r"main, canonical: ORD: ([\d.]+)", T[k])[1] for k in SETS))
for ft in ("canonical", "alt"):
    P(f"{ft}: stiffness; light, main row / weakest row; joint and word by its own pairs")
    for m in ("0", "0.5", "0.95", "1.5", "2", "2.3", "2.6", "3", "3.5", "5", "6.3", "10"):
        r = []
        for k in SETS: q = re.search(rf"^{ft} ONE {re.escape(m)}: S_light by row ([\d.]+) .*?weakest ([\d.]+) \((.*?)\);(?:.*joint ([\d.]+) (RULED OUT|STRAINED|ALLOWED); main|.*light alone (RULED OUT|STRAINED|ALLOWED))", T[k], re.M); r.append(f"{q[1]}/{q[2]} " + (f"{q[4]} {q[5]}" if q[4] else f"light alone {q[6]}"))
        P(f"  {m:>4}: " + " | ".join(r))
P("\n2. The same scores in the lane's joint step (WGH1's pairs, all stiffnesses); the second program's own line")
keep = os.path.join(CL, "blind", "b_fit_real.json")
for k in SETS:
    shutil.copyfile(f"{O}/{k}_b_fit_real.json", keep); r = subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.join(CL, "clf5_joint.py")], capture_output=True, text=True); assert r.returncode == 0, r.stderr
    for s in r.stdout.splitlines():
        if "second program:" in s: P(f"  {NAME[k]}: {s}")
    for ft in ("canonical", "alt"): b = r.stdout.split(f"{ft} (7 rows")[1].split("main program:")[0].splitlines()[1:13]; P(f"      {ft}, joint by stiffness: " + ", ".join(f"{x.split('|')[0].strip()} {x.split('|')[3].split()[1]}" for x in b))
shutil.copyfile(f"{O}/rule_b_fit_real.json", keep)
P("\n3. KWH2B. Columns: " + " | ".join(NAME[k] for k in SETS))
def g(k, pat): return re.search(pat, K[k], re.M | re.S)
for sky in ("KiDS", "DECADE", "both"): P(f"chi-square of ordinary halos, main row, {sky}: " + " | ".join(g(k, rf"^{sky}, main row: ordinary halos chi-square ([\d.]+)")[1] for k in SETS) + "; best clock halo canonical " + " | ".join(g(k, rf"^{sky}, main row.*?best clock halo, canonical: ([\d.]+)")[1] for k in SETS) + "; alt " + " | ".join(g(k, rf"^{sky}, main row.*?best clock halo, alt: ([\d.]+)")[1] for k in SETS))
for ft in ("canonical", "alt"):
    P(f"{ft}: S, both skies, weakest (main row)")
    for th in ("0.5", "0.8"):
        for m in ("3.5", "5", "6.3", "7", "8", "10"): P(f"  theta {th}, {m:>3} per Mpc: " + " | ".join("{0[2]} ({0[1]})".format(re.search(rf"^  {ft} theta {re.escape(th)}, {re.escape(m)} per Mpc: main ([\d.]+), WEAKEST ([\d.]+)", K[k].split("S_J, both skies: ")[1], re.M)) for k in SETS))
    P(f"  least sum, plain errors: " + " | ".join("{0[1]} at {0[2]}: {1}".format(q, "SHUTS" if float(q[1]) >= 5 else "STAYS STRAINED" if float(q[1]) >= 3 else "OPENS") for q in (re.search(r"LEAST: [\d.]+ in squares = ([\d.]+) plain errors at (theta [\d.]+, [\d.]+ per Mpc)", K[k].split(f"\n{ft}. S_J")[1]) for k in SETS)))
    for v in ("DECADE alone", "main row", "extra sources left in", "far bins only", "X to 60", "common cluster error 0.3", "Bullet starts to 300 kpc", "without the Milky Way"): P(f"    {v}: " + " | ".join(re.search(rf"^    {v}: [\d.]+ = ([\d.]+)", K[k].split(f"\n{ft}. S_J")[1], re.M)[1] for k in SETS))
    P("  word printed: " + " | ".join(re.search(rf"WORD, {ft}: (.*)", K[k])[1] for k in SETS)); P("  power check (e), main / weakest: " + " | ".join("{0[1]} / {0[2]} {0[3]}".format(re.search(rf"\(e\) power, {ft}, .*?main ([\d.]+), weakest row ([\d.]+) (\(.*?\))", H[k])) for k in SETS)); P("  check (f): " + " | ".join(re.search(rf"^(PASS|FAIL) \(f\) {ft}", H[k], re.M)[1] for k in SETS))
P("agreement of the skies: " + " | ".join(re.search(r"agreement of the skies: (.*)", K[k])[1] for k in SETS))
open(os.path.join(HERE, "s_words.out"), "w").write("\n".join(L) + "\n")

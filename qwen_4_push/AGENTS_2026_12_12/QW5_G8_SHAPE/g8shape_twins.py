"""QW5_G8_SHAPE twins/controls runner.
Runs the four twins (each MUST exit 1 = caught on content) and the five controls (each MUST exit 0).
Run:  OMP_NUM_THREADS=1 python3 -B g8shape_twins.py
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
TWINS = ["twins/T1_drop_re.py", "twins/T2_invert.py", "twins/T3_drop_g8.py", "twins/T4_fit_width.py"]
CONTROLS = ["twins/controls/C1_fxg2_rows.py", "twins/controls/C2_form_b.py", "twins/controls/C3_mut1.py",
            "twins/controls/C4_re_arith.py", "twins/controls/C5_sfa1_cited.py"]
P("QW5_G8_SHAPE twins and controls")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
bad = 0
P("\n== TWINS (each MUST exit 1: caught on content)")
for t in TWINS:
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, t)], capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    tail = (r.stdout.strip().splitlines() or [""])[-1]
    ok = (r.returncode == 1)
    bad += (not ok)
    P(f"  [{'CAUGHT' if ok else 'NOT CAUGHT'}] {t}: exit {r.returncode} | {tail}")
    for line in r.stdout.strip().splitlines()[:-1]:
        P("      " + line)
    if r.returncode not in (0, 1, 2):
        P("      stderr: " + (r.stderr.strip().splitlines() or [""])[-1])
P("\n== CONTROLS (each MUST exit 0)")
for c in CONTROLS:
    r = subprocess.run([sys.executable, "-B", os.path.join(HERE, c)], capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    ok = (r.returncode == 0)
    bad += (not ok)
    P(f"  [{'PASS' if ok else 'FAIL'}] {c}: exit {r.returncode}")
    for line in r.stdout.strip().splitlines():
        P("      " + line)
    if r.returncode != 0 and r.stderr.strip():
        P("      stderr: " + (r.stderr.strip().splitlines() or [""])[-1])
P("\nTWINS 4/4 caught, CONTROLS 5/5 pass" if bad == 0 else f"\nFAILURES: {bad}")
P("")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if bad == 0 else 1)

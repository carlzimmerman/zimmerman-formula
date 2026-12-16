#!/usr/bin/env python3
"""qwen_feedback_probe.py: does conditioning the Qwen monkey prompt on the run's current best genome and its
failing diagnostic produce a usable proposal? One call to local Ollama (qwen4:latest). Information only.

This is the prototype of the "feedback-conditioned Qwen mutation" improvement: the running engine's ask_qwen()
is blind (3 random idea cards, no knowledge of the hall of fame). Here the prompt carries the best x4 genome,
its sealed scores, the family bar and the failing family z, and asks for a small edit.
"""
import json, urllib.request

BEST = ("(log(q + 1)*log((p + log(z + 1))**2 + 4/3)*log((p + log(z + 1))**4 + 1) + 1/2)*"
        "(-2*sqrt(z)/sqrt(log(q + 1)*log((p + log(z + 1))**2 + 4/3)*log((p + log(z + 1))**4 + 1) + 1/2) "
        "+ z/(log(q + 1)*log((p + log(z + 1))**2 + 4/3)*log((p + log(z + 1))**4 + 1) + 1/2) "
        "+ 2*log(sqrt(z)/sqrt(log(q + 1)*log((p + log(z + 1))**2 + 4/3)*log((p + log(z + 1))**4 + 1) + 1/2) + 1))")

PROMPT = f"""You are improving a candidate kinetic function in a physics search. One line of algebra only.

Variables: z = |grad Phi|^2/a0^2 (dimensionless, z >= 0); q = (r_ta/r)^3 (local density over the de Sitter
turnaround density, q >= 1 inside a galaxy); p = log10(M_gas / M_star) in the aperture (about -0.1 in spirals).
The field law is x*dF/dz = y_N/a0 with x = sqrt(z).

Walls (every one must hold):
W1 no ghost: dF/dz > 0 on z in [1e-4, 1e4], q in [1e-3, 1e20];
W2 elliptic: dF/dz + 2*z*d2F/dz2 > 0 on the same grid;
W3 Newton: |dF/dz - 1| < 1e-6 at z = 1e8 for every q;
W4 F must depend on q;
W5 constants: only the single atoms 1/2, 1, 2, 3, 4, 1/3, pi, 2*pi, 4*pi; no composite constants;
W6 at most 40 nodes; W7 sympy derivation under 10 s.
Allowed tokens: z, q, p, digits, + - * / **, sqrt(), log(), exp(), pi. No decimal numbers.

Current best candidate (sealed chi2, lower is better; the law R=1 is 10.455 canonical / 8.994 alt; the family-mean bar is 1.445 / 1.189):
F_best = {BEST}
It scores sealed 1.748 canonical / 1.567 alt. It FAILS the click for two reasons: (i) canonical sealed 1.748 is above the family bar 1.445; (ii) the alt SPARC family z = -3.15 (must be within +-2): the prediction is too high for SPARC at the alt footing.

Task: propose ONE small modification of F_best (change ONE subexpression, exponent or constant) that keeps its
canonical success and moves the alt SPARC family z toward 0. Prefer to shorten the expression if possible.
Reply with exactly two lines:
WHY: <one sentence>
F: <expression>"""

body = json.dumps({"model": "qwen4:latest", "prompt": PROMPT, "stream": False,
                   "options": {"temperature": 1.0, "num_ctx": 8192}}).encode()
req = urllib.request.Request("http://localhost:11434/api/generate", data=body,
                             headers={"Content-Type": "application/json"})
try:
    txt = json.load(urllib.request.urlopen(req, timeout=600)).get("response", "")
    print("RESPONSE:\n" + txt[:2000])
except Exception as ex:
    print("ERROR:", str(ex)[:300])

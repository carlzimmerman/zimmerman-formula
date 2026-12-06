"""HOLD1 shared constants and check bookkeeping (no physics choices beyond FROZEN_CRITERIA.md section 1).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import math
import os
import sys

G = 6.67430e-11
C = 299792458.0
MPC = 3.0856775814913673e22
MSUN = 1.98847e30
X = 5.41
Q_SHARE = 1.0 + X
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
DECOYS = {"1/sqrt(pi)": 1 / math.sqrt(math.pi), "0.4607": 0.4607, "0.6": 0.6, "0.6043": 0.6043,
          "sqrt(2pi/3)": math.sqrt(2 * math.pi / 3), "2.894": 2.894, "3.545": 3.545, "4.342": 4.342,
          "5.789": 5.789}


def rho_from(a0):
    """rho with a0 = (1/2) c sqrt(G rho) (the footing's own density at kappa = 1/2)."""
    return (2 * a0 / C) ** 2 / G


RHO_DE = rho_from(A0["canonical"])
RHO_CRIT = rho_from(A0["alt"])
H0 = math.sqrt(8 * math.pi * G * RHO_CRIT / 3)
OMEGA_L = RHO_DE / RHO_CRIT
H_L = math.sqrt(8 * math.pi * G * RHO_DE / 3)  # de Sitter rate of the vacuum alone
LAMBDA = 8 * math.pi * G * RHO_DE / C ** 2


def reaches(val, target, tol=0.005):
    return abs(val / target - 1) < tol


def decoys_hit(val):
    return [n for n, d in DECOYS.items() if reaches(val, d)]


class Checker:
    def __init__(self, name):
        self.name = name
        self.mutate = "--mutate" in sys.argv
        self.lines = []
        self.nfail = 0
        self.say(f"# {name} {'MUTATE' if self.mutate else 'normal'} run")
        self.say("# kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")

    def say(self, s=""):
        self.lines.append(s)
        print(s)

    def check(self, label, ok, detail=""):
        self.say(f"[{'PASS' if ok else 'FAIL'}] {label}" + (f" :: {detail}" if detail else ""))
        if not ok:
            self.nfail += 1

    def finish(self):
        self.say(f"# checks failed: {self.nfail}")
        here = os.path.dirname(os.path.abspath(__file__))
        out = os.path.join(here, self.name + ("_MUTATE.out" if self.mutate else ".out"))
        with open(out, "w") as fh:
            fh.write("\n".join(self.lines) + "\n")
        sys.exit(1 if self.nfail else 0)

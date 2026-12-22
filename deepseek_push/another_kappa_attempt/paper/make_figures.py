#!/usr/bin/env python3
"""Build the flagship-paper figures for the kappa = 1/2 thermal-vector derivation.

Outputs in ./figures: fig_chain.pdf, fig_classification.pdf, fig_robustness.pdf,
fig_gateboard.pdf.  Data are the committed K5-K8 results; nothing is refitted.
"""
import json
import math
import os

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from scipy import integrate, special

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
PI = math.pi
KPT = math.sqrt(8 * PI / 3) / (2 * PI)

plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "font.size": 10.5,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "legend.fontsize": 9.5,
    "pdf.fonttype": 42,
})

# ---------------------------------------------------------------- chain diagram
fig, ax = plt.subplots(figsize=(9.2, 3.0))
ax.set_xlim(0, 10)
ax.set_ylim(0, 3.1)
ax.axis("off")

boxes = [
    (0.15, 1.85, 2.05, 0.95, "TVP-1 (postulate)\n3-component acceleration\nfield, quadratic energy,\nGibbs at $T_{\\rm dS}=\\hbar H_\\Lambda/2\\pi k_B$"),
    (2.55, 1.85, 2.05, 0.95, "TVP-2 (derived)\nmax entropy at fixed\nmean energy\n$\\Rightarrow$ 3D Gaussian"),
    (4.95, 1.85, 2.05, 0.95, "Response degrees + TVP-T\nUnruh: $T\\propto|A|$ (1)\nvacuum: $\\rho\\propto a_0^2$ (2)\n$a_T=M_1=ck_BT_{\\rm dS}/\\hbar$ (postulate)"),
    (7.45, 1.85, 2.35, 0.95, "Landing\n$\\kappa=\\frac{M_2}{M_1}\\kappa_{\\rm PT}$\n$=\\sqrt{\\frac{3\\pi}{8}}\\cdot\\frac{\\sqrt{8\\pi/3}}{2\\pi}=\\frac{1}{2}$"),
]
for x, y, w, h, txt in boxes:
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.04,rounding_size=0.08",
                                fc="#eef3f8", ec="#2c4b6b", lw=1.0))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=9.0)

for x0, x1 in [(2.22, 2.52), (4.62, 4.92), (7.02, 7.42)]:
    ax.add_patch(FancyArrowPatch((x0, 2.32), (x1, 2.32), arrowstyle="-|>", mutation_scale=11, lw=1.0, color="#2c4b6b"))

ax.text(0.15, 1.28, "Uniqueness and robustness (K6-K8)", fontsize=9.3, weight="bold", color="#2c4b6b")
ax.text(0.15, 0.86, "K6: integer (d,p) $\\in\\{1..6\\}^2$ — only $(3,2)$ gives $\\frac{1}{2}$; only $(M_1,M_2)$ does.",
        fontsize=9.0)
ax.text(0.15, 0.52, "K7: degree pairs $(q_T,q_v)\\in\\{1,2\\}^2$ — only $(1,2)$ gives $\\frac{1}{2}$; alternatives $4/3\\pi,\\ 1/\\sqrt{\\pi},\\ \\sqrt{2/\\pi}$.",
        fontsize=9.0)
ax.text(0.15, 0.18, "K8: exact in any isotropic quadratic sector ($\\sigma,M,T$, modes, quantum coth); anisotropy $O(\\varepsilon^2)$; EFE $O(\\mu^4/\\sigma^4)$; quartic $d\\kappa/d\\varepsilon=-\\frac{1}{2}$.",
        fontsize=9.0)
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(FIG, "fig_chain.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- classification grid
def kappa_dp(d, p):
    R = special.gamma((d + 2) / p) ** 0.5 * special.gamma(d / p) ** 0.5 / special.gamma((d + 1) / p)
    return KPT * R

M = np.array([[kappa_dp(d, p) for p in range(1, 7)] for d in range(1, 7)])
fig, ax = plt.subplots(figsize=(5.6, 4.6))
norm = TwoSlopeNorm(vmin=float(M.min()), vcenter=0.5, vmax=float(M.max()))
im = ax.imshow(M, origin="lower", cmap="RdBu_r", norm=norm)
for i in range(6):
    for j in range(6):
        v = M[i, j]
        ax.text(j, i, f"{v:.4f}", ha="center", va="center", fontsize=7.3,
                color="black" if 0.47 < v < 0.60 else "white")
rect = Rectangle((1 - 0.5, 2 - 0.5), 1, 1, fill=False, ec="black", lw=2.2)
ax.add_patch(rect)
ax.annotate("(d,p)=(3,2)\n$\\kappa=1/2$", xy=(1.45, 2.35), xytext=(3.0, 4.4),
            arrowprops=dict(arrowstyle="->", lw=1.0), fontsize=8.5, ha="left")
ax.set_xticks(range(6)); ax.set_xticklabels(range(1, 7))
ax.set_yticks(range(6)); ax.set_yticklabels(range(1, 7))
ax.set_xlabel("energy power $p$ in $f\\propto e^{-\\lambda|A|^p}$")
ax.set_ylabel("spatial dimension $d$")
ax.set_title("Isotropic maximum-entropy law: $\\kappa(d,p)$")
cb = fig.colorbar(im, ax=ax, fraction=0.045, pad=0.03)
cb.set_label("$\\kappa$", fontsize=9)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_classification.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- robustness 2x2
fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.2))

# (a) generalized Gaussian p
ax = axes[0, 0]
ps = np.linspace(1.0, 4.0, 300)
ks = np.array([kappa_dp(3, p) for p in ps])
ax.plot(ps, ks, color="#1f4e79", lw=1.8)
ax.axhline(0.5, color="0.5", lw=0.8, ls="--")
ax.plot([2], [0.5], "o", color="#b22222", ms=5, zorder=5)
ax.annotate("$p=2$: 0.500000", xy=(2, 0.5), xytext=(2.12, 0.515), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.8))
ax.set_xlabel("power $p$"); ax.set_ylabel("$\\kappa(3,p)$")
ax.set_title("(a) non-Gaussianity: generalized Gaussian")

# (b) anisotropy symmetric
ax = axes[0, 1]
def E_r_aniso(sig):
    sig = np.array(sig, float); det = np.prod(sig)
    def integrand(phi, costh):
        sinth = math.sqrt(max(0.0, 1.0 - costh * costh))
        n = np.array([sinth * math.cos(phi), sinth * math.sin(phi), costh])
        q = np.sum(n * n / (sig * sig))
        return 2.0 / q ** 2
    val, _ = integrate.dblquad(integrand, -1, 1, lambda c: 0, lambda c: 2 * math.pi,
                               epsabs=1e-11, epsrel=1e-11)
    return float(val / ((2 * math.pi) ** 1.5 * det))

eps = np.linspace(0, 0.2, 9)
kk = []
for e in eps:
    sig = [1 + e, 1 - e, 1.0]
    E = E_r_aniso(sig)
    kk.append(KPT * math.sqrt(sum(s * s for s in sig)) / E)
ax.plot(eps, kk, "o-", color="#1f4e79", lw=1.4, ms=4)
ax.axhline(0.5, color="0.5", lw=0.8, ls="--")
ax.set_xlabel("anisotropy $\\varepsilon$"); ax.set_ylabel("$\\kappa$")
ax.set_title("(b) anisotropy $(1+\\varepsilon,1-\\varepsilon,1)$")
ax.text(0.32, 0.12, "$\\kappa\\simeq\\frac{1}{2}+\\frac{1}{15}\\varepsilon^2$", transform=ax.transAxes, fontsize=9.0)

# (c) coherent mean / EFE
ax = axes[1, 0]
def mean_nc(mu):
    if mu == 0:
        return math.sqrt(8 / PI)
    df, nc = 3.0, mu * mu
    def pdf(x):
        if x <= 0:
            return 0.0
        return 0.5 * math.exp(-(x + nc) / 2) * (x / nc) ** ((df - 2) / 4) * special.iv(df / 2 - 1, math.sqrt(nc * x))
    val, _ = integrate.quad(lambda x: math.sqrt(x) * pdf(x), 0, np.inf, epsabs=1e-12, epsrel=1e-12, limit=200)
    return val

mus = np.linspace(0, 1.5, 16)
kmu = [KPT * math.sqrt(3 + mu * mu) / mean_nc(mu) for mu in mus]
ax.plot(mus, kmu, "o-", color="#1f4e79", lw=1.4, ms=4)
ax.axhline(0.5, color="0.5", lw=0.8, ls="--")
ax.set_xlabel("coherent mean $\\mu/\\sigma$"); ax.set_ylabel("$\\kappa$ (total rms)")
ax.set_title("(c) coherent mean field / EFE")
ax.text(0.55, 0.4975, "$-0.36\\%$ at $\\mu=\\sigma$", fontsize=8.5)

# (d) finite-N bias
ax = axes[1, 1]
data = json.load(open(os.path.join(HERE, "..", "kappa8_results.json")))
Ns = np.array([100.0, 1000.0, 10000.0])
mc = [data["mc_bias"][str(int(n))][0] for n in Ns]
se = [data["mc_bias"][str(int(n))][2] for n in Ns]
pred = np.array([data["mc_bias"][str(int(n))][1] for n in Ns])
ax.loglog(Ns, np.abs(pred), "-", color="#1f4e79", lw=1.5, label="delta-method $|b|/N$")
ax.errorbar(Ns, np.abs(mc), yerr=se, fmt="o", color="#b22222", ms=5, capsize=2, label="Monte Carlo")
ax.set_xlabel("sample size $N$"); ax.set_ylabel("absolute bias of rms/mean ratio")
ax.set_title("(d) finite-sample estimator bias")
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig_robustness.pdf"), bbox_inches="tight")
plt.close(fig)

# ---------------------------------------------------------------- gate board
fig, ax = plt.subplots(figsize=(9.2, 3.55))
ax.set_xlim(0, 17); ax.set_ylim(0, 3.5); ax.axis("off")
gates = [("G1", "PASS"), ("G3", "PASS"), ("G4", "PASS"), ("G5", "PASS"), ("G6", "PASS"),
         ("G7", "PASS"), ("G8", "PASS"), ("G9", "PASS"), ("G14", "PASS"),
         ("G0b", "FAILS"), ("G2", "FAILS"), ("G10c", "FAILS"), ("G11a", "FAILS"),
         ("G12", "ND/FAILS"), ("G13a", "ND"), ("G15", "ND"), ("G16", "ND")]   # canonical/alt where the footings differ
word = lambda s, foot: (s.split("/") * 2)[foot]
for foot, want in ((0, (9, 4, 4)), (1, (9, 5, 3))):
    assert len(gates) == 17 and tuple(sum(word(s, foot) == w for _, s in gates) for w in ("PASS", "FAILS", "ND")) == want
colors = {"PASS": "#cfe8cf", "FAILS": "#f3c4c4", "ND": "#d9d9d9"}
edge = {"PASS": "#2e6b34", "FAILS": "#8b1a1a", "ND": "#555555"}
for i, (name, st) in enumerate(gates):
    x = 0.1 + i * 1.0
    if "/" in st:   # upper half canonical, lower half alt
        for foot, y, y1 in ((1, 1.25, 1.25), (0, 1.725, 2.2)):   # no line between the halves: it would strike through the name
            ax.add_patch(Rectangle((x, y), 0.9, 0.475, fc=colors[word(st, foot)], ec="none"))
            ax.plot([x, x, x + 0.9, x + 0.9], [1.725, y1, y1, 1.725], color=edge[word(st, foot)], lw=0.9, solid_capstyle="butt", solid_joinstyle="miter")
        ax.text(x + 0.45, 0.72, f"{word(st, 0)} (can.)\n{word(st, 1)} (alt)", ha="center", va="center", fontsize=6.6, linespacing=1.25)
    else:
        ax.add_patch(Rectangle((x, 1.25), 0.9, 0.95, fc=colors[st], ec=edge[st], lw=0.9))
        ax.text(x + 0.45, 0.72, st, ha="center", va="center", fontsize=7.4, rotation=0)
    ax.text(x + 0.45, 1.73, name, ha="center", va="center", fontsize=9.0, weight="bold")
ax.text(0.1, 3.12, "The 17-row gate card at 2026-12-22", fontsize=11, weight="bold")
ax.text(0.1, 2.75, "canonical:  9 PASS   ·   4 FAILS (G0b POSTULATED, G2, G10c, G11a)   ·   4 NOT DECIDED (G12, G13a, G15, G16)", fontsize=9.2)
ax.text(0.1, 2.42, "alt:  9 PASS   ·   5 FAILS (the same four and G12)   ·   3 NOT DECIDED (G13a, G15, G16)", fontsize=9.2)
ax.text(0.1, 0.22, "ND = NOT DECIDED.  Every row carries a final word.  Reachable maximum 11/17 on each footing; 17/17 unreachable in the frozen row set.",
        fontsize=8.3, style="italic")
fig.tight_layout(pad=0.3)
fig.savefig(os.path.join(FIG, "fig_gateboard.pdf"), bbox_inches="tight")
plt.close(fig)
print("figures written to", FIG)

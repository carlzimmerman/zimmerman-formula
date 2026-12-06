#!/usr/bin/env python3
"""GSC1 simple version: the same pinned numbers as gsc1_chart.py, plot only, plain labels.

Reads the registered row from the outcome map and the DOI from the WBN1 record file; every other number from
gsc1_numbers.json, each checked against its pinned file + line (verbatim quote). Stops if any pin fails.
Setting A = canonical footing (rho = dark-energy density), setting B = alt footing (rho = critical density),
per closure_2026_12_03/KFP1_kappa_half_formula_chain/FORMULAS.md line 23. Never pooled. Adopts nothing.
Writes gsc1_gamma_summary_simple.png (200 dpi) and .pdf.
"""
import json
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTMAP = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out"
RECORD = "closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_record.json"


def line_of(path, n):
    with open(os.path.join(ROOT, path), encoding="utf-8") as f:
        return f.read().split("\n")[n - 1]


reg = {}
for foot, ln_g, ln_d in (("canonical", 3, 4), ("alt", 10, 11)):
    m = re.match(r"\[%s\] gamma-hat ([0-9.]+)\s+sigma_fit ([0-9.]+).*-> sigma_b ([0-9.]+)" % foot, line_of(OUTMAP, ln_g))
    d = re.search(r"distances \(g-1\)/sigma \+([0-9.]+)", line_of(OUTMAP, ln_d))
    lab = re.search(r"LABEL: (\w+)", line_of(OUTMAP, ln_g + 3))
    if not (m and d and lab):
        sys.exit("outcome map did not parse")
    reg[foot] = dict(g=float(m.group(1)), s=float(m.group(3)), z=float(d.group(1)), label=lab.group(1))
assert reg["canonical"]["label"] == reg["alt"]["label"] == "UNDECIDED"
with open(os.path.join(ROOT, RECORD), encoding="utf-8") as fh:
    DOI = json.load(fh)["doi"]

with open(os.path.join(HERE, "gsc1_numbers.json"), encoding="utf-8") as fh:
    pinned = json.load(fh)["numbers"]
N = {}
for k, e in pinned.items():
    if e["quote"] not in line_of(e["file"], e["line"]) or e["value"] not in e["quote"]:
        sys.exit("PIN FAILED: %s (%s:%d)" % (k, e["file"], e["line"]))
    N[k] = e["value"]


def f(k):
    return float(N[k].replace(",", ""))


BLUE, ORANGE, INK, GREY = "#0072B2", "#D55E00", "#1a1a1a", "#6b6b6b"
A = dict(c=BLUE, m="o", dy=+0.16, key="can")   # setting A = canonical footing
B = dict(c=ORANGE, m="s", dy=-0.16, key="alt")  # setting B = alt footing
plt.rcParams.update({"font.size": 11, "font.family": "DejaVu Sans", "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})

fig = plt.figure(figsize=(10, 4.8), dpi=200)
ax = fig.add_axes([0.335, 0.225, 0.385, 0.53])
ax.set_xlim(0.95, 1.25)

rows = [
    ("Measured (%s pairs, within 250 pc)" % N["n_pairs_250"], "meas"),
    ("Measured, farther sample\n(%s pairs, 250-500 pc)" % N["shell_n"], "far"),
    ("Pure Newton through the same\npipeline (mock skies)", "newton"),
    ("Newton + hidden companions\nat the catalogue's rates", "comp"),
    ("What a modified-gravity boost of\nthe registered size would give", "boost"),
]
Y = {k: len(rows) - 1 - i for i, (_, k) in enumerate(rows)}
ax.set_ylim(-0.55, len(rows) - 0.45)
ax.set_yticks([Y[k] for _, k in rows])
ax.set_yticklabels([t for t, _ in rows], fontsize=11)
for x in (1.05, 1.10, 1.15, 1.20, 1.25):
    ax.axvline(x, color="#e4e4e4", lw=0.6, zorder=0)
ax.axvline(1.0, color=INK, lw=1.1, zorder=1)
ax.text(1.0, len(rows) - 0.47, "Newton", ha="center", va="bottom", fontsize=11)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.tick_params(axis="x", labelsize=11)

right = {}


def filled(y, x, s, st):
    ax.errorbar(x, y + st["dy"], xerr=s, fmt=st["m"], color=st["c"], ms=6.5, elinewidth=1.3, capsize=3, zorder=3)


def opened(y, x, st):
    ax.plot(x, y + st["dy"], st["m"], mfc="white", mec=st["c"], mew=1.5, ms=7, zorder=3)


# 1 measured
for st, foot in ((A, "canonical"), (B, "alt")):
    filled(Y["meas"], reg[foot]["g"], reg[foot]["s"], st)
right["meas"] = ["%.4f ± %.4f   +%.1f sigma" % (reg[ft]["g"], reg[ft]["s"], reg[ft]["z"]) for ft in ("canonical", "alt")]

# 2 farther sample, grey tick at its own Newton baseline
for st in (A, B):
    k = st["key"]
    filled(Y["far"], f("shell_%s_gamma" % k), f("shell_%s_sigma" % k), st)
    yy = Y["far"] + st["dy"]
    ax.plot([f("shell_%s_newton_ref" % k)] * 2, [yy - 0.09, yy + 0.09], color=GREY, lw=1.5, zorder=2)
base = sorted({"%.2f" % f("shell_can_newton_ref"), "%.2f" % f("shell_alt_newton_ref")})
assert len(base) == 1
right["far"] = ["%s ± %s" % (N["shell_can_gamma"], N["shell_can_sigma"]),
                "%s ± %s" % (N["shell_alt_gamma"], N["shell_alt_sigma"])]
far_note = "its own Newton baseline %s" % base[0]

# 3 pure Newton mock skies (sd = sky-to-sky spread)
for st in (A, B):
    k = st["key"]
    yy = Y["newton"] + st["dy"]
    m, sd = f("newton_sky_%s" % k), f("newton_sky_%s_sd" % k)
    ax.plot([m - sd, m + sd], [yy, yy], color=st["c"], lw=1.0, ls=(0, (2, 2)), zorder=2)
    opened(Y["newton"], m, st)
right["newton"] = ["%s ± %s" % (N["newton_sky_can"], N["newton_sky_can_sd"]),
                   "%s ± %s" % (N["newton_sky_alt"], N["newton_sky_alt_sd"])]

# 4 companions: band LO..central population, open marker at the DR4-rate population
for st in (A, B):
    k = st["key"]
    yy = Y["comp"] + st["dy"]
    ax.fill_between([f("comp_plo_%s" % k), f("comp_pc_%s" % k)], yy - 0.07, yy + 0.07, color=st["c"], alpha=0.3, lw=0)
    opened(Y["comp"], f("comp_pdr4_%s" % k), st)
right["comp"] = ["%s to %s" % (N["comp_plo_can"], N["comp_pc_can"]), "%s to %s" % (N["comp_plo_alt"], N["comp_pc_alt"])]

# 5 boost of the registered size (forecast)
for st in (A, B):
    opened(Y["boost"], f("boost_quiet_%s" % st["key"]), st)
right["boost"] = [N["boost_quiet_can"], N["boost_quiet_alt"]]

for key, (ta, tb) in right.items():
    for txt, st in ((ta, A), (tb, B)):
        ax.annotate(txt, xy=(1.0, Y[key] + st["dy"]), xycoords=("axes fraction", "data"), xytext=(10, 0),
                    textcoords="offset points", va="center", ha="left", fontsize=11, annotation_clip=False)
ax.annotate(far_note, xy=(1.0, Y["far"] - 0.47), xycoords=("axes fraction", "data"), xytext=(10, 0),
            textcoords="offset points", va="center", ha="left", fontsize=11, color=GREY, annotation_clip=False)

fig.text(0.02, 0.965, "Gaia DR4 wide binaries: 2 to 3 sigma above Newton. %s." % reg["alt"]["label"].capitalize(),
         ha="left", va="top", fontsize=15, weight="bold")
fig.text(0.02, 0.905, "%s pairs within 250 pc, pre-registered pipeline; 1 = Newton" % N["n_pairs_250"],
         ha="left", va="top", fontsize=11, color=GREY)
h = [Line2D([], [], marker="o", color=BLUE, ls="", ms=6.5, label="setting A (dark-energy density)"),
     Line2D([], [], marker="s", color=ORANGE, ls="", ms=6.5, label="setting B (critical density)"),
     Line2D([], [], marker="o", mfc=GREY, mec=GREY, ls="", ms=0, label="filled = measured, open = predicted")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.02, 0.87), ncol=3, frameon=False, fontsize=11,
           handletextpad=0.3, columnspacing=1.8)

fig.text(0.02, 0.025, "Excess is also present below 2 kAU, where no boost is predicted. Epoch radial-velocity veto "
         "pre-registered,\nnot yet scored. doi:%s" % DOI, ha="left", va="bottom", linespacing=1.3, fontsize=11, color=INK)

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, "gsc1_gamma_summary_simple." + ext), dpi=200)
print("pinned numbers checked:", len(N), " DOI", DOI)

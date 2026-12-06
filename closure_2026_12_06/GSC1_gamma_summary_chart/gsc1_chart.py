#!/usr/bin/env python3
"""GSC1: one summary chart of where the Gaia DR4 wide-binary test stands.

Reads every number from committed files of the record:
  - registered gamma-hat, total sigma_b and the (g-1)/sigma distances: parsed from
    dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out (lines 3, 4, 10, 11);
  - the public note's DOI: closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_record.json;
  - everything else: gsc1_numbers.json, each entry pinned to file + line + verbatim quote, checked here at run time.
Writes gsc1_gamma_summary.png (200 dpi) and gsc1_gamma_summary.pdf next to this script.
Information only. Footings never pooled. Adopts nothing.
"""
import json
import os
import re
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTMAP = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.out"
RECORD = "closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_record.json"


def line_of(path, n):
    with open(os.path.join(ROOT, path), encoding="utf-8") as f:
        lines = f.read().split("\n")
    return lines[n - 1]


# ---- 1. registered gamma-hat, machine-read -------------------------------------------------
reg = {}
for foot, ln_g, ln_d in (("canonical", 3, 4), ("alt", 10, 11)):
    s = line_of(OUTMAP, ln_g)
    m = re.match(r"\[%s\] gamma-hat ([0-9.]+)\s+sigma_fit ([0-9.]+).*-> sigma_b ([0-9.]+)" % foot, s)
    if not m:
        sys.exit("outcome map line %d did not parse" % ln_g)
    d = re.search(r"distances \(g-1\)/sigma \+([0-9.]+)", line_of(OUTMAP, ln_d))
    if not d:
        sys.exit("outcome map line %d did not parse" % ln_d)
    lab = re.search(r"LABEL: (\w+)", line_of(OUTMAP, ln_g + 3))
    reg[foot] = dict(g=float(m.group(1)), s_fit=float(m.group(2)), s=float(m.group(3)),
                     z=float(d.group(1)), label=lab.group(1) if lab else None)
assert reg["canonical"]["label"] == "UNDECIDED" and reg["alt"]["label"] == "UNDECIDED"

with open(os.path.join(ROOT, RECORD), encoding="utf-8") as f:
    DOI = json.load(f)["doi"]

# ---- 2. pinned numbers, checked against their lines ----------------------------------------
with open(os.path.join(HERE, "gsc1_numbers.json"), encoding="utf-8") as f:
    pinned = json.load(f)["numbers"]
N = {}
for k, e in pinned.items():
    ln = line_of(e["file"], e["line"])
    if e["quote"] not in ln:
        sys.exit("PIN FAILED: %s: quote not on %s:%d" % (k, e["file"], e["line"]))
    if e["value"] not in e["quote"]:
        sys.exit("PIN FAILED: %s: value not inside quote" % k)
    N[k] = e["value"]


def f(k):
    return float(N[k].replace(",", ""))


# ---- 3. figure ---------------------------------------------------------------------------
BLUE, ORANGE, INK, GREY = "#0072B2", "#D55E00", "#1a1a1a", "#6b6b6b"
FOOT = {"canonical": dict(c=BLUE, m="o", dy=+0.17), "alt": dict(c=ORANGE, m="s", dy=-0.17)}
plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "text.color": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})

fig = plt.figure(figsize=(10.5, 9.0), dpi=200)
ax = fig.add_axes([0.27, 0.42, 0.40, 0.385])
XMIN, XMAX = 0.95, 1.25
ax.set_xlim(XMIN, XMAX)

rows = [
    ("Measured, d < 250 pc\n(pre-registered pipeline, %s pairs)" % N["n_pairs_250"], "meas250"),
    ("Measured repeat, 250-500 pc\n(%s pairs)" % N["shell_n"], "shell"),
    ("Newtonian mock skies, no companions\n(injection audit; bar = sky-to-sky sd)", "newton"),
    ("Newton + hidden companions at the\ncatalogue's rates (3 populations)", "comp"),
    ("Boost of the registered size\n(forecast on RV-quiet pairs)", "boost"),
    ("Band that gate G2 requires\n(Arm A, registered)", "g2"),
]
Y = {key: len(rows) - 1 - i for i, (_, key) in enumerate(rows)}
ax.set_ylim(-0.6, len(rows) - 0.4)
ax.set_yticks([Y[k] for _, k in rows])
ax.set_yticklabels([t for t, _ in rows], fontsize=10)

for x in (1.0, 1.05, 1.10, 1.15, 1.20, 1.25):
    if x != 1.0:
        ax.axvline(x, color="#e4e4e4", lw=0.6, zorder=0)
ax.axvline(1.0, color=INK, lw=1.1, zorder=1)
ax.text(1.0, len(rows) - 0.42, "Newton 1.000", ha="center", va="bottom", fontsize=10, color=INK)
for sp in ("top", "right", "left"):
    ax.spines[sp].set_visible(False)
ax.tick_params(axis="y", length=0)
ax.set_xlabel("gamma-hat  (pairs' velocity scale relative to the Newtonian expectation; 1 = Newton)", fontsize=10)

right = {}  # row key -> (canonical text, alt text)

# measured 250 pc
for foot, st in FOOT.items():
    r = reg[foot]
    ax.errorbar(r["g"], Y["meas250"] + st["dy"], xerr=r["s"], fmt=st["m"], color=st["c"], ms=6,
                elinewidth=1.2, capsize=3, zorder=3)
right["meas250"] = ("%.4f ± %.4f  (+%.2f σ vs 1)" % (reg["canonical"]["g"], reg["canonical"]["s"], reg["canonical"]["z"]),
                    "%.4f ± %.4f  (+%.2f σ vs 1)" % (reg["alt"]["g"], reg["alt"]["s"], reg["alt"]["z"]))

# shell
for foot, st, gk, sk, nk in (("canonical", FOOT["canonical"], "shell_can_gamma", "shell_can_sigma", "shell_can_newton_ref"),
                             ("alt", FOOT["alt"], "shell_alt_gamma", "shell_alt_sigma", "shell_alt_newton_ref")):
    ax.errorbar(f(gk), Y["shell"] + st["dy"], xerr=f(sk), fmt=st["m"], color=st["c"], ms=6,
                elinewidth=1.2, capsize=3, zorder=3)
    ax.plot([f(nk)] * 2, [Y["shell"] + st["dy"] - 0.09, Y["shell"] + st["dy"] + 0.09], color=GREY, lw=1.4, zorder=2)
right["shell"] = ("%s ± %s  (Newton ref. %s)" % (N["shell_can_gamma"], N["shell_can_sigma"], N["shell_can_newton_ref"]),
                  "%s ± %s  (Newton ref. %s)" % (N["shell_alt_gamma"], N["shell_alt_sigma"], N["shell_alt_newton_ref"]))

# Newtonian mock skies
for foot, st, mk, sk in (("canonical", FOOT["canonical"], "newton_sky_can", "newton_sky_can_sd"),
                         ("alt", FOOT["alt"], "newton_sky_alt", "newton_sky_alt_sd")):
    y = Y["newton"] + st["dy"]
    ax.plot([f(mk) - f(sk), f(mk) + f(sk)], [y, y], color=st["c"], lw=1.0, ls=(0, (2, 2)), zorder=2)
    ax.plot(f(mk), y, st["m"], mfc="white", mec=st["c"], mew=1.4, ms=6.5, zorder=3)
right["newton"] = ("%s  (sd %s)" % (N["newton_sky_can"], N["newton_sky_can_sd"]),
                   "%s  (sd %s)" % (N["newton_sky_alt"], N["newton_sky_alt_sd"]))

# companions: band from the LO to the central population mean, open marker at P-DR4
for foot, st, lo, mid, hi in (("canonical", FOOT["canonical"], "comp_plo_can", "comp_pdr4_can", "comp_pc_can"),
                              ("alt", FOOT["alt"], "comp_plo_alt", "comp_pdr4_alt", "comp_pc_alt")):
    y = Y["comp"] + st["dy"]
    ax.fill_between([f(lo), f(hi)], y - 0.07, y + 0.07, color=st["c"], alpha=0.30, lw=0, zorder=2)
    ax.plot(f(mid), y, st["m"], mfc="white", mec=st["c"], mew=1.4, ms=6.5, zorder=3)
right["comp"] = ("%s to %s  (DR4-rate %s)" % (N["comp_plo_can"], N["comp_pc_can"], N["comp_pdr4_can"]),
                 "%s to %s  (DR4-rate %s)" % (N["comp_plo_alt"], N["comp_pc_alt"], N["comp_pdr4_alt"]))

# boost on RV-quiet
for foot, st, k in (("canonical", FOOT["canonical"], "boost_quiet_can"), ("alt", FOOT["alt"], "boost_quiet_alt")):
    ax.plot(f(k), Y["boost"] + st["dy"], st["m"], mfc="white", mec=st["c"], mew=1.4, ms=6.5, zorder=3)
right["boost"] = ("%s  (companions: %s)" % (N["boost_quiet_can"], N["comp_quiet_can"]),
                  "%s  (companions: %s)" % (N["boost_quiet_alt"], N["comp_quiet_alt"]))

# G2 band
for foot, st, lo, hi in (("canonical", FOOT["canonical"], "g2_can_lo", "g2_can_hi"),
                         ("alt", FOOT["alt"], "g2_alt_lo", "g2_alt_hi")):
    y = Y["g2"] + st["dy"]
    ax.fill_between([f(lo), f(hi)], y - 0.07, y + 0.07, facecolor="white", edgecolor=st["c"],
                    hatch="////", lw=0.9, zorder=2)
right["g2"] = ("%s to %s" % (N["g2_can_lo"], N["g2_can_hi"]), "%s to %s" % (N["g2_alt_lo"], N["g2_alt_hi"]))

# direct labels at the right, dark text, one line per footing next to its marker
for key, (tc, ta) in right.items():
    for txt, st in ((tc, FOOT["canonical"]), (ta, FOOT["alt"])):
        ax.annotate(txt, xy=(1.0, Y[key] + st["dy"]), xycoords=("axes fraction", "data"),
                    xytext=(10, 0), textcoords="offset points", va="center", ha="left", fontsize=10,
                    color=INK, annotation_clip=False)

# legend (footings), greyscale-safe
from matplotlib.lines import Line2D  # noqa: E402

h = [Line2D([], [], marker="o", color=BLUE, ls="", ms=6, label="canonical footing"),
     Line2D([], [], marker="s", color=ORANGE, ls="", ms=6, label="alt footing"),
     Line2D([], [], marker="o", color=GREY, ls="", ms=6, label="filled = measured (bar = total 1σ)"),
     Line2D([], [], marker="o", mfc="white", mec=GREY, ls="", ms=6, label="open marker / band = prediction"),
     Line2D([], [], marker="|", color=GREY, ls="", ms=9, mew=1.4, label="grey tick = the shell's own Newton reference")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.02, 0.90), frameon=False, fontsize=10, ncol=3,
           handletextpad=0.3, columnspacing=1.6, borderaxespad=0.0)

# title
zlo, zhi = sorted((reg["canonical"]["z"], reg["alt"]["z"]))
fig.text(0.02, 0.975,
         "Gaia DR4 wide binaries: above Newton by %.1f to %.1f σ, the size of a boost,\n"
         "but with the fingerprints of hidden companions.  Label: %s (both footings, never pooled)."
         % (zlo, zhi, reg["canonical"]["label"]),
         ha="left", va="top", fontsize=13, weight="bold", color=INK)

# fingerprint block (post hoc, information only)
import textwrap  # noqa: E402


def pm(v):
    return v.replace("+- ", "± ")


items = [
    "Excess already present at 0.3-2 kAU, where a boost predicts almost none: %s over Newton, against %s from the "
    "acceleration templates (2-30 kAU pool %s). DR4SX1; statistical errors only."
    % (pm(N["fp1_close_excess"].split(" (")[0]), N["fp1_templates"], pm(N["fp1_wide_pool"])),
    "Splits go as companions predict: photometric ridge T1 %s (companions %s, boost %s); core vs tail T4 %s "
    "(companions %s, boost %s); DR3-DR4 motion change T5 %s (companions %s, boost %s). But the close-pair veto split T2 "
    "reads %s (companions %s). DR4TS1: a boost plus companions would read the same."
    % (pm(N["fp2_T1"].replace("DD ", "")), N["fp2_T1_comp"], N["fp2_T1_boost"], pm(N["fp2_T4"].replace("S4 ", "")),
       N["fp2_T4_comp"], N["fp2_T4_boost"], pm(N["fp2_T5"].replace("DD ", "")), N["fp2_T5_comp"], N["fp2_T5_boost"],
       pm(N["fp2_T2close"].replace("DD ", "")), N["fp2_T2close_comp"]),
    "Escape-speed edge: the near sample's edge is lower than the far one's by %s (companions %s, boost %s); "
    "but the edge itself sits %s beyond the central companion model. DR4TS3; found post hoc; the edge depends on the "
    "eccentricity law." % (pm(N["fp3_DE"]), N["fp3_DE_comp"], N["fp3_DE_boost"], N["fp3_E_beyond_C"].replace("sigma", "σ")),
]
fp = ["Fingerprints (post hoc, information only; r_b excess and its differences, d < 250 pc):"]
for n, it in enumerate(items, 1):
    fp += textwrap.wrap(it, 128, initial_indent="%d. " % n, subsequent_indent="    ")
fpt = fig.text(0.02, 0.335, "\n".join(fp), ha="left", va="top", fontsize=10, color=INK, linespacing=1.3)

cap = ("The registered reading sits %s total σ above the three companion populations that match the catalogue's "
       "own veto rates, but those populations are provisional and a velocity-free fit of the companion model did not "
       "fit (%s held-out quantities beyond 3σ), so the audit cannot say what the true population is.  "
       "The epoch radial-velocity veto that could separate the two readings has been pre-registered and not yet "
       "scored; until then the label is UNDECIDED (public note: doi:%s)."
       % (N["comp_shortfall_sigma"], N["tia2_heldout"], DOI))
fig.canvas.draw()
bb = fpt.get_window_extent().transformed(fig.transFigure.inverted())
fig.text(0.02, bb.y0 - 0.02, "\n".join(textwrap.wrap(cap, 125)), ha="left", va="top", fontsize=10, color=INK,
         style="italic", linespacing=1.3)

for ext in ("png", "pdf"):
    fig.savefig(os.path.join(HERE, "gsc1_gamma_summary." + ext), dpi=200)
print("registered", reg)
print("pinned numbers checked:", len(N), " DOI", DOI)

#!/usr/bin/env python3
"""DR4RES1 EARLY NOTE, version 1.1 (owner decision 2026-12-02k): the figures. Called by DR4RES1_early_note.py --figures;
never run on its own. Every plotted value is read by script from the release-folder files (through the facts of the
early note for the fit lines, directly for the cut flow and the catalogue) and written to figN_data.json beside figN.pdf
together with every text string placed in the figure (read back from the figure itself after drawing).

What a figure may show (decision 2026-12-02k item 3): (a) quantities printed in the frozen pipeline's own fit lines for
the catalogue, (b) the cut flow of the primary build as its record gives it, (c) the catalogue's own columns as
distributions. No fitted curve, model expectation, or summary statistic is drawn. Bin edges follow the limits of the
separation and distance cuts named in the cut flow; the number of bins is a plotting choice fixed here (N_SEP, N_DIST,
N_VT), the upper edge of the scaled velocity is the frozen pipeline's own VTCAP.
kappa = 1/2 FITTED; footings never pooled.
"""
import hashlib, importlib.util, json, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIPE = "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"
N_SEP, N_DIST, N_VT = 20, 25, 24
# Okabe-Ito (colour-blind safe)
OI = ["#000000", "#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7", "#F0E442"]
STYLES = ["-", "--", "-.", ":", (0, (5, 1)), (0, (3, 1, 1, 1, 1, 1)), (0, (1, 1))]


def sha_file(rel):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, rel), "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def pipeline_constants():
    """G, MSUN, AU and KAU (= 1e3*AU, the pipeline's own) and VTCAP, imported from the frozen pipeline the way
    build_catalog.py's frozen_cuts does. The module defines constants and functions only at import; its run is
    guarded by if __name__ == '__main__'."""
    spec = importlib.util.spec_from_file_location("wide_binary_pipeline_frozen", os.path.join(ROOT, PIPE))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return dict(G=m.G, MSUN=m.MSUN, AU=m.AU, KAU=m.KAU, VTCAP=m.VTCAP)


def log_edges(lo, hi, n):
    return [lo * (hi / lo) ** (i / n) for i in range(n + 1)]


def lin_edges(lo, hi, n):
    return [lo + (hi - lo) * i / n for i in range(n + 1)]


def cut_limits(cut_flow):
    """(s_lo, s_hi) from the cut named 'A<s<B kAU' and d_hi from 'd<C', read from the build record's cut names."""
    s_lo = s_hi = d_hi = None
    for name, _ in cut_flow:
        m = re.fullmatch(r"(\d+(?:\.\d+)?)<s<(\d+(?:\.\d+)?) kAU", name)
        if m:
            s_lo, s_hi = float(m.group(1)), float(m.group(2))
        m = re.fullmatch(r"d<(\d+(?:\.\d+)?)", name)
        if m:
            d_hi = float(m.group(1))
    if None in (s_lo, s_hi, d_hi):
        raise ValueError("the cut flow names no separation or distance cut")
    return s_lo, s_hi, d_hi


def read_cut_flow(rel):
    txt = "\n".join(l for l in open(os.path.join(ROOT, rel), encoding="utf-8").read().splitlines() if not l.startswith("DP9:"))
    return json.loads(txt)["cut_flow"]


def _style():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8,
                         "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7, "pdf.fonttype": 42,
                         "axes.unicode_minus": False, "axes.spines.top": False, "axes.spines.right": False,
                         "svg.hashsalt": "DR4RES1", "path.simplify": False})
    return plt


NUMERIC_TICK = re.compile(r"^[\s$]*(?:\\mathdefault\{)?[-+]?[0-9.,]*(?:\\times)?\s*(?:10\^\{[-+]?\d+\})?\}?[\s$]*$")


def _texts(fig, plt):
    """every non-empty text string in the figure, read back from the drawn figure; split into numeric tick labels and
    all other text."""
    import matplotlib.text as mt
    fig.canvas.draw()
    ticks, texts = [], []
    for t in fig.findobj(mt.Text):
        s = t.get_text()
        if not s.strip() or not t.get_visible():
            continue
        (ticks if NUMERIC_TICK.match(s) else texts).append(s)
    return sorted(ticks), sorted(texts)


def _save(fig, plt, out_dir, stem, plotted, sources, watermark):
    if watermark:
        fig.text(0.5, 0.5, watermark, ha="center", va="center", rotation=30, color="#D55E00", alpha=0.35, fontsize=13, weight="bold")
    ticks, texts = _texts(fig, plt)
    pdf = os.path.join(out_dir, stem + ".pdf")
    fig.savefig(pdf, format="pdf", metadata={"CreationDate": None, "ModDate": None, "Creator": "DR4RES1_early_figures.py", "Producer": None})
    plt.close(fig)
    data = dict(figure=stem + ".pdf", figure_sha256=hashlib.sha256(open(pdf, "rb").read()).hexdigest(),
                sources=[dict(file=r, sha256=sha_file(r)) for r in sources], plotted=plotted, texts=texts, tick_labels=ticks)
    num = re.search(r"fig(\d+)", stem).group(1)
    dp = os.path.join(out_dir, f"fig{num}_data.json")
    json.dump(data, open(dp, "w", encoding="utf-8"), indent=1, ensure_ascii=False, sort_keys=True)
    return pdf, dp


def make_figures(out_dir, src, F, watermark=None):
    """src: the early note's source paths (repo-relative); F: its Facts (fit-line facts fig.* and proj.* must exist).
    Returns [(figure path, data path)]."""
    plt = _style()
    os.makedirs(out_dir, exist_ok=True)
    v = lambda fid: F.d[fid]["value"]
    res = []

    # ------------------------------------------------ fig 1: the fit per footing
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.2), sharey=True)
    plotted = {}
    allv = []
    for ax, f in zip(axes, ("canonical", "alt")):
        refs = [(f"Newton {v(f'fig.{f}.newton')}", v(f"fig.{f}.newton")),
                (f"{v(f'fig.{f}.amdt10')} anchor {v(f'fig.{f}.a_can')} (canonical)", v(f"fig.{f}.a_can")),
                (f"{v(f'fig.{f}.amdt10')} anchor {v(f'fig.{f}.a_cantop')} (canonical top)", v(f"fig.{f}.a_cantop")),
                (f"{v(f'fig.{f}.amdt10')} anchor {v(f'fig.{f}.a_alt')} (alt)", v(f"fig.{f}.a_alt")),
                (f"{v(f'fig.{f}.amdt10')} anchor {v(f'fig.{f}.a_alttop')} (alt top)", v(f"fig.{f}.a_alttop")),
                (f"quoted threshold {v(f'fig.{f}.thr_b')} ({v(f'fig.{f}.thr_b_amdt')})", v(f"fig.{f}.thr_b")),
                (f"quoted threshold {v(f'fig.{f}.thr_a')} ({v(f'fig.{f}.thr_a_amdt')})", v(f"fig.{f}.thr_a"))]
        g, s = v(f"fit.{f}.g"), v(f"fit.{f}.s")
        for i, (lab, val) in enumerate(refs):
            ax.axhline(float(val), color=OI[i % 7] if i else "#555555", lw=0.8, ls=STYLES[i % 7], label=lab, zorder=1)
        ax.errorbar([0.0], [float(g)], yerr=[float(s)], fmt="o", color=OI[4], ms=5, capsize=4, elinewidth=1.3, zorder=3)
        ax.set_xlim(-1, 1)
        ax.set_xticks([])
        ax.set_title(f"{f} footing\ngamma_inf = {g} ± {s} (fit line)")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.04), ncol=1, frameon=False)
        plotted[f] = dict(gamma_inf=float(g), gamma_inf_text=g, sigma_fit=float(s), sigma_fit_text=s,
                          ref_lines=[dict(name=lab, value=float(val), value_text=val) for lab, val in refs])
        allv += [float(g) - float(s), float(g) + float(s)] + [float(x) for _, x in refs]
    axes[0].set_ylabel("gamma_inf (fit line of the frozen pipeline)")
    pad = 0.04 * (max(allv) - min(allv))
    axes[0].set_ylim(min(allv) - pad, max(allv) + pad)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.40, wspace=0.12)
    res.append(_save(fig, plt, out_dir, "fig1_fit_per_footing", plotted, [src["fit"]], watermark))

    # ------------------------------------------------ fig 2: the two projections per footing
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.9), sharey=True)
    plotted = {}
    for ax, f in zip(axes, ("canonical", "alt")):
        rows = []
        for x, (k, name) in enumerate((("par", "proj-PARALLEL"), ("perp", "proj-PERPENDICULAR"))):
            g, s = v(f"proj.{f}.{k}.g"), v(f"proj.{f}.{k}.s")
            ax.errorbar([x], [float(g)], yerr=[float(s)], fmt="o", color=OI[4] if k == "par" else OI[5], ms=5, capsize=4, elinewidth=1.3)
            ax.annotate(f"{g} ± {s}", (x, float(g)), xytext=(8, 0), textcoords="offset points", va="center", fontsize=7)
            rows.append(dict(projection=name, gamma_inf=float(g), gamma_inf_text=g, sigma_fit=float(s), sigma_fit_text=s))
        ax.set_xlim(-0.5, 1.9)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["proj-PARALLEL", "proj-PERPENDICULAR"])
        ax.set_title(f"{f} footing")
        plotted[f] = rows
    axes[0].set_ylabel("gamma_inf (fit line of the frozen pipeline)")
    fig.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.12, wspace=0.12)
    res.append(_save(fig, plt, out_dir, "fig2_projections", plotted, [src["fit"]], watermark))

    # ------------------------------------------------ fig 3: the cut flow of the primary build
    cf = read_cut_flow(src["build"])
    fig, ax = plt.subplots(figsize=(7.0, 4.0))
    names, counts = [c[0] for c in cf], [c[1] for c in cf]
    y = list(range(len(cf)))[::-1]
    ax.barh(y, counts, color=OI[2], edgecolor=OI[4], lw=0.6, height=0.7)
    ax.set_xscale("log")
    ax.set_yticks(y)
    ax.set_yticklabels(names)
    for yi, c in zip(y, counts):
        ax.annotate(str(c), (c, yi), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7)
    ax.set_xlim(min(counts) / 2, max(counts) * 4)
    ax.set_xlabel("pairs remaining after the cut (logarithmic axis)")
    ax.set_title("cut flow of the primary build, in the order of the build record")
    fig.subplots_adjust(left=0.27, right=0.97, top=0.92, bottom=0.12)
    res.append(_save(fig, plt, out_dir, "fig3_cut_flow", dict(cut_flow=[[n, c] for n, c in cf]), [src["build"]], watermark))

    # ------------------------------------------------ fig 4: the catalogue's own columns as distributions
    import csv
    import numpy as np
    from matplotlib.colors import LogNorm
    C = pipeline_constants()
    rows = list(csv.DictReader(open(os.path.join(ROOT, src["csv"]), encoding="utf-8")))
    sep = np.array([float(r["sep_kAU"]) for r in rows])
    dpc = np.array([float(r["d_pc"]) for r in rows])
    s_m = sep * C["KAU"]
    vp = np.array([float(r["v_perp_kms"]) for r in rows]) * 1e3
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    vt = vp / np.sqrt(C["G"] * Mt * C["MSUN"] / s_m)          # the pipeline's own expression (ingest_csv)
    s_lo, s_hi, d_hi = cut_limits(cf)
    es, ed, ev = log_edges(s_lo, s_hi, N_SEP), lin_edges(0.0, d_hi, N_DIST), lin_edges(0.0, C["VTCAP"], N_VT)
    outside = int(np.sum((sep < es[0]) | (sep > es[-1]) | (dpc < ed[0]) | (dpc > ed[-1]) | (vt < ev[0]) | (vt > ev[-1])))
    if outside:
        raise ValueError(f"{outside} catalogue rows fall outside the histogram edges; refusing to drop them silently")
    hs, _ = np.histogram(sep, bins=np.array(es))
    hd, _ = np.histogram(dpc, bins=np.array(ed))
    h2, _, _ = np.histogram2d(sep, vt, bins=[np.array(es), np.array(ev)])
    from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter
    def plain_log(ax):                                   # tick labels as plain numbers on a logarithmic separation axis
        ax.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 3.0, 5.0)))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}"))
        ax.xaxis.set_minor_formatter(NullFormatter())
    fig = plt.figure(figsize=(7.0, 6.2))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.25], hspace=0.42, wspace=0.28)
    a1, a2, a3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])
    a1.stairs(hs, es, fill=True, color=OI[2], edgecolor=OI[4])
    a1.set_xscale("log")
    plain_log(a1)
    a1.set_xlabel("projected separation sep_kAU (kAU, logarithmic bins)")
    a1.set_ylabel("pairs per bin")
    a1.set_title("(a) projected separation")
    a2.stairs(hd, ed, fill=True, color=OI[2], edgecolor=OI[4])
    a2.set_xlabel("distance d_pc (pc)")
    a2.set_ylabel("pairs per bin")
    a2.set_title("(b) distance")
    Hm = np.ma.masked_equal(h2.T, 0)
    pm = a3.pcolormesh(np.array(es), np.array(ev), Hm, cmap="viridis", norm=LogNorm(vmin=1, vmax=max(1.0, float(h2.max()))), shading="flat")
    a3.set_xscale("log")
    plain_log(a3)
    a3.set_xlabel("projected separation sep_kAU (kAU, logarithmic bins)")
    a3.set_ylabel("v_perp / v_c,  v_c = sqrt(G (M1 + M2) / s)")
    a3.set_title("(c) scaled velocity against projected separation (pairs per cell; empty cells blank)")
    cb = fig.colorbar(pm, ax=a3, pad=0.015)
    cb.set_label("pairs per cell")
    fig.subplots_adjust(left=0.09, right=0.99, top=0.95, bottom=0.08)
    plotted = dict(sep_kAU=dict(edges=es, counts=[int(x) for x in hs]), d_pc=dict(edges=ed, counts=[int(x) for x in hd]),
                   vt_vs_sep=dict(sep_edges=es, vt_edges=ev, counts=[[int(x) for x in row] for row in h2]),
                   constants=dict(G=C["G"], MSUN=C["MSUN"], AU=C["AU"], KAU=C["KAU"], VTCAP=C["VTCAP"], from_file=PIPE),
                   rows=len(rows))
    res.append(_save(fig, plt, out_dir, "fig4_catalogue", plotted, [src["csv"], src["build"], PIPE], watermark))
    return res

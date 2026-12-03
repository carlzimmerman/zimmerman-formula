"""Reproduce the D0 clock-rate and phase bounds on three Milky Way curves."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
DR4 = ROOT / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way"
C = 299792.458  # km/s
L_KPC = 12.0
LIGHT_MYR = L_KPC * 3.085677581491367e16 / C / (365.25 * 86400 * 1e6)
KFILE = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
FFILE = ROOT / "closure_2026_11_07/F1A_primary_cmb_audit/f1a.json"


def weights(radius):
    """Integral of each log-radius interpolation basis function on [8,20]."""
    x = np.log(radius)
    lo, hi = np.log([8.0, 20.0])
    assert x[0] <= lo < hi <= x[-1] and np.all(np.diff(x) > 0)
    w = np.zeros(len(x))
    for j, (l, r) in enumerate(zip(x[:-1], x[1:])):
        a, b = max(l, lo), min(r, hi)
        if a < b:
            right = (b - a) * ((a - l) + (b - l)) / (2 * (r - l))
            w[j] += b - a - right
            w[j + 1] += right
    assert np.all(w >= 0) and math.isclose(sum(w), math.log(2.5), rel_tol=2e-15)
    return w


def assess_work(radius, speed):
    w = weights(radius)
    work = float(w @ speed**2)
    nodes = np.r_[8, radius[(radius > 8) & (radius < 20)], 20]
    vals = np.interp(np.log(nodes), np.log(radius), speed**2)
    assert math.isclose(work, sum(np.diff(np.log(nodes)) * (vals[:-1] + vals[1:]) / 2),
                        rel_tol=1e-15)
    return w, work


def survey_inputs():
    curves, files = {}, []
    for name, table in [("Eilers", "eilers2019"), ("Ou", "ou2024")]:
        path = ROOT / f"real_research/data/mw_rc_{table}_table1.tsv"
        files.append(path)
        rows = list(csv.DictReader((l for l in path.read_text().splitlines()
                                   if not l.startswith("#")), delimiter="\t"))
        r, v, sm, sp = [np.array([float(row[k]) for row in rows])
                        for k in ("R_kpc", "vc_kms", "sig_minus", "sig_plus")]
        w, work = assess_work(r, v)
        curves[name] = dict(work=work, used_bins=int((w > 0).sum()),
                            coherent_5pct_low=float(w @ (.95 * v)**2),
                            coherent_5pct_high=float(w @ (1.05 * v)**2),
                            coherent_low_with_random=float(w @ (.95 * v - sm)**2),
                            coherent_high_with_random=float(w @ (1.05 * v + sp)**2))

    for kind, folder in [("DR4", "frozen"), ("DR4_scale_length_diagnostic", "diag_h_fit_lt_34p5"),
                         ("DR4_single_candidate_diagnostic", "a2_7_single")]:
        path = DR4 / folder / "sb1_dr4_mwb1.json"
        files.append(path)
        tab = json.loads(path.read_text())["curve"]
        r, v, sd = [np.asarray(tab[k]) for k in ("R", "V", "sigma_stat")]
        w, work = assess_work(r, v)
        cor = tab["norm_frac"] * v
        cov = np.diag(sd**2) + np.outer(cor, cor)
        grad = 2 * w * v
        sd_work = math.sqrt(grad @ cov @ grad)
        curves[kind] = dict(work=work, used_bins=int((w > 0).sum()),
                            measurement_sd_linear=sd_work, work_minus_2sd=work - 2 * sd_work,
                            work_plus_2sd=work + 2 * sd_work)
    return curves, files


def clock_parameters(foot, kr, ft):
    pole = 1 / math.sqrt(kr["footings"][foot]["D0"]["lam"])
    mu = kr["footings"][foot]["D0"]["mu"]
    i0 = 3 * (100 / C)**2 * ft[foot]["best_B2"]["oc"]
    zeta = i0 / (2 * mu**2)
    h = math.hypot(pole, zeta)
    pole_gap = pole**3 / (h * (h + zeta))
    qcap = 1 + pole
    qcos = qcap - pole_gap
    work_cap = C**2 * math.log1p(pole_gap / qcos)
    return dict(pole=pole, zeta=zeta, qcap=qcap, qcos=qcos, work_cap=work_cap)


def bounds(work, cfg):
    pole, zeta, qcap, qcos = [cfg[k] for k in ("pole", "zeta", "qcap", "qcos")]
    log_gmin = (work - cfg["work_cap"]) / C**2
    assert log_gmin > 0
    critical = C * math.sqrt(-math.expm1(-2 * log_gmin))
    # Invert the kinetic law at Q_out = Qcap exp(-W/c²), for an aligned inner ring.
    cap_distance = -qcap * math.expm1(-work / C**2)
    q = pole - cap_distance
    ratio = q * pole / (zeta * math.sqrt(cap_distance * (2 * pole - cap_distance)))
    inverse = (ratio * zeta) / math.hypot(1.0, ratio * zeta / pole)
    assert math.isclose(math.log1p((pole-inverse)/(1+inverse))*C**2, work, rel_tol=2e-12)
    # The tabulated v_c² is positive, so N >= N_inner along the static radial path.
    # The optical light time is at most L/(c N_inner) under the proper-length assumption.
    optical_upper_myr = LIGHT_MYR * math.exp(work / C**2)
    out = dict(v_inner_infimum_kms=critical, outer_aligned_charge_max_ratio=ratio,
               optical_upper_oneway_Myr=optical_upper_myr, limits={})
    for vbound in (0, 100, 200, 250):
        beta = vbound / C
        log_g = -0.5 * math.log1p(-beta**2)
        # qdot_outer >= b = Qcos; qdot_inner <= a. Avoid subtracting O(1) numbers.
        if log_gmin <= log_g:
            out["limits"][str(vbound)] = None
            continue
        gap = -qcos * math.expm1(log_g - log_gmin)
        val = dict(rate_gap=gap, causal_Myr=qcos * 2 * optical_upper_myr / gap)
        if vbound > 0:
            val["spatial_Myr"] = 2 * LIGHT_MYR * qcap * math.exp(log_g) * beta / gap
        out["limits"][str(vbound)] = val
    return out


def main(path):
    curves, files = survey_inputs()
    kr, ft = (json.loads(p.read_text()) for p in (KFILE, FFILE))
    configs = {foot: clock_parameters(foot, kr, ft) for foot in ("canonical", "alt")}
    for data in curves.values():
        data["bounds"] = {foot: {tag: bounds(value, cfg) for tag, value in data.items()
                                  if tag != "used_bins"} for foot, cfg in configs.items()}
    inputs = [*files, KFILE, FFILE, Path(__file__).resolve()]
    doc = dict(radius_kpc=[8, 20], assumed_proper_path_kpc=L_KPC,
               assumed_proper_length_over_c_Myr=LIGHT_MYR, clocks=configs, curves=curves,
               input_sha256={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
                             for p in inputs})
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(doc, indent=2, allow_nan=False) + "\n")
    for name, data in curves.items():
        b = data["bounds"]["canonical"]["work"]
        print(name, f"W={data['work']:.2f}, vmin={b['v_inner_infimum_kms']:.2f}, "
              f"Dout/Dcos<{b['outer_aligned_charge_max_ratio']:.6f}")


if __name__ == "__main__":
    main(Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "phase_run/results.json")

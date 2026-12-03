"""Reconstruct PRIYA's two derived linear-power coordinates from its public weighted FPS chain."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.interpolate import CubicSpline, RectBivariateSpline
from scipy.spatial import ConvexHull
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
CHAIN_SHA = "d9737a6fade480a303beb8914dd9f8f747ead8ab2320a64ee5e8aecf04aa02eb"
PIVOT = 0.05 * (
    2 * np.pi / 0.4
)  # author converts Ap to As at k=.05 using (.4/2pi)^(ns-1)
AS = 2e-9
HS = np.linspace(0.65, 0.75, 9)
OMS = np.linspace(0.14, 0.146, 9)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def native(binary, work, h, om, amplitude=AS, ns=1, pivot=PIVOT):
    work.mkdir()
    H = 100 * np.sqrt(om * 4**3 + h * h - om)
    kp = 0.009 * H / 4
    options = dict(
        output="mPk",
        h=h,
        Omega_b=0.0486,
        Omega_cdm=om / h**2 - 0.0486,
        N_ur=3.046,
        T_cmb=2.7255,
        YHe=0.245,
        A_s=amplitude,
        n_s=ns,
        k_pivot=pivot,
        z_pk=3,
        k_per_decade_for_pk=200,
        root=str(work / "p_"),
        tol_perturbations_integration=2e-7,
    )
    options["P_k_max_1/Mpc"] = 2.0
    ini = work / "input.ini"
    ini.write_text("".join(f"{k} = {v}\n" for k, v in options.items()))
    env = {k: v for k, v in os.environ.items() if not k.startswith("EVEN_")}
    env["OMP_NUM_THREADS"] = "1"
    env["VECLIB_MAXIMUM_THREADS"] = "1"
    r = subprocess.run(
        [str(binary), str(ini)], cwd=work, env=env, capture_output=True, text=True
    )
    if r.returncode:
        raise RuntimeError(r.stdout + r.stderr)
    a = np.loadtxt(next(work.glob("*pk.dat")))
    x = np.log(kp)
    sp = CubicSpline(np.log(h * a[:, 0]), np.log(a[:, 1] / h**3))
    assert sp.x[0] < x - 0.08 < x + 0.08 < sp.x[-1]
    return [
        kp,
        kp**3 * np.exp(sp(x)) / (2 * np.pi**2),
        *[(sp(x + width) - sp(x - width)) / (2 * width) for width in [0.02, 0.04, 0.08]],
        (sp(x + np.log1p(0.001)) - sp(x)) / np.log1p(0.001),
    ]


def weighted(v, w, q):
    order = np.argsort(v)
    x = v[order]
    wt = w[order]
    return np.interp(q, (np.cumsum(wt) - wt / 2) / sum(wt), x)


def hdi_and_mode(v, w):
    order = np.argsort(v)
    x = v[order]
    wt = w[order]
    cum = np.cumsum(wt) / w.sum()

    def shortest(probability):
        start = np.r_[0.0, cum[cum < 1 - probability]]
        left = np.interp(start, cum, x)
        right = np.interp(start + probability, cum, x)
        i = np.argmin(right - left)
        return [left[i], right[i]]

    h, edge = np.histogram(v, weights=w, bins=450)
    width = edge[1] - edge[0]
    sd = np.sqrt(np.average((v - np.average(v, weights=w)) ** 2, weights=w))
    sm = gaussian_filter1d(h, 0.14 * sd / width)
    return {
        "shortest_68": shortest(0.68),
        "shortest_95": shortest(0.95),
        "smoothed_mode": (edge[np.argmax(sm)] + edge[np.argmax(sm) + 1]) / 2,
    }


def stats(values, w):
    mean = np.average(values, axis=0, weights=w)
    cov = np.cov(values.T, aweights=w, ddof=0)
    s = np.sqrt(np.diag(cov))
    return {
        "mean": mean.tolist(),
        "sd": s.tolist(),
        "correlation": cov[0, 1] / np.prod(s),
        "marginal_density_intervals": [hdi_and_mode(v, w) for v in values.T],
        "quantiles_025_16_50_84_975": [
            weighted(vals, w, [0.025, 0.16, 0.5, 0.84, 0.975]).tolist()
            for vals in values.T
        ],
    }


def empirical(x, w, point):
    mean = np.average(x, axis=0, weights=w)
    cov = np.cov(x.T, aweights=w, ddof=0)
    p = point - mean
    dx = x - mean
    direction = np.linalg.solve(cov, p)
    radii = np.einsum("ij,ij->i", dx, np.linalg.solve(cov, dx.T).T)
    point_r2 = float(p @ direction)
    edges = weighted(radii, w, [0.68, 0.95, 0.99, 0.999])
    outside = radii >= point_r2
    # Projection gives a separating half-plane iff max observed projection < prediction.
    projection = dx @ direction
    outer = projection >= point_r2
    std = np.sqrt(np.diag(cov))
    hull = ConvexHull(dx / std)
    sep = np.max(hull.equations[:, :2] @ (p / std) + hull.equations[:, 2])
    return dict(
        point=point.tolist(),
        r2=point_r2,
        empirical_r2_at_68_95_99_999=edges.tolist(),
        fraction_weight_at_least_r2=float(w[outside].sum() / w.sum()),
        rows_at_least_r2=int(outside.sum()),
        fraction_weight_beyond_directional_plane=float(w[outer].sum() / w.sum()),
        rows_beyond_plane=int(outer.sum()),
        max_data_over_target_projection=float(projection.max() / point_r2),
        outside_sample_convex_hull=bool(sep > 0),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("chain", type=Path)
    ap.add_argument("progress", type=Path)
    ap.add_argument("native_class", type=Path)
    ap.add_argument("--out", type=Path, default=HERE / "results.json")
    args = ap.parse_args()
    assert sha(args.chain) == CHAIN_SHA
    a = np.genfromtxt(args.chain, names=True)
    required = ["weight", "ns", "Ap", "hub", "omegamh2", "minuslogpost"]
    assert all(v in a.dtype.names for v in required)
    assert (
        len(a) == 133840
        and sha(args.progress)
        == "81bc8ab7798fc6b1a198af55801a2004b5ae099a8a04b9c0896498b5f0bcd507"
    )
    nn, gr = np.loadtxt(args.progress, usecols=(0, 3)).T
    burn = round(len(a) * nn[np.flatnonzero(gr < 1)[0]] / nn[-1])
    assert burn == 6720
    a = a[burn:]
    w = a["weight"]
    assert np.min(w) > 0
    binary = args.native_class.resolve()
    fits = json.loads((HERE.parent / "results.json").read_text())
    keynames = [
        "canonical_dust_400",
        "canonical_wave_400",
        "alt_dust_400",
        "alt_wave_400",
    ]
    points = {
        t: np.array([fits[t]["amplitude"], fits[t]["secants"]["0.04"]])
        for t in keynames
    }
    assert (
        0.65 <= min(a["hub"]) <= max(a["hub"]) <= 0.75
        and 0.14 <= min(a["omegamh2"]) <= max(a["omegamh2"]) <= 0.146
    )
    with tempfile.TemporaryDirectory(prefix="priya-grid-") as tmp:
        work = Path(tmp)
        inds = [(i, j) for i in range(len(HS)) for j in range(len(OMS))]
        with ThreadPoolExecutor(max_workers=4) as ex:
            grid = np.array(
                list(
                    ex.map(
                        lambda ij: native(
                            binary, work / f"{ij[0]}_{ij[1]}", HS[ij[0]], OMS[ij[1]]
                        ),
                        inds,
                    )
                )
            ).reshape(len(HS), len(OMS), 6)
        probes = np.array([1097, 47711, 105739])
        direct = []
        for ix in probes:
            row = a[ix]
            scalar_amplitude = row["Ap"] * (0.4 / (2 * np.pi)) ** (row["ns"] - 1)
            sample = native(
                binary,
                work / f"probe_{ix}",
                row["hub"],
                row["omegamh2"],
                scalar_amplitude,
                row["ns"],
                0.05,
            )
            direct.append([sample[1], sample[5]])

    def recover(stride=1, col=5):
        def interp(i):
            return RectBivariateSpline(
                HS[::stride], OMS[::stride], grid[::stride, ::stride, i]
            ).ev(a["hub"], a["omegamh2"])

        kp = interp(0)
        return np.c_[
            interp(1) * a["Ap"] / AS * (kp / PIVOT) ** (a["ns"] - 1),
            interp(col) + a["ns"] - 1,
        ]

    x = recover()
    coarse = recover(stride=2)
    err = np.max(abs(x - coarse), axis=0)
    assert err[0] < 1e-4 and err[1] < 0.004
    probe_deviation = np.abs(np.array(direct) - x[probes])
    assert (
        probe_deviation.max(axis=0)[0] < 1e-4 and probe_deviation.max(axis=0)[1] < 0.004
    )
    results = dict(
        repository_commit="11c02580ed4c53bef93aabf683b3f3e793c4ac2a",
        chain_sha256=sha(args.chain),
        native_class_sha256=sha(binary),
        fixed_points_sha256=sha(HERE.parent / "results.json"),
        original_rows=133840,
        discarded_rows=burn,
        retained_rows=len(w),
        progress_sha256=sha(args.progress),
        sum_weights=float(sum(w)),
        weights_Kish_ignoring_autocorrelation=float(w.sum() ** 2 / (w @ w)),
        derived_method=dict(
            h_grid=HS.tolist(),
            omega_m_grid=OMS.tolist(),
            fixed_Omega_b=0.0486,
            YHe=0.245,
            N_ur=3.046,
            amplitude_pivot_Mpc_inv=PIVOT,
            direct_class_rows_after_burn=probes.tolist(),
            direct_class_abs_errors=probe_deviation.tolist(),
            slope_fractional_forward_step=0.001,
            stable_comparison_log_halfwidth=0.04,
            five_by_five_vs_nine_by_nine_max_abs=err.tolist(),
            secant_halfwidth_02_vs_08_max_abs=np.max(
                abs(recover(col=2) - recover(col=4)), axis=0
            ).tolist(),
        ),
        published_map_and_68_intervals=[
            [0.302, 0.302 - 0.027, 0.302 + 0.024],
            [-2.264, -2.264 - 0.018, -2.264 + 0.026],
        ],
        published_rho=0.42,
        whole_chain=stats(x, w),
        thin_40=stats(
            x[np.searchsorted(np.cumsum(w), np.arange(40, w.sum(), 40))],
            np.ones(len(np.arange(40, w.sum(), 40))),
        ),
        smoothed_slope_summary=stats(recover(col=3), w),
        highest_joint_sample_coordinates=x[np.argmin(a["minuslogpost"])].tolist(),
        fixed_coordinates={k: empirical(x, w, v) for k, v in points.items()},
        matched_smooth_slopes={
            k: empirical(recover(col=3), w, v) for k, v in points.items()
        },
        raw_fixed_slope={
            k: empirical(x, w, np.array([v[0], fits[k]["slope"]]))
            for k, v in points.items()
        },
        drop_first_20pct_rows={
            "summary": stats(x[len(w) // 5 :], w[len(w) // 5 :]),
            "fixed_wave": empirical(
                x[len(w) // 5 :], w[len(w) // 5 :], points["canonical_wave_400"]
            ),
        },
        contiguous_quarters=[
            dict(
                summary=stats(x[ix], w[ix]),
                wave=empirical(x[ix], w[ix], points["canonical_wave_400"]),
            )
            for ix in np.array_split(np.arange(len(w)), 4)
        ],
    )
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    print(
        json.dumps(
            {
                k: results[k]
                for k in ["whole_chain", "fixed_coordinates", "derived_method"]
            }
        )
    )


if __name__ == "__main__":
    main()

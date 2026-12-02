"""Reproduce the covariant scalar-core interference tests. Run from any cwd."""
from fractions import Fraction as F
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
KR1 = ROOT / "closure_2026_11_08/KR1_running_k_mass/kr1.json"
MEMBER = json.loads(KR1.read_text())["footings"]["canonical"]["D0"]


def exact_currents():
    # Two future plane waves at relative phase pi; momentum of the first is zero.
    b = F(4, 5)
    j0 = (1 - b) * (1 - b * F(5, 3))
    jx = -(1 - b) * b * F(4, 3)
    norm = jx**2 - j0**2
    assert norm > 0
    # Three future waves in an even standing pattern.
    b, k, omega = F(9, 10), F(3, 4), F(5, 4)
    assert omega**2 - k**2 == 1
    margin = 1 - (b * k)**2
    final = (1 - b) * (1 - omega * b)
    mean = 1 + omega * b**2 / 2
    assert margin > 0 and final == -F(1, 80) and mean == F(241, 160)
    return {"two_wave_j0_jx_norm": list(map(str, [j0, jx, norm])),
            "three_wave_min_initial_timelike_margin_bound": str(margin),
            "three_wave_final_j0": str(final), "three_wave_mean_j0": str(mean)}


def clock_rate(eta):
    q = np.ones_like(eta)
    for _ in range(5):
        z = eta * q
        q = 1 + z / np.sqrt(1 + MEMBER["lam"] * z**2)
    return q


def evolve(cells, g, matched=False):
    # Natural units m=1, spatial period 2pi/k, field rescaled by epsilon.
    k, omega, b = 0.75, 1.25, 0.9
    x = 2 * np.pi * np.arange(cells) / cells
    field = 1 - 1j * b * np.cos(x)
    velocity = -1j - omega * b * np.cos(x)
    final_time = 2 * np.pi
    if matched:
        k = np.sqrt(15)
        field = np.ones(cells, dtype=complex)
        velocity = -1j * clock_rate(g) + 1.5 * np.cos(x)
        final_time = np.pi / 2
    spatial_modes = k * np.fft.fftfreq(cells, d=1 / cells)

    def rhs(t, state):
        field, velocity = np.split(state, 2)
        eta = g * np.abs(field)**2
        q = clock_rate(eta)
        laplacian = np.fft.ifft(-spatial_modes**2 * np.fft.fft(field))
        return np.concatenate((velocity, laplacian - q**2 * field))

    times = np.linspace(0, final_time, 201)
    sol = solve_ivp(rhs, (0, times[-1]), np.r_[field, velocity], t_eval=times,
                    method="DOP853", atol=1e-13, rtol=2e-12,
                    max_step=2 / np.hypot(1, max(abs(spatial_modes))))
    assert sol.success
    field, velocity = np.split(sol.y, 2)
    gradient = np.fft.ifft(1j * spatial_modes[:, None] * np.fft.fft(field, axis=0), axis=0)
    j0 = -(field.conj() * velocity).imag
    jx = (field.conj() * gradient).imag
    mean = j0.mean(axis=0)
    drift = np.max(np.abs(mean - mean[0]))
    assert np.all(j0[:, 0] > np.abs(jx[:, 0]))
    assert j0[0, -1] < (-0.49 if matched else -0.012) and abs(jx[0, -1]) < 2e-12
    assert np.min(abs(field)) > (0.62 if matched else 0.09) and drift < 1e-10
    if g == 0:
        assert abs(j0[0, -1] + (1/2 if matched else 1/80)) < 1e-10
    return {"initial_data": "matched_rest_clock" if matched else "positive_frequency_seeds",
            "cells": cells, "epsilon_squared_over_2mu_squared": g,
            "final_j0_at_origin": float(j0[0, -1]), "final_jx_at_origin": float(jx[0, -1]),
            "minimum_sampled_amplitude": float(np.min(abs(field))),
            "maximum_absolute_mean_charge_drift": float(drift)}


if __name__ == "__main__":
    runs = [evolve(n, g, matched) for matched in (False, True)
            for g in (0, 1e-5, 1e-4) for n in (32, 64)]
    for coarse, fine in zip(runs[::2], runs[1::2]):
        assert abs(coarse["final_j0_at_origin"] - fine["final_j0_at_origin"]) < 1e-9
    print(json.dumps({"native_kr1_json_sha256": hashlib.sha256(KR1.read_bytes()).hexdigest(),
                      "mu_Mpc_inverse": MEMBER["mu"], "lambda": MEMBER["lam"],
                      "normalized_charge_units": "epsilon^2; m=1",
                      "exact": exact_currents(), "periodic_1d": runs}, indent=2))

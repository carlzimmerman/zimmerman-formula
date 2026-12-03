"""Regulated frame, constant-gradient principal symbol, and SPARC interval."""
import hashlib
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvals
from scipy.special import betainc


ROOT = Path(__file__).resolve().parents[5]
H = Q(1, 10**8)
ETA = H**3
B = 1 - H / 2
C0 = H + 2 * B * ETA
C2 = H / (1 - 2 * H)
EPS = 1e-10
T = 1e-3
h, b, eta, c2 = map(float, (H, B, ETA, C2))


def native_flux(x):
    return x**2 / (1 + x)


def native_slope(x):
    return x * (2 + x) / (1 + x)**2


def smooth(s):
    return s**4 * (35 - 84*s + 70*s**2 - 20*s**3)


def bump_weight(x):
    if x <= EPS:
        return 1.
    if x >= 2 * EPS:
        return 0.
    return smooth(2 - x / EPS)


def first_area(x):
    # Integrate on the scale epsilon so tiny areas are resolved in double.
    end = min(x / EPS, 2)
    return EPS * quad(lambda z: bump_weight(EPS*z) * (1 - eta - native_slope(EPS*z)),
                      0, end, points=[1] if end > 1 else None, epsabs=1e-14)[0]


M = first_area(2 * EPS)


def flux(x):
    if x <= EPS:
        return (1 - eta) * x
    if x >= T:
        return native_flux(x)
    s = np.clip(2*x/T - 1, 0, 1)
    return native_flux(x) + first_area(x) - M*betainc(5, 5, s)


def susceptibility(x):
    # Transverse and longitudinal decrements 1-F/x, 1-F', with stable
    # evaluation near the origin and above the splice.
    if x <= EPS:
        return eta, eta
    if x >= T:
        return 1/(1+x), 1/(1+x)**2
    w = bump_weight(x)
    s = np.clip(2*x/T - 1, 0, 1)
    compensate = 2*M/T * 630 * (s*(1-s))**4
    parallel = w*eta + (1-w)/(1+x)**2 + compensate
    return 1 - flux(x)/x, parallel


def modes(x, angle):
    ct, cl = [h + 2*b*q for q in susceptibility(x)]
    co, si = math.cos(angle), math.sin(angle)
    ck = ct + (cl-ct)*co**2
    cross = (cl-ct)*si*co
    ev = ct*cl/ck
    az = 6 + 4/c2
    dz = 4/ck - 2
    # Independent linearization of the frequency pencil below.
    kin = np.diag([az, ev])
    grad = np.diag([dz, h])
    mix = np.array([[0, 2*cross/ck], [2*cross/ck, 0]])
    zero, ident = np.zeros((2,2)), np.eye(2)
    companion = np.block([[zero, ident], [np.linalg.solve(kin,grad), np.linalg.solve(kin,mix)]])
    roots = eigvals(companion)
    assert np.max(abs(roots.imag)) < 1e-9
    central = az*h + ev*dz + (2*cross/ck)**2
    prod = az*ev*dz*h
    disc = max(0, central**2 - 4*prod)
    top = (central + math.sqrt(disc))/(2*az*ev)
    bottom = dz*h / (az*ev*top)
    expect = np.sqrt([bottom, top])
    assert np.allclose(np.sort(roots.real)[-2:], expect, rtol=5e-8, atol=1e-12)
    assert min(ct, cl) >= h and max(ct, cl) < 2 and 0 < bottom <= top <= 1+5e-8
    return [float(np.sqrt(h/ct)), *map(float,expect)]


def sparc():
    files = sorted((ROOT / "real_research/data/sparc_data").glob("*_rotmod.dat"))
    rows = []
    digest = hashlib.sha256()
    for path in files:
        data = path.read_bytes()
        digest.update(path.name.encode() + b"\0" + hashlib.sha256(data).digest())
        for line in data.decode().splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            r, v = map(float, line.split()[:2])
            if r > 0 and v > 0:
                rows.append((v**2 * 1e6/(r*3.085677581491367e19), path.name, r, v))
    assert len(files) == 175 and len(rows) == 3391
    return dict(files=len(files), positive_points=len(rows), minimum=min(rows), maximum=max(rows),
                field_range_in_a0=[min(rows)[0]/1.1312e-10, max(rows)[0]/9.3603e-11],
                aggregate_source_sha256=digest.hexdigest())


def main():
    data = sparc()
    assert data["field_range_in_a0"][0] > T
    slope_floor = native_slope(T/2) - (2*M/T)*(630/256)
    assert slope_floor > 0
    dflux = quad(lambda x: flux(x)-native_flux(x), 0,T,
                 points=[EPS,2*EPS,T/2], epsabs=1e-25)[0]
    assert 0 < dflux < 2*EPS*T
    vp2 = H/C0
    vs2 = C2*(2-C0)/(C0*(2+3*C2))
    gcos_over_gn = B/(1 + 3*C2/2)
    alpha2 = C0*(C0+2*C2*C0-C2)/(C2*(2-C0))
    assert gcos_over_gn == 1-2*H and B/(1-C0/2) == 1/(1-ETA)
    assert 0 < vp2 < 1 and 0 < vs2 < 1 and abs(4*C0)<Q(1,10**4) and abs(alpha2)<Q(1,10**7)
    assert H*(H+2*C2*H-C2) == 0  # high-acceleration PPN alpha2
    sample = np.unique(np.r_[np.geomspace(1e-14,1e10,130), np.linspace(EPS,2*EPS,17),
                             np.linspace(T/2,T,21), 0, 1])
    angles = np.linspace(0,np.pi/2,19)
    for x in sample:
        for th in angles:
            modes(x, th)
    print(json.dumps(dict(sparc=data, parameters=dict(H=h, eta=eta, epsilon=EPS, join=T),
                          redistributed_area=M, compact_flux_integral=dflux, taper_slope_floor=slope_floor,
                          vacuum=dict(one_minus_vector_speed_squared=float(1-vp2),
                                      one_minus_scalar_speed_squared=float(1-vs2),
                                      alpha1=float(-4*C0), alpha2=float(alpha2),
                                      Gvac_over_Gmeas_minus_one=float(ETA/(1-ETA)),
                                      Gcos_over_Gmeas_minus_one=float(gcos_over_gn-1)),
                          speeds_x1=dict(k_parallel=modes(1,0),k_perpendicular=modes(1,np.pi/2)),
                          unnormalized_superluminal_threshold=math.sqrt(2/h)-1,
                          tested_principal_symbols=len(sample)*len(angles)),indent=2))


if __name__ == "__main__":
    main()

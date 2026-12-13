#!/usr/bin/env python3
"""QW8_DR4_KERNEL -- run the record's DR4 wide-binary pipeline with ONE kernel's closure inversion.

The record's pipeline is IMPORTED READ-ONLY (nothing under prep_2026 is written).  The ONLY edit is
the function `wide_binary_pipeline.y_extN`, which is the single place a kernel enters the fit
(`vtilde_of` -> `gamma_of_y(y, ginf, yE)`; the shape's only kernel-dependent argument).

Kernels (FROZEN_CRITERIA.md section 3):
  A0LINE  nu = sqrt(1 + 1/y)              y = (sqrt(1 + 4 x^2) - 1)/2      <- y_newt_from_obs, exactly
  AQUAL   nu = (1 + sqrt(1 + 4/y))/2      y = x^2/(1 + x)                 <- form B / the record's law
  ROUTEA  nu = 1/(1 - exp(-sqrt y))       root of x(1 - exp(-sqrt y)) = y  <- Amendment 8 / the band

Usage:
  python3 -B qw8dk_kernel_run.py A0LINE|AQUAL|ROUTEA <catalog.csv> <out.log> <out.json>

Exit 0 iff the pipeline's own self-test passes.  Writes the pipeline's stdout verbatim to <out.log>
and the catalog fit lines to <out.json>.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import io, json, math, os, re

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "prep_2026", "gaia_dr4_prep"))
import numpy as np  # noqa: E402
import wide_binary_pipeline as wbp  # noqa: E402  (read-only import; main() is under __main__)


# ---------------------------------------------------------------- the three kernels (inversions)
def y_A0LINE(x):
    """a0-line x^2 = y^2 + y  =>  y = (sqrt(1+4x^2) - 1)/2.  Identical to wbp.y_newt_from_obs."""
    x = np.asarray(x, dtype=float)
    return 0.5*(np.sqrt(1.0 + 4.0*x*x) - 1.0)


def y_AQUAL(x):
    """form B: x^2 = y(1+x)  =>  y = x^2/(1+x)."""
    x = np.asarray(x, dtype=float)
    return x*x/(1.0 + x)


def y_ROUTEA(x):
    """Route A: nu = 1/(1-exp(-sqrt y))  =>  solve x(1 - exp(-sqrt y)) = y  (monotone in y)."""
    def one(xv):
        lo, hi = 0.0, xv + 10.0
        for _ in range(200):
            mid = 0.5*(lo + hi)
            if mid/(1.0 - math.exp(-math.sqrt(mid))) < xv:
                lo = mid
            else:
                hi = mid
        return 0.5*(lo + hi)
    if np.ndim(x) == 0:
        return one(float(x))
    return np.array([one(float(v)) for v in np.asarray(x, dtype=float).ravel()]).reshape(np.shape(x))


INV = {"A0LINE": y_A0LINE, "AQUAL": y_AQUAL, "ROUTEA": y_ROUTEA}


def main(argv):
    if len(argv) != 5:
        print(__doc__)
        return 2
    kind, catalog, logpath, jsonpath = argv[1], argv[2], argv[3], argv[4]
    if kind not in INV:
        print(f"unknown kernel {kind!r}; one of {sorted(INV)}")
        return 2

    # THE ONLY EDIT: y_extN(a0) = the kernel's Newtonian inversion of the fixed physical external field.
    inv = INV[kind]
    wbp.y_extN = lambda a0: inv(wbp.GEXT_PHYS/a0)

    buf = io.StringIO()
    real = sys.stdout
    sys.stdout = buf
    code = 0
    sys.argv = ["wide_binary_pipeline.py", "--catalog", catalog]
    try:
        wbp.main()
    except SystemExit as e:
        code = int(e.code or 0)
    finally:
        sys.stdout = real
    text = buf.getvalue()

    fits = {}
    for m in re.finditer(r"^  catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = (\S+) \+- (\S+)"
                         r"\s+\(chi2/bin=(\S+), bins=(\d+), kappa=(\S+)\)", text, re.M):
        foot = "canonical" if m.group(1) == "canonical" else "alt"
        fits[foot] = dict(gamma=float(m.group(2)), sigma_fit=float(m.group(3)),
                          chi2_bin=float(m.group(4)), bins=int(m.group(5)), kappa=float(m.group(6)))
    ye = re.search(r"y_extN=([0-9.]+)\) \| alt \S+ \(y_extN=([0-9.]+)\)", text)
    out = dict(kernel=kind,
               y_extN_canonical=float(ye.group(1)) if ye else None,
               y_extN_alt=float(ye.group(2)) if ye else None,
               GEXT_PHYS=wbp.GEXT_PHYS, A0_CAN=wbp.A0_CAN, A0_ALT=wbp.A0_ALT,
               fits=fits, pipeline_exit=code, catalog=catalog)

    open(logpath, "w").write(text)
    json.dump(out, open(jsonpath, "w"), indent=1)
    real.write(text)
    real.write(f"\n[qw8dk] kernel={kind} y_extN {out['y_extN_canonical']} / {out['y_extN_alt']} "
               f"fits {fits} exit={code}\n")
    return code


if __name__ == "__main__":
    sys.exit(main(sys.argv))

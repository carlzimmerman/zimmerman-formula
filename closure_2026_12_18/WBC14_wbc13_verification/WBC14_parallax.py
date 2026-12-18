"""WBC14 addendum B: parallax re-check of the v1.0 list (ADDENDUM_B_PARALLAX.md).

Reads WBC14_new.csv (v1.0, 304), fetches Gaia DR4 gaia_source parallaxes for C, A, B,
applies the four-part rule, writes WBC14_parallax.csv and WBC14_new_v1_1.csv.
"""
import io, sys
import numpy as np, pandas as pd, requests

TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
FLOOR = 0.05


def fetch(ids):
    out = []
    for i in range(0, len(ids), 400):
        q = ("SELECT source_id, parallax, parallax_error FROM gaiadr4.gaia_source WHERE source_id IN (%s)"
             % ",".join(ids[i:i + 400]))
        r = requests.post(TAP, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
        r.raise_for_status()
        out.append(pd.read_csv(io.StringIO(r.text), dtype={"source_id": str}))
    return pd.concat(out).drop_duplicates("source_id").set_index("source_id")


def main():
    d = pd.read_csv("WBC14_new.csv", dtype={"third_sid": str, "sid_A": str, "sid_B": str, "dr3_source_id": str})
    ids = sorted(set(d.third_sid) | set(d.sid_A) | set(d.sid_B))
    g = fetch(ids)
    missing = [s for s in d.third_sid if s not in g.index]
    if missing:
        sys.exit(f"companions missing from gaia_source: {missing}")
    rows = []
    for _, x in d.iterrows():
        comps = [(g.parallax[s], g.parallax_error[s]) for s in (x.sid_A, x.sid_B)
                 if s in g.index and np.isfinite(g.parallax[s]) and np.isfinite(g.parallax_error[s])]
        wsum = sum(1 / e ** 2 for _, e in comps)
        ph = sum(p / e ** 2 for p, e in comps) / wsum
        eh = wsum ** -0.5
        pc, ec = g.parallax[x.third_sid], g.parallax_error[x.third_sid]
        z = abs(pc - ph) / np.sqrt(ec ** 2 + eh ** 2 + FLOOR ** 2)
        r1, r2, r3, r4 = ph / eh >= 10, ph >= 4.5, pc / ec >= 5, z < 3
        why = ";".join(n for n, ok in (("host_snr", r1), ("host_plx", r2), ("comp_snr", r3), ("disagree", r4)) if not ok)
        rows.append(dict(name=x["name"], third_sid=x.third_sid, plx_C=pc, err_C=ec, plx_host=ph, err_host=eh,
                         n_host_comp=len(comps), host_snr=ph / eh, comp_snr=pc / ec, z_plx=z,
                         PASS=bool(r1 and r2 and r3 and r4), fail=why))
    P = pd.DataFrame(rows)
    P.to_csv("WBC14_parallax.csv", index=False)
    print(f"{len(P)} checked, {P.PASS.sum()} pass, {(~P.PASS).sum()} withdrawn")
    print(P[~P.PASS].fail.str.split(";").explode().value_counts().to_string())
    rename(d, P)


NICK = {"Bandit": lambda N: N.G.idxmin(),
        "Smokey": lambda N: N[N.tier != "framework_only"].sep_AU.idxmax(),
        "Crispy Chicken": lambda N: N[N.tier != "framework_only"].v_ratio.idxmin(),
        "Fried Okra": lambda N: N[N.tier != "framework_only"].plx.idxmax()}


def rename(d, P):
    """Survivors keep v1.0 names; a withdrawn nickname moves to the v1.0 rule's pick among survivors."""
    N = d.merge(P[["third_sid", "plx_C", "err_C", "plx_host", "err_host", "z_plx", "PASS"]], on="third_sid")
    N = N[N.PASS].drop(columns="PASS").reset_index(drop=True)
    N["name_v1_0"] = N["name"]
    for nick, pick in NICK.items():
        if nick in set(N.name):
            continue
        pool = N[~N.name.isin(NICK)]
        ix = pick(pool)
        print(f"{nick}: withdrawn in v1.0 form; moves to {N.name[ix]} ({N.third_sid[ix]})")
        N.loc[ix, "name"] = nick
    N.to_csv("WBC14_new_v1_1.csv", index=False)
    print(f"WBC14_new_v1_1.csv: {len(N)} rows; tiers {N.tier.value_counts().to_dict()}")


if __name__ == "__main__":
    main()

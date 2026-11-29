#!/usr/bin/env python3
# PAY3 stage A (blind builder): the payers in SI, both footings, from pay3_ledger.json (same folder).
# kappa = 1/2 FITTED; not theory closed. Adopts nothing.
# Cold dark energy is a gravitating field component (never a particle).
import os, json, math

HERE = os.path.dirname(os.path.abspath(__file__))
TAG = "kappa = 1/2 FITTED; not theory closed. Adopts nothing."
G = 6.6743e-11
MSUN = 1.98892e30
MPC = 3.0856775814913673e22
YEAR = 3.15576e7
FOOT = {"a0=9.3603e-11": 9.3603e-11, "a0=1.1312e-10": 1.1312e-10}
LOGM = [9.4, 10.45, 10.7, 10.9]
EPOCH = {"13.8 Gyr": 13.8e9 * YEAR, "2.6 Gyr": 2.6e9 * YEAR}
FSHARE = 1 + 1 / 5.41
E_SN = 1e44  # J per core-collapse supernova (1e51 erg), full coupling
M_PER_SN = 100.0  # Msun of stars formed per supernova; every baryon counted as stars
DISC = 0.294  # G M_b^2 / R_d, exponential disc binding (upper)
LINES = []


def out(s=""):
    print(s)
    LINES.append(s)


def E_ta_eps0(Xs, Mb, rM, t):
    Mc = Xs * Mb
    Mt = FSHARE * Xs * Mb
    Rta = (8 / math.pi ** 2 * G * Mt * (t / 2) ** 2) ** (1 / 3)
    return -0.6 * G * Mc * Mt / Rta / (G * Mb ** 2 / rM)


def main():
    L = json.load(open(os.path.join(HERE, "pay3_ledger.json")))
    rows = {r["Xs"]: r for r in L["table"]}
    out(TAG)
    out("PAY3 payers (SI). Cold dark energy: a field component, not a particle.")
    res = []
    need = {}
    for X in [59.5, 20.96]:
        need[X] = rows[X]
    out("%-14s %6s %6s %10s %11s %11s %11s %11s %11s %11s %11s %11s" % (
        "footing", "logM", "X_s", "r_M [kpc]", "eps0 [J]", "D_vir [J]", "disc rM/Rd=2", "disc =10",
        "SN [J]", "infall13.8", "infall2.6", "D_ta13.8[J]"))
    for fk, a0 in FOOT.items():
        for lm in LOGM:
            Mb = 10 ** lm * MSUN
            rM = math.sqrt(G * Mb / a0)
            eps0 = G * Mb ** 2 / rM
            for X in [59.5, 20.96]:
                r = need[X]
                Dv = r["D_vir"] * eps0
                disc = {q: DISC * G * Mb ** 2 / (rM / q) for q in (2, 10)}
                sn = E_SN * (10 ** lm) / M_PER_SN
                inf = {}
                dta = {}
                for ek, t in EPOCH.items():
                    Eta = E_ta_eps0(X, Mb, rM, t)
                    inf[ek] = (Eta - r["E_F"]) * eps0  # released settling from latest turnaround to virialised dust
                    dta[ek] = (r["E_H"] - Eta) * eps0
                row = dict(footing=fk, logM=lm, Xs=X, r_M_kpc=rM / (MPC / 1e3), eps0_J=eps0, D_vir_J=Dv,
                           disc_Rd_rM_over_2_J=disc[2], disc_Rd_rM_over_10_J=disc[10], SN_J=sn,
                           infall_available_J=inf, D_ta_J=dta)
                res.append(row)
                out("%-14s %6.2f %6.2f %10.4g %11.4g %11.4g %11.4g %11.4g %11.4g %11.4g %11.4g %11.4g" % (
                    fk, lm, X, row["r_M_kpc"], eps0, Dv, disc[2], disc[10], sn, inf["13.8 Gyr"], inf["2.6 Gyr"],
                    dta["13.8 Gyr"]))
    # words at X_s = 59.5, all four masses, both footings
    sel = [r for r in res if r["Xs"] == 59.5]

    def word(avail_key, sub=None):
        worst = 0.0
        for r in sel:
            a = r[avail_key] if sub is None else r[avail_key][sub]
            n = r["D_vir_J"] / a if a > 0 else float("inf")
            worst = max(worst, n)
        return ("SUFFICIENT" if worst <= 1 else "SHORT (x %.4g)" % worst), worst

    words = {}
    words["(a) baryon binding, r_M/R_d = 2"] = word("disc_Rd_rM_over_2_J")
    words["(a) baryon binding, r_M/R_d = 10"] = word("disc_Rd_rM_over_10_J")
    words["(b) supernovae, full coupling"] = word("SN_J")
    words["(c) infall from the latest turnaround, t = 13.8 Gyr"] = word("infall_available_J", "13.8 Gyr")
    words["(c) infall from the latest turnaround, t = 2.6 Gyr"] = word("infall_available_J", "2.6 Gyr")
    out("")
    out("payer words at X_s = 59.5 (need D_vir; all four masses, both footings):")
    for k, (w, n) in words.items():
        out("  %s: %s" % (k, w))
    out("  (c) note: the infall's available energy is E_ta - E_F; it covers D_vir exactly when D_ta <= 0.")
    out(TAG)
    J = dict(tag=TAG, rows=res, words={k: v[0] for k, v in words.items()},
             worst_shortfall={k: v[1] for k, v in words.items()})
    json.dump(J, open(os.path.join(HERE, "pay3_payers.json"), "w"), indent=1)
    open(os.path.join(HERE, "pay3_payers.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()

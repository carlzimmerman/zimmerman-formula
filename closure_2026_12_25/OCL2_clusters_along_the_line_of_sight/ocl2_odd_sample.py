"""OCL2, after the reading: OCL1's unexplained sample (Gaia DR3 speeds, 20 small clusters, 326 stars, A = 1.36 along the line of sight), read with the second program's own tool: which stars make it fast? -> ocl2_odd_sample.out"""
import ocl2_lib as T0; from ocl2_lib import *; sys.path.insert(0, os.path.join(O1, "second_program")); import s_lib as B
T = B.clusters(); S = B.members(T); ok = np.isfinite(S["RV"]) & (S["e_RV"] < 1.5); G = S["Gmag"] - 5 * np.log10(T["dist50"][S["cid"]] / 10); c = S["BPRP"] if "BPRP" in S else S["BP-RP"]; giant = (c > .95) & (G < 3.5); mid = (c > .6) & (c < 1.7)
i2, s2 = B.choose(T, S, None, nmin=5); m_ = dict(zip(i2, s2))
def go(lab, extra):
    ids, sel = B.choose(T, S, True, nmin=8, ecut=9, extra=extra); ws, ew, idk = [], [], []
    for i, x in zip(ids, sel):
        if i not in m_: continue
        o = B.across(S, m_[i], T["dist50"][i]); n, _, _ = B.basis(S["RA_ICRS"][x], S["DE_ICRS"][x]); q = B.basis(S["RA_ICRS"][m_[i]], S["DE_ICRS"][m_[i]])[0].mean(0); q /= np.linalg.norm(q); _, a0, dd = B.basis(np.array(np.degrees(np.arctan2(q[1], q[0]))), np.array(np.degrees(np.arcsin(q[2])))); V = o["V"][0] * a0 + o["V"][1] * dd + o["V"][2] * q; ws.append(S["RV"][x] - n @ V); ew.append(S["e_RV"][x]); idk.append(i)
    sp = B.speeds(T, np.array(idk)); r = [B.fitA(ws, [k * e for e in ew], sp, los=True, nboot=100)["canonical"] for k in (1., 1.3)]; say(f"{lab:44s} {len(idk):3d} clusters {sum(map(len, ws)):4d} stars | A {r[0]['A']:+.2f} +- {r[0]['e']:.2f}, with errors 1.3 times {r[1]['A']:+.2f} +- {r[1]['e']:.2f}")
go("as in OCL1", ok); go("without giants", ok & ~giant); go("stars of middling colour only", ok & mid); go("middling colour, no giants", ok & mid & ~giant); go("middling colour, no giants, errors below 1", ok & mid & ~giant & (S["e_RV"] < 1)); say("giants in all the DR3 stars with a speed", int((ok & giant).sum()), "of", int(ok.sum())); save("ocl2_odd_sample.out")

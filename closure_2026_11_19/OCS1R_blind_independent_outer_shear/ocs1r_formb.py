#!/usr/bin/env python3
"""OCS1R form B driver (FROZEN_CRITERIA.md). Runs the record's graded chain for row 20 unchanged (ZN1's zn1_grade.py text with
M3A1's patches, as OTA1's ota1_grade.py loads it; gas +0.005; ZN4 shapes; mode BASE, no wrapper), and at the end of the same
worker process calls the same functions (gas, _gc2_ext, r_ta_com, zn1_fn) for the external clusters in OCS1R_EXT.
Writes only into this folder. Serial, one thread, nice 19.
    python3 ocs1r_formb.py <ext.json> [0.034] [0.0615]
kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed."""
import json, os, sys
HERE8 = os.path.dirname(os.path.abspath(__file__)); RB8 = os.path.join(os.path.dirname(os.path.dirname(HERE8)), "rebuild_2026_10_22")
ZN1D = os.path.join(RB8, "ZN1_zooms_to_z0"); ZN4D = os.path.join(RB8, "ZN4_cluster_resolution"); T3 = open(os.path.join(ZN1D, "zn1_grade.py")).read()
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
def _s(a, b, n=1):
    global T3
    assert T3.count(a) == n, a
    T3 = T3.replace(a, b)
_s('HERE = os.path.dirname(os.path.abspath(__file__)); RB = os.path.dirname(HERE)', f'HERE = os.path.dirname(os.path.abspath(__file__)); RB = {RB8!r}')
# M3A1's patches, verbatim (as in OTA1)
_s("""_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(HERE, 'zn1_def.py')!r}).read()""", """_d = open({os.path.join(MA1, 'ma1_def.py')!r}).read() + open({os.path.join(RB, 'ZN1_zooms_to_z0', 'zn1_def.py')!r}).read() + open({os.path.join(RB, 'ZN3_native_shape_at_1e15', 'zn3_def.py')!r}).read()""")
_s('open(os.path.join(HERE, "zn1_boot_tail.py")).read()', 'open(os.path.join(RB, "ZN1_zooms_to_z0", "zn1_boot_tail.py")).read()')
_s('open(xf, "w").write(GAS if gas else "")', 'open(xf, "w").write(gas)')
_s('{int(gas)}', '{abs(hash(gas)) % 10 ** 8}')
_s('["nice", "-n", "5", sys.executable', '["nice", "-n", "19", sys.executable')
# OCS1R: carry the external-cluster results out through the record's own output dict (after the record's zn1 stats are taken)
_s('_OUT["M_outer"] = {f"{f_}|{h_}"', '_OUT["ocs1r"] = OCS1R_EXT()\\n_OUT["M_outer"] = {f"{f_}|{h_}"')
K = T3.index('if __name__ == "__main__":\n    if "--k3" in sys.argv:')
exec(compile(T3[:K], os.path.abspath(__file__), "exec"))
SH = os.path.join(ZN4D, "zn4_shapes.json"); G5 = GAS.replace("0.111", "0.005"); assert G5 != GAS

OCS_CODE = r'''
OCS_KA3 = {}; OCS_BIN = {}
def OCS1R_EXT():
    import json as _j, os as _o
    L = _j.load(open(_o.environ["OCS1R_EXT"])); gas_ = NX["gas"]; ext_ = NX["_gc2_ext"]; rta_ = NX["r_ta_com"]
    def mass(Mg500, R500, z):
        Mg, _ = gas_(Mg500, R500, "P"); Mb = Mg * (1 + FSTAR); Mbt = float(Mb[-1])
        Mb, Mbt = ext_(Mg500, R500, z, Mbt)
        pp = dict(Mb=Mb, rta=rta_(Mbt) / (1 + z), Mfair=NAT_RRAT * Mbt)
        return Mb, zn1_fn("canonical", "A_c2b_refit", pp, z)(RM), pp
    # KA3: the external path against the grader's own per-cluster lensing mass, M3, canonical, h 0.672
    ka3 = 0.0; n3 = 0
    for i, Ms in OCS_KA3.items():
        cl = NX["CL"][i]; h = NX["HV"]["h0672"]; qd = (float(NX["DM"](cl["z"], h)) / (1 + cl["z"])) / NX["DA_lcdm"](cl["z"])
        Mb, Mc, _ = mass(cl["Mgas500"] * qd ** 2.5 * (10 ** 0.005), cl["R500"] * qd, cl["z"]); t = Mb + Mc; ok = Ms > 0
        ka3 = max(ka3, float(np.max(np.abs(t[ok] / Ms[ok] - 1)))); n3 += 1
    # K-PROJ material: the record's own projection of one external profile
    P_, DS_ = NX["project_floor"], NX["dsig_from_sig"]
    MB = []; MC = []; RTA = []; MF = []; KP = None
    for k, it in enumerate(L):
        Mb, Mc, pp = mass(it["Mg500"], it["R500"], it["z"]); MB.append(Mb); MC.append(Mc); RTA.append(pp["rta"]); MF.append(pp["Mfair"])
        if k == 0:
            rho = np.gradient(Mb + Mc, RM) / (4 * np.pi * RM ** 2); KP = (DS_(P_(rho)) / NX["KG_PC2"]).tolist()
    np.savez_compressed(_o.environ["OCS1R_NPZ"], RG=RG, RM=RM, Mb=np.array(MB), Mc=np.array(MC), rta=np.array(RTA), Mfair=np.array(MF), RF=NX["NS2"]["RF"], KP=np.array(KP))
    return dict(ka3_max_rel=ka3, ka3_n=n3, bin_pred_M3=OCS_BIN, RC=list(map(float, NX["NS2"]["RC"])), n_ext=len(L), fstar=FSTAR)
'''
HOOK_V = 'V[i] = dvecN(int(i), foot, hk, pp["Mb"] + Mh)'
HOOK_V2 = HOOK_V + '\n            if foot == "canonical" and hk == "h0672" and SHAPE["s"] == "S" and ETA_USE["v"] == ETA and int(T3M[int(i)]) == 2: OCS_KA3[int(i)] = (pp["Mb"] + Mh).copy()'
HOOK_B = 'cl = f"{foot}|{hk}"; o = M[cl]; vB = bsum(V);'
HOOK_B2 = 'if SHAPE["s"] == "S" and ETA_USE["v"] == ETA and foot == "canonical": OCS_BIN[hk] = [float(V[T3M == 2, b_].sum() / DC_[(foot, hk)][T3M == 2, b_].sum()) for b_ in range(V.shape[1])]\n        ' + HOOK_B
def xfile():
    x = "sub('def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):', " + repr(OCS_CODE) + " + 'def grade_clusters(foot, rule=True, tag=\"A_c2b_refit\"):')\n"
    x += f"sub({HOOK_V!r}, {HOOK_V2!r})\n"
    x += f"sub({HOOK_B!r}, {HOOK_B2!r})\n"
    return G5 + x
if __name__ == "__main__":
    ext = os.path.abspath(sys.argv[1]); FS = sys.argv[2:] or ["0.034", "0.0615"]
    for fs in FS:
        os.environ["OCS1R_EXT"] = ext; os.environ["OCS1R_NPZ"] = os.path.join(HERE8, f"formb_profiles_fs{fs}.npz")
        R = run(fs, "fs", xfile(), SH); O = cells(R)
        out = dict(fs=fs, cells=O, xcop={k: R["footings"]["canonical"][k] for k in ("mean", "rms")}, ocs1r=R["ocs1r"])
        json.dump(out, open(os.path.join(HERE8, f"formb_run_fs{fs}.json"), "w"), indent=1, default=float)
        c = O; o = R["ocs1r"]
        print(f"f* {fs}: G-OUT-M3 pred h0672 {c['h0672']['G-OUT-M3']['pred']:.4f} Z {c['h0672']['G-OUT-M3']['Z']:+.3f} / h0686 Z {c['h0686']['G-OUT-M3']['Z']:+.3f}; "
              f"M3 bin preds h0672 {[round(v, 4) for v in o['bin_pred_M3'].get('h0672', [])]}; KA3 max rel {o['ka3_max_rel']:.2e} over {o['ka3_n']}; X-COP {out['xcop']}", flush=True)

"""Audit the available inputs for the held-z0 WLJ2 KiDS replay. No fits are fabricated.

Uses only the read-only initialization prefix of WLJ2; never invokes the lane's
output writer. Reads the stored reference statistics for independent arithmetic
checks, and records any missing raw data and the original recovery information.
Run with the original scientific Python dependencies, including Astropy.
"""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import re
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
EXT = ROOT.parent/"_external_data"
WLJ = ROOT/"closure_2026_11_14/WLJ2_power_and_lensing_amplitude_exact_junction"
CFG592 = ROOT/"campaign_fresh_gravity/CFG592_cosmic_shear_likelihood"
CFG596 = ROOT/"campaign_fresh_gravity/CFG596_lean_pm_1024"
sys.dont_write_bytecode = True


def main():
    from scipy.stats import chi2
    survey = CFG592/"FETCH_LOG.md"
    power = HERE/"wlj2_sensitivity.json"
    spectra = json.loads(power.read_text())
    stored = json.loads((WLJ/"wlj2_shear.json").read_text())
    source = WLJ/"wlj2_shear.py"
    marker = "GRADED = ["
    prefix, found, _ = source.read_text().partition(marker)
    assert found and 'def arrs(' in prefix
    probe = {"initialized": False}
    try:
        with contextlib.redirect_stdout(io.StringIO()):
            ns = {"__file__": str(source), "__name__": "held_z0_read_only_prefix"}
            exec(compile(prefix,str(source),"exec"),ns)
    except (FileNotFoundError, IndexError) as exc:
        probe.update(exception=type(exc).__name__,detail=str(exc))
    else:
        probe.update(initialized=True,known_answer=ns["ka4"],passed=ns["ka4_ok"])

    benchmark = {}
    variant_fields = {}
    for foot in ("canonical","alt"):
        k = "Ec3|"+foot
        c5,p4 = stored["C5"][k],stored["P4"][k]
        assert abs((c5["chi2_tot"]-c5["chi2_bar"])-c5["d_cold"])<1e-10
        assert abs(float(chi2.sf(p4["chi2_data"],c5["N"]))-p4["p"])<1e-10
        benchmark[foot] = dict(N=c5["N"],C5_delta_chi2=c5["d_cold"],C5=c5["label"],
                               P4_chi2=p4["chi2"],P4_chi2_data=p4["chi2_data"],P4_p=p4["p"],P4=p4["label"])
        variant_fields[foot] = {name:len(row["R_tot"]) for name,row in spectra["footings"][foot]["native"].items()}
        assert all(n == len(spectra["native_k_h_per_Mpc"]) for n in variant_fields[foot].values())

    patterns = {"KiDS two-point data and n(z)":"cfg592_work/kids/*/data_fits/xipm_KIDS1000_*.fits",
                "KiDS redshift calibration covariance":"cfg592_work/cfg/SOM_cov_multiplied.asc",
                "DES survey used by native initialization":"cfg592_work/2pt_NG_final_2ptunblind_02_26_21_wnz_maglim_covupdate.fits",
                "DES angular cuts used by native initialization":"cfg592_work/cfg/des-y3-scale-cuts.ini",
                "DESI distance robustness chains used by native initialization":"desi_dr2_chains/desy5/chain.*.txt",
                "CFG596 common PM realization":"cfg596_work/P0/cfg596_S0_canonical_N1024_L100_ns1024_lean.json",
                "CFG596 generator turnaround table":"cfg527_work/cfg361_delta_ta_table.json"}
    inventory={name:dict(glob=pattern,found=[p.as_posix() for p in sorted(EXT.glob(pattern))])
               for name,pattern in patterns.items()}
    originals = []
    for url,size,digest in re.findall(r"\| (https://[^ ]+) \| (\d+) \| ([a-f0-9]{64}) \|",survey.read_text()):
        if any(s in url for s in ("KiDS1000_cosmic_shear", "SOM_cov", "2pt_NG_final", "des-y3-scale-cuts")):
            originals.append(dict(original_source_url=url,bytes=int(size),sha256=digest))
    assert len(originals)==4
    ledger=ROOT.parent/"_deleted_data_provenance_2026_11_20/deleted_work_dirs_2026_11_20.txt"
    deleted = {line:i for i,line in enumerate(ledger.read_text().splitlines(),1)
               if line in ("./cfg592_work","./cfg596_work","./cfg527_work")} if ledger.is_file() else {}
    audited = [source,CFG592/"cfg592_native.py",survey,CFG596/"run_596.py",CFG596/"cfg596_pm.py",power,
               ROOT/"campaign_fresh_gravity/CFG527_law_respecting_engine/cfg527_pm.py",WLJ/"wlj2_shear.json"]
    result=dict(scope="Input readiness and stored-output arithmetic only. No new survey fit or label.",
                prefix_probe=probe,data_root=str(EXT),inventory=inventory,deletion_record=dict(file=str(ledger),lines=deleted),
                published_input_receipts=originals,source_sha256={p.relative_to(ROOT).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in audited},
                native_power_grid_lengths=variant_fields,stored_benchmarks=benchmark,new_C5_and_P4=None,
                PM_recovery=dict(generator="campaign_fresh_gravity/CFG596_lean_pm_1024/run_596.py serial P0",
                    source="run_596.py:27; cfg596_pm.py:38,42,60,840",turnaround_table_generator="campaign_fresh_gravity/CFG527_law_respecting_engine/cfg527_pm.py:166",
                    original_seed=359,mesh_and_seed_grid=1024,box_Mpc_h=100,extra_steps=[128,141],
                    nodes_required_by_WLJ2=["z0","z0.5","z1","x0.2562","x0.7548"],
                    historical_cost="12 hour S0 estimate; 14 threads, 50 GB RSS watchdog. Not rerun. File digest of original P0 unavailable here."))
    (HERE/"kids_sensitivity.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("Native initialization",probe)
    print("Archived C5 differences and P4 tail probabilities reproduced from reported numbers for both calibrations.")


if __name__=="__main__":
    main()

#!/usr/bin/env python3
"""DR4EA1: parse the saved bulk-repository size listings (fetched/*_data_file_sizes.txt) and say how many files and bytes
must be READ to reach given stars. No network. Reads only the listings in fetched/, the listing DR4BLK1 already saved for
GaiaSource, and the source_id columns of the 250 pc catalogue (no velocity column is read).
  python3 -I -B ea1_listing_summary.py     (writes ea1_listing_summary.out / .json)

Partition reading (checked here on the listings themselves): files sit in data/region=<code>/sector_<k>/<Product>_<code>_<k>_<part>.parquet.
<code> = one base-pixel character (0-9, A = 10, B = 11) followed by base-4 digits: a nested HEALPix pixel at level
len(code) - 1, refined where the sky is dense. A source's level-12 nested HEALPix index is source_id >> 35 (Gaia
convention), so its region is the unique code that is an ancestor of that pixel.
"""
import json, os, re, socket, sys
sys.dont_write_bytecode = True
import numpy as np


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4EA1 listing summary)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
CAT = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
LIST = {
    "SpuriousSignal": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__SpuriousSignal___data_file_sizes.txt",
    "All-source/AllSourceAstrometry": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__All-source__AllSourceAstrometry___data_file_sizes.txt",
    "All-source/AllSourceFlags": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__All-source__AllSourceFlags___data_file_sizes.txt",
    "Non-single_stars/NssAccelerationAstro": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__Non-single_stars__NssAccelerationAstro___data_file_sizes.txt",
    "Non-single_stars/NssTwoBodyOrbit": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__Non-single_stars__NssTwoBodyOrbit___data_file_sizes.txt",
    "Non-single_stars/NssEpochFlags": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__Non-single_stars__NssEpochFlags___data_file_sizes.txt",
    "Auxiliary/CommandedScanLaw": "fetched/cdn.gea.esac.esa.int__Gaia__gdr4__Auxiliary__CommandedScanLaw___data_file_sizes.txt",
}
GS_LISTING = os.path.join(REPO, "real_research/data/widebinaries/dr4_extract_bulk/listing/_data_file_sizes.txt")
EPOCH_TB = 75.0e12          # ESA bulk-download page, section 23.2.3: epoch_astrometry 75 TB (not in the repository)
EPOCH_ROWS = 129_625_750_708  # ESA CU9 statistics table 22.4
N_ALLSRC = 2_793_009_568      # all_source_astrometry rows (CU9 table 22.3; DR4BLK1 footers agree)
OUT = []


def P(s=""):
    print(s, flush=True); OUT.append(s)


def read_listing(path):
    rows = []
    for line in open(path):
        p = line.rstrip("\n").split("\t")
        if len(p) == 2 and p[0].endswith(".parquet"): rows.append((p[0], int(p[1])))
    return rows


def code_of(path):
    m = re.search(r"region=([0-9AB][0-3]*)/", path)
    return m.group(1) if m else None


def code_to_pix(code):
    base = int(code[0], 16); L = len(code) - 1; idx = base
    for ch in code[1:]: idx = idx * 4 + int(ch)
    return L, idx


def region_index(rows):
    reg = {}
    for p, n in rows:
        c = code_of(p)
        if c is None: continue
        reg.setdefault(c, []).append(n)
    lut = {}
    for c in reg:
        L, idx = code_to_pix(c); lut[(L, idx)] = c
    return reg, lut


def regions_for(src_ids, lut):
    hp12 = (np.asarray(src_ids, dtype=np.int64) >> 35)
    out = np.empty(len(hp12), dtype=object)
    levels = sorted({L for L, _ in lut})
    for i, h in enumerate(hp12):
        c = None
        for L in levels:
            c = lut.get((L, int(h) >> (2 * (12 - L))))
            if c: break
        out[i] = c
    return out


d = np.genfromtxt(CAT, delimiter=",", names=True, usecols=(8, 9), dtype=np.int64)  # source_id1, source_id2 only
ids = np.concatenate([d["source_id1"], d["source_id2"]])
P(f"DR4EA1 listing summary. Catalogue {os.path.relpath(CAT, REPO)}: {len(ids)} star ids (source_id1, source_id2 columns only)")
RES = {"catalogue_stars": int(len(ids)), "products": {}}
prods = dict(LIST); prods["GaiaSource (DR4BLK1 saved listing)"] = GS_LISTING
for name, rel in prods.items():
    path = rel if os.path.isabs(rel) else os.path.join(HERE, rel)
    rows = read_listing(path)
    tot = sum(n for _, n in rows)
    reg, lut = region_index(rows)
    r = dict(files=len(rows), bytes=tot, regions=len(reg))
    P(f"\n{name}: {len(rows)} files, {tot / 1e9:.2f} GB, {len(reg)} sky regions" + (f", levels {sorted({L for L, _ in lut})}" if lut else " (not sky-partitioned)"))
    if lut:
        rc = regions_for(ids, lut)
        miss = int(sum(1 for c in rc if c is None))
        touched = sorted({c for c in rc if c})
        nb = sum(sum(reg[c]) for c in touched); nf = sum(len(reg[c]) for c in touched)
        sizes = np.array([sum(v) for v in reg.values()])
        r.update(catalogue_regions=len(touched), catalogue_files_in_regions=nf, catalogue_bytes_in_regions=nb, ids_without_region=miss,
                 median_file_MB=float(np.median([n for _, n in rows]) / 1e6))
        P(f"  catalogue's 14,832 stars fall in {len(touched)} regions ({miss} ids in no region): whole regions = {nf} files, {nb / 1e9:.2f} GB "
          f"(upper bound: a reader with row-group selection by source_id range reads a small part of each, see INVENTORY)")
        P(f"  median file {np.median([n for _, n in rows]) / 1e6:.1f} MB; region bytes 10/50/90 % {np.percentile(sizes, 10) / 1e6:.0f} / {np.percentile(sizes, 50) / 1e6:.0f} / {np.percentile(sizes, 90) / 1e6:.0f} MB")
        if name == "All-source/AllSourceAstrometry":
            # epoch_astrometry is NOT in the repository; IF it were cut on the same partition (an assumption), each region's bytes
            # scale by 75 TB / listed all_source_astrometry bytes
            k = EPOCH_TB / tot
            r["epoch_scale_if_same_partition"] = k
            P(f"  IF epoch_astrometry were partitioned like all_source_astrometry (ASSUMPTION; it is not in the repository): x{k:.0f} per file, "
              f"so the catalogue's regions would hold {nb * k / 1e12:.1f} TB; one average file {tot / len(rows) * k / 1e9:.1f} GB")
            # shell sample: 36,000 components spread over |b| > 15 deg, uniform on the sphere above that latitude (planning model)
            try:
                import healpy as hp
                rng = np.random.default_rng(20261203)
                z = rng.uniform(-1, 1, 400000); lon = rng.uniform(0, 2 * np.pi, 400000)
                bb = np.degrees(np.arcsin(z)); keep = np.abs(bb) > 15
                th = np.radians(90 - bb[keep]); ph = lon[keep]
                # galactic -> equatorial through healpy's rotator
                rot = hp.Rotator(coord=["G", "C"]); th2, ph2 = rot(th, ph)
                pix12 = hp.ang2pix(4096, th2, ph2, nest=True)
                fake = (pix12.astype(np.int64) << 35)
                rr = regions_for(fake[:36000], lut)
                tt = sorted({c for c in rr if c}); nb2 = sum(sum(reg[c]) for c in tt); nf2 = sum(len(reg[c]) for c in tt)
                r.update(shell_regions=len(tt), shell_files=nf2, shell_bytes=nb2)
                P(f"  shell model (36,000 ids uniform over |b| > 15 deg): {len(tt)} regions, {nf2} files, {nb2 / 1e9:.1f} GB of all_source_astrometry "
                  f"(epoch, same-partition assumption: {nb2 * k / 1e12:.1f} TB)")
            except Exception as e:
                P(f"  shell model skipped ({e})")
    RES["products"][name] = r
per_row = EPOCH_TB / EPOCH_ROWS; per_src = EPOCH_TB / N_ALLSRC; rows_src = EPOCH_ROWS / N_ALLSRC
P(f"\nepoch_astrometry (ESA numbers): {EPOCH_ROWS:,} rows (one per source x FoV transit), 75 TB -> {per_row:.0f} bytes per transit row, "
  f"{rows_src:.1f} transits and {per_src / 1e3:.1f} kB per source on average over all {N_ALLSRC:,} sources")
for n_tr in (40, 60, 80, 100):
    P(f"  a star with {n_tr} transits: {n_tr * per_row / 1e3:.0f} kB in the bulk serialisation")
for lab, n in (("250 pc catalogue", 14832), ("shell components", 36000), ("field 0.2 M", 2e5), ("field 1 M", 1e6), ("field 2 M", 2e6)):
    P(f"  {lab:>18s}: {n:>9,.0f} stars x 60-100 transits = {n * 60 * per_row / 1e9:7.1f} - {n * 100 * per_row / 1e9:7.1f} GB (bulk serialisation; "
      f"DataLink VOTable/ECSV output assumed 1.5-3 x larger, PROVISIONAL)")
RES["epoch"] = dict(rows=EPOCH_ROWS, bytes=EPOCH_TB, bytes_per_row=per_row, rows_per_source=rows_src, bytes_per_source=per_src)
json.dump(RES, open(os.path.join(HERE, "ea1_listing_summary.json"), "w"), indent=1)
open(os.path.join(HERE, "ea1_listing_summary.out"), "w").write("\n".join(OUT) + "\n")

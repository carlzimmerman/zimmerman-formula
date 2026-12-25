"""OCL3: are the FRESH clusters fresh? Star numbers (Gaia DR3) of the new lists against all stars OCL1's files hold. No motion opened."""
import glob; from ocl3_lib import *
ids = set()
for f in glob.glob(os.path.join(ROOT, "real_research/data/opencluster_hr24/members/*.tsv")):
    L = [l.rstrip("\n") for l in open(f, encoding="latin-1") if not l.startswith("#") and l.strip()]; j = L[0].split("\t").index("GaiaDR3"); ids |= {int(l.split("\t")[j]) for l in L[3:]}
c, m = load(); s, U = pick(c, m); d = pq.read_table(os.path.join(BIG, "members.parquet"), columns=["source_id", "id", "dr3_source_id"], filters=[("id", "in", [int(i) for i in U.id])]); d = d.to_pandas(types_mapper={__import__("pyarrow").int64(): __import__("pandas").Int64Dtype()}.get); d["id"] = d.id.astype("uint32"); d["source_id"] = d.source_id.astype("int64")
s = s.merge(d, on=["source_id", "id"]); print("stars used", len(s), "without a DR3 number", int(s.dr3_source_id.isna().sum()), "| listed in more than one cluster", int(s.source_id.duplicated().sum())); s["had"] = [int(x) in ids for x in s.dr3_source_id.fillna(0)]; h = s.groupby("id").had.mean(); U["had"] = h.loc[U.id].values
f = ~U.seen & (U.NJ <= 250); g = U.seen & (U.NJ <= 250); print(f"FRESH small {f.sum()}: clusters with over a tenth of their stars read before {(U.had[f] > .1).sum()}, over half {(U.had[f] > .5).sum()} | SEEN small {g.sum()}: middle share read before {U.had[g].median():.2f}"); print(U[f & (U.had > .1)][["name", "distance_50", "had"]].to_string())

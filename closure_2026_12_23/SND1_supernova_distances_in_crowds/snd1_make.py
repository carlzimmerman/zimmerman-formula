"""SND1: the supernovae, their crowding and the listed distances' say at their places. No brightness is read against anything. -> snd1_make.out, _external_data/snd1/places.csv"""
from snd1_lib import *
s = table(); say("supernovae, 20 to 120 Mpc by redshift, 10 degrees off the Milky Way's plane:", len(s), "; calibrators", int(s.cal.sum())); say("curve of the mean count at 30, 60, 90, 110 Mpc:", [round(float(np.polyval(disc_curve(), d)), 1) for d in (30, 60, 90, 110)])
s["y"] = crowd(s.ra, s.dec, s.D, s.cz); s["rl"] = streams(s.ra, s.dec, s.D); F = fresh(); d = pd.concat([F["one"], F["edge"]]).reset_index(drop=True); dD = cmb(d.ra, d.dec, d.cz) / 70; dy = crowd(d.ra, d.dec, dD, d.cz.values); dl = np.log10(d.D.values / dD); pr = streams(d.ra, d.dec, dD); k = np.isfinite(pr)
say("crowding y, tenths 1, 5, 9: supernovae", [round(float(v), 2) for v in np.quantile(s.y, [.1, .5, .9])], "spread", round(float(s.y.std()), 3), "; discs", [round(float(v), 2) for v in np.quantile(dy, [.1, .5, .9])], "spread", round(float(dy.std()), 3))
say("listed distances at places: supernovae with a say", int(s.rl.notna().sum()), "; spread there", round(float(s.rl.std()), 4), "dex; discs' own listed ratio against the neighbours' middle: spread of the difference", round(float(np.std((dl - pr)[k])), 4), ", of the ratio", round(float(np.std(dl[k])), 4))
def tr(D, y, v): Z = terms(np.asarray(D)); A = np.c_[y, Z]; return np.linalg.lstsq(A, v, rcond=None)[0][0]
q = s.rl.notna(); say(f"trend of the listed ratio with y, distance terms out: at the supernovae {tr(s.D[q], s.y[q], s.rl[q]):+.4f} dex per unit of y; at the discs {tr(dD, dy, dl):+.4f}")
s.drop(columns=["m"]).to_csv(PUB + "/places.csv", index=False); save("snd1_make.out")

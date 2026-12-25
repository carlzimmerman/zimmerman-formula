"""Second program: which of our stars have another Gaia source within 5 arcsec (neighbour cones already on disk)."""
from s2_lib import *
from astropy.io import fits
from scipy.spatial import cKDTree
A=load(); h=fits.open(os.path.join(ROOT,"real_research/data/widebinaries/dr4_extract_bulk/dp3_q1_bulk_early/q1_dr4_all_neighbours.fits"),memmap=True)[1].data
sid=np.array(h["source_id"]); _,u=np.unique(sid,return_index=True); sid=sid[u]; G=np.array(h["phot_g_mean_mag"])[u]; ra=np.radians(np.array(h["ra"])[u]); de=np.radians(np.array(h["dec"])[u]); f=lambda r,d:np.stack([np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)],1); T=cKDTree(f(ra,de)); q=T.query_ball_point(f(np.radians(A["S_ra"]),np.radians(A["S_dec"])),5/206264.8); n=np.array([sum((sid[j]!=i)&(G[j]<g+5) for j in l) for l,i,g in zip(q,A["ids"],A["S_phot_g_mean_mag"])]); own=np.array([any(sid[j]==i for j in l) for l,i in zip(q,A["ids"])]); np.save(os.path.join(OUT,"neigh5.npy"),n); print("stars with a neighbour within 5 arcsec, at most 5 magnitudes fainter (choice: over half have some far fainter entry)",(n>0).sum(),"; found themselves",own.sum(),"of",len(own))

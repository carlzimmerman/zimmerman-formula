# spectroscopic redshift of each lens (nearest within 1 arcsec), same reading as step4
src=open('step4.py').read().split("c=Cat(ra,de)")[0]; exec(src); q=np.full(n,np.nan); q[i]=z[j[i]]; np.save(D+'zs.npy',q); print(np.isfinite(q).sum())

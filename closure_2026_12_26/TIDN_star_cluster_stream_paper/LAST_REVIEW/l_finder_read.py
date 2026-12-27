import sys,os,glob,numpy as np, l_real as R0
for kind in ("round","tide"):
    f=glob.glob(os.path.join(os.environ["L_OUT"],f"l_finder_{kind}_*.npy"))
    if not f: continue
    Z=np.concatenate([np.load(x) for x in f])
    for tag in (0,1):
        z=Z[Z[:,1]==tag]; U=R0.c.loc[z[:,0].astype(int)]; R=z[:,2:11]; R0.say(f"{kind}, {'members as found' if tag else 'true members'} l",U,R); R0.say(f"{kind}, {'as found' if tag else 'true'} l less b",U,R,diff=True)
        print("   true members among the listed: mean %.2f, middle %.2f; stars %d"%(z[:,11].mean(),np.median(z[:,11]),np.median(z[:,12])))
    # paired: found less true, the same cluster
    a={int(r[0]):r for r in Z if r[1]==1}; b={int(r[0]):r for r in Z if r[1]==0}; k=[i for i in a if i in b]; U=R0.c.loc[k]; d=np.array([a[i][2:11] for i in k]); e=np.array([b[i][2:11] for i in k]); q=d.copy(); q[:,:4]=d[:,:4]-e[:,:4]; q[:,4:8]=np.sqrt(abs(d[:,4:8]**2-e[:,4:8]**2)+25); R0.say(f"{kind}, found less true, same cluster, l",U,q); R0.say(f"{kind}, found less true, l less b",U,q,diff=True)

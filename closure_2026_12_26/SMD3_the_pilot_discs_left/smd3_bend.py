"""SMD3, after the fact, no word: is the lag a false one, made by a bend with mass that a straight line in log mass cannot follow? The same robust line with a mass-squared term, and with the new discs on a level of their own; made-up skies with the law true give the bias and the error.
nice python3 -W ignore -B smd3_bend.py Q2|N|K|A canonical|alt [skies]      Q2: SMD2's 93 alone.      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import sys; sys.dont_write_bytecode = True; ARG = sys.argv[1:]; sys.argv = sys.argv[:1]
import smd3 as T; S,np,L10=T.S,T.np,T.L10
def fit2(D,y,v,sq,own):
    ci=.4343*np.minimum(np.radians(D["ei"])/np.tan(np.radians(D["inc"])),.35); fs=1/(1+10**D["x"]); s2=.05**2+ci**2+(.4343*np.minimum(D["eV"]/v,.4))**2+(.5*.4343*D["eD"])**2+(.25*fs*D["e_ms"])**2
    g=np.array([S.GROUP[s] if not (own and s=="N") else 99 for s in D["set"]]); m=D["log_m"]-9.8; A=np.stack([(g==k).astype(float) for k in np.unique(g)]+([m*m] if sq else [])+[m,D["x"]-.4],1); w0=1/s2; w=w0.copy()
    for _ in range(30): c=np.linalg.lstsq(A*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0]; u=(y-A@c)*np.sqrt(w0); w=w0/np.maximum(1,abs(u)/1.5)
    return c[-1],(c[-3] if sq else 0.)
w, f = ARG[:2]; M = int(ARG[2]) if len(ARG) > 2 else 200; N, D = T.new(), T.first(); rng = np.random.default_rng(3); E = T.sample("K" if w == "Q2" else w, N, D)
if w == "Q2": E = S.cut(E, E["set"] != "N")
y = L10(np.maximum(E["V"], 1.)) - S.base(E, f)
for sq, own in ((0, 0), (1, 0), (0, 1), (1, 1)):
    if own and w in ("N", "Q2"): continue
    b, q = fit2(E, y, np.maximum(E["V"], 5.), sq, own); z = np.array([fit2(*S.sky(E, f, 0., rng, .06), sq, own)[0] for _ in range(M)]); e = z.std() * S.PAD; print("%-2s %-9s n %3d  %-32s slope %+.3f +- %.3f, %+.1f errors from the law%s" % (w, f, len(y), ("bend with mass" if sq else "straight in log mass") + (", new discs' own level" if own else ""), b - z.mean(), e, (b - z.mean()) / e, "; bend %+.3f" % q if sq else ""), flush=True)

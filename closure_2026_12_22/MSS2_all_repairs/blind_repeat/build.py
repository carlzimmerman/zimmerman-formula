"""MSS2 blind: copies of the blind programs (as MSS1's blind lane left them) with the repairs put in by exact text replacement.
sel.py decides masses, labels, rule for lone. R5 (each pair counts with its chance to be a true companion) was already in the
RBS1 and KND1 blind programs; the floor of 0.02 and a switch back to the old average are added. LVM1 takes N from nmotion.py."""
import os
H=os.path.dirname(os.path.abspath(__file__)); L=os.path.join(H,"..","..","MSS1_one_mass_scale","blind_repeat")
def make(src,dst,reps):
    s=open(os.path.join(L,src),encoding="utf-8").read()
    for a,b,n in reps:
        assert s.count(a)==n,(src,a,s.count(a)); s=s.replace(a,b)
    open(os.path.join(H,dst),"w",encoding="utf-8").write(s)
make("copy_rbs1.py","copy_rbs1.py",[
 ('LM=np.load(os.environ["MSS1B_LM"])   # MSS1: star masses\n','import sel as S_; LM=S_.LM   # MSS2\n',1),
 ('MSS1B_TMP','MSS2_TMP',1),('Pool(2)','Pool(S_.NP)',4),
 ('c["LOGMSTAR"]=LM','c["LOGMSTAR"]=LM; c["QUIESCENT"]=S_.Q; c["ABS_MAG_R"]=S_.ABSR; c["G_R"]=S_.GR',1),
 ('(lm<11.3))[0]','(lm<11.3)&S_.HOST)[0]',1),
 ('br=absr[j]<absr[i]+1;','br=S_.near(j,i);',1),('k=(~br)&(R>=30)','k=S_.comp(j,i)&(R>=30)',1),
 ('mag=np.asarray(d["ABS_MAG_R"])[me]','mag=S_.ABSR[me]; mi=np.where(me)[0]',1),('(mag[j]>=mag[hi[h]]+1)','S_.comp(mi[j],mi[hi[h]])',1),
 ('default_rng(6000)','default_rng(6000+S_.SEED)',1),('default_rng(seed); use','default_rng(seed+S_.SEED); use',1),
 ('rng=np.random.default_rng(seed); o=[]','rng=np.random.default_rng(seed+S_.SEED+99); o=[]',1),
 ('rng=np.random.default_rng(seed); cell','rng=np.random.default_rng(seed+S_.SEED+199); cell',1),
 ('p/=p.sum(1,keepdims=True); return g[np.argmax(cnt@np.log(p).T,axis=1)]','on=cnt.sum(0)>0; p/=p[:,on].sum(1,keepdims=True); return g[np.argmax(cnt[:,on]@np.log(p[:,on]).T,axis=1)]',1),
 ('out["X_pc"]=pc(X[1:]);','out["X_pc"]=pc(X[1:]); out["X_2275"]=[float(v) for v in np.percentile(X[1:],[2.275,97.725])];',1),
 ('("window 3000",3000.,False)]','("window 3000",3000.,False)]\nif os.environ.get("MSS2_SHORT"): VAR=VAR[:1]',1),
 ('ROWS=["seed 2"','ROWS=["pairs 30 to 200 kpc","pairs 75 to 300 kpc","seed 2"',1),
 ('    m=keep[s["ph"]]\n','    m=keep[s["ph"]]\n    if nm=="pairs 30 to 200 kpc": m=m&(s["R"]<200)\n    if nm=="pairs 75 to 300 kpc": m=m&(s["R"]>=75)\n',1)])
make("copy_knd1.py","copy_knd1.py",[
 ('from multiprocessing import Pool\n','from multiprocessing import Pool\nimport sel as S_\n',1),('MSS1B_TMP','MSS2_TMP',1),('Pool(2)','Pool(S_.NP)',1),
 ('np.load(os.environ["MSS1B_LM"]); LMW = np.load(os.environ.get("MSS1B_LMW", os.environ["MSS1B_LM"]))   # MSS1','S_.LM; LMW = S_.LMW; g["ABS_MAG_R"] = S_.ABSR; g["G_R"] = S_.GR   # MSS2',1),
 ('q = np.asarray(d["QUIESCENT"]).astype(bool)','q = S_.Q',1),('mred=q[dd]','mred=S_.QW[dd]',1),
 ('(g["LOGMSTAR"] <= 11.3))[0]','(g["LOGMSTAR"] <= 11.3) & S_.HOST)[0]',1),
 ('(g["ABS_MAG_R"][k] < g["ABS_MAG_R"][h] + 1)','S_.near(k, h)',1),('(g["ABS_MAG_R"][k] >= g["ABS_MAG_R"][h] + 1)','S_.comp(k, h)',1),
 ('pi=i, pR=R, pdv=dv, **out','pi=i, pR=R, pdv=dv, pq=10 ** (g["LOGMSTAR"][k].clip(6, 13) - g["LOGMSTAR"][H[i]]), **out',1),
 ('def interp2(','''def sigma_table_beta(p, a0, rb, beta):
    """the same for a constant anisotropy: n s_r^2 r^2b = int n g s^2b ds, then along the line of sight"""
    lr = np.linspace(np.log(25), np.log(460 * 400), 900); r = np.exp(lr); n = dens(r, p, rb)
    g = law(GN * 10 ** LG[:, None] * MSUN / (r * KPC) ** 2, a0); f = n * g * r ** (2 * beta + 1) * KPC; d = np.diff(lr)
    I = np.concatenate([np.cumsum(((f[:, 1:] + f[:, :-1]) / 2 * d)[:, ::-1], axis=1)[:, ::-1], np.zeros((len(LG), 1))], axis=1); I += f[:, -1:] / (p[1] - 2 * beta)
    x = RG[:, None] * np.sqrt(1 + _t ** 2); z = RG[:, None] * _t; nx = dens(x, p, rb); den = trap(nx, z, axis=1); o = []
    for k in range(len(LG)):
        q = np.exp(np.interp(np.log(x), lr, np.log(np.maximum(I[k], 1e-300)))) * x ** (-2 * beta) * (1 - beta * RG[:, None] ** 2 / x ** 2)
        o.append(trap(q, z, axis=1) / den)
    return np.array(o).T / (np.sqrt(GN * 10 ** LG * MSUN * a0))[None, :]
def two_body(q): return 2 / 3 * ((1 + q) ** 1.5 - 1 - q ** 1.5) * (1 + q) / q     # deep law, relative pull over that on a test body
def interp2(''',1),
 ('def fit_profile(mem, err, rb=150.0):\n','''def fit_profile(mem, err, rb=150.0, single=False):
    if single:                            # one slope from 30 to 300 kpc, as RBS1
        u = PR[1:] <= 300; gs = np.linspace(1.3, 4, 271); ch = []
        for s in gs: m = ring_counts((s, s), rb)[u]; A = (m * mem[u] / err[u] ** 2).sum() / (m * m / err[u] ** 2).sum(); ch.append((((A * m - mem[u]) / err[u]) ** 2).sum())
        return np.array([gs[np.argmin(ch)]] * 2), min(ch)
''',1),
 ('s.rin, s.rout = 30., 300.','s.rin, s.rout = 30., 300.; s.beta = None; s.two = False; s.single = False; s.oldavg = False',1),
 ('pr[c] = fit_profile(*raw[c], rb=cfg.rb)[0]','pr[c] = fit_profile(*raw[c], rb=cfg.rb, single=cfg.single)[0]',1),
 ('T = sigma_table(use[c], a, cfg.rb); j = col == c; om = w[j] * (1 - f0.fl[ring[j] + 4 * c])',
  'T = sigma_table(use[c], a, cfg.rb) if cfg.beta is None else sigma_table_beta(use[c], a, cfg.rb, cfg.beta[c]); j = col == c; om = w[j] * (1 if cfg.oldavg else np.maximum(1 - f0.fl[ring[j] + 4 * c], 0.02))\n            if cfg.two: T = T * two_body(np.average(D["pq"][k][j], weights=om))',1),
 ('def boots(cfg, n, pool, seed=1000):','def boots(cfg, n, pool, seed=1000 + S_.SEED):',1),
 ('[(e, N, seed + i, sh) for i in range(n)]','[(e, N, seed + S_.SEED + i, sh) for i in range(n)]',1),
 ('("extra: v as it stands"','("orbits: beta red +0.25, blue -0.25", dict(beta=(-.25, .25))), ("orbits: beta red -0.25, blue +0.25", dict(beta=(.25, -.25))), ("two-body force", dict(two=True)), ("extra: v as it stands"',1)])
make("copy_lvm1.py","copy_lvm1.py",[
 ('from astropy.io import fits\n','from astropy.io import fits\nimport sel as S_\n',1),
 ('Path(os.environ["MSS1B_TMP"]); LM = np.load(os.environ["MSS1B_LM"])','Path(os.environ["MSS2_TMP"]); LM = S_.LM',1),
 ('NRAND = 20\n','NRAND = int(os.environ.get("MSS2_NRAND", "60"))      # R6\n',1),
 ('MSS1B_N','MSS2_N',2),
 ('"QUIESCENT", "LOGMSTAR")]; lm = LM.copy()\n','"QUIESCENT", "LOGMSTAR")]; lm = LM.copy(); M = S_.ABSR; q = S_.Q.astype(float)\n',1),
 ('(z <= 0.25))[0]\n    lone','(z <= 0.25) & S_.HOST)[0]\n    lone',1),
 ('(M[a] < M[i] + 1)','S_.near(a, i)',1),('default_rng(20261222)','default_rng(20261222 + S_.SEED)',1),('default_rng(77)','default_rng(77 + S_.SEED)',1)])

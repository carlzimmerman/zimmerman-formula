"""CLF6 control 7, repaired (D31): the blind second program started from the main program's own shells. A copy of blind/blind.c is patched to read them; nothing else in it changes.
python3 -B clf6_same_start.py run k n | show"""
import re, subprocess
from clf6_grid import *; from clf6_grade import score, settles
SD = os.path.join(EXT, "same_start"); os.makedirs(SD, exist_ok=True); C = [(f, m) for f in A0 for m in MU0]; M = 2e10; EDGE = lambda f, m: float(edges(f, 0.8, m, [M])[0][0])
def build():
    src = open(os.path.join(HERE, "blind", "blind.c")).read(); a = '    if(!strcmp(V[i],"mu"))mu0=x*1e-3;'; b = "  /* radii of the score */"; assert src.count(a) == 1 and src.count(b) == 1
    src = src.replace(a, '    if(!strcmp(V[i],"shells"))strcpy(sfile,e+1);\n' + a).replace(b, '  if(sfile[0]){FILE*f=fopen(sfile,"r");for(i=0;i<N;i++)if(fscanf(f,"%lf %lf %lf %lf",&r[i],&v[i],&m[i],&fj[i])!=4)return 3;fclose(f);}\n' + b).replace("int main(int c,char**V){", "static char sfile[400]=\"\";\nint main(int c,char**V){")
    p = os.path.join(SD, "blind_same.c"); open(p, "w").write(src); subprocess.run(["cc", "-O3", "-ffast-math", "-fno-finite-math-only", "-o", os.path.join(SD, "blind_same"), p, "-lm"], check=True)
if sys.argv[1] == "build": build()
elif sys.argv[1] == "run":
    for f, m in C[int(sys.argv[2])::int(sys.argv[3])]:
        n = os.path.join(SD, f"{f}_{m:g}"); ed = EDGE(f, m); s = setup(M, f, m, "term", Re=ed, jset=np.array(JS)); np.savetxt(n + ".shells", np.c_[s.r, s.v * 1.02271e-3, s.m, s.jf], fmt="%.12g")
        o = subprocess.run([os.path.join(SD, "blind_same"), f"mu={m:g}", f"a0={dict(canonical=9.3603e-11, alt=1.1312e-10)[f]}", f"edge={ed}", f"ns={s.N // 5}", "eps=0.001", "body=1", "lam=0", f"shells={n}.shells"], capture_output=True, text=True); open(n + ".log", "w").write(o.stdout); print(f, m, "exit", o.returncode, time.strftime("%H:%M:%S"), flush=True)
else:
    L = []; P = lambda t: (L.append(t), print(t)); fm = lambda q: " ".join(f"{x:+.2f}" for x in q); A = []; same = True
    for f, m in C:
        t = open(os.path.join(SD, f"{f}_{m:g}.log")).read(); g = lambda k: np.array([float(x) for x in re.search(rf"^{k}\s*(.*)$", t, re.M).group(1).split()]); b, sb, rb = g("D"), g("swing"), g("r")
        z = np.load(os.path.join(OUT, f"main_{M:.0e}_{f}_{m:g}.npz")); R, D_, sw = score(z, M, f, float(z["edge"])); assert np.abs(rb / R - 1).max() < 0.01, (rb, R); A.append(D_ - b); w = settles(D_, sw) == settles(b, sb); same &= w
        P(f"{f} {m:g}: main {fm(D_)} (swing {sw.max():.2f}); blind program, same start {fm(b)} (swing {sb.max():.2f}); largest difference {np.abs(D_-b).max():.3f}, mean {np.abs(D_-b).mean():.3f}; same word: {w}")
    A = np.abs(np.array(A)); P(f"{'PASS' if A.max() <= .05 and same else 'MISSED'} control 7 repaired: D within 0.05 at {int((A <= .05).sum())} of {A.size} radii, largest {A.max():.3f}, mean {A.mean():.3f}; same words: {same}")
    open(os.path.join(HERE, "clf6_same_start.out"), "w").write("\n".join(L) + "\n")

# CXC4 blind, side view: plan, written before the first graded run

2026-12-23 05:29 EST, from the command date. The offset lies along the line of sight. The runs are those of the first plan; only what is read changes.

- The sky is the plane of x and z; the offset axis y is projected away. All maps, peaks, discs and the mass inside 300 kpc use x and z.
- Closest passage: least distance in space. Scene: first time after it that the distance ON THE SKY has grown to 721 kpc. Speed: rate of that distance.
- A run stops without a scene if the sky distance shrinks again.
- Halves: lens peaks above a tenth of the highest are counted on each side of the middle between the galaxies.
- Plain clock: one stiffness for both halos, with 17 per cent gas. mu 8.77 gives edges of 0.351 and 0.349 Mpc; mu 6.09 gives 0.499 and 0.496.
- Galaxies 1.5e12, theta 0.5 and canonical for the soft clock, 40,000 and 20,000 particles, cells 32 kpc. Two starts first, then hunting to 2,700 and 4,740 km/s. Order: case 1, 2, 3 in parallel with 4; then 6.3, 10, and the plain clock of 0.35 Mpc from above.
- A WINDOW or CANNOT TELL at case 1 is repeated once with cells 1.5 times finer.
- Words as on the page: SHUT from 34.6 with a mass part of 11.8 or more, WINDOW below 16.3 with a mass part below 11.8, else CANNOT TELL.

**Checks of the changed lines, made before this plan (tryout_side.jsonl):** a head-on pass of bodies gives the same from the side and from above (1.5 and 1.5, 2,713 km/s). Bodies that pass at 300 kpc read WINDOW from the side in two tries (0.3 at 2,155, not in the range; 1.2 at 3,285 km/s).
**Known before:** my own results from above (RESULT_BLIND.md) and CXC2's published numbers. The side runs of the first program are not known to me.
**Expected:** closer to head on than from above; SHUT for mu 5 and R 0.5.

## Changed lines, C program (old <, new >)

```
100c100
< static int stepno=0,every=1;static double tf=0,ts=0;
---
> static int stepno=0,every=1,side=0;static double skyd=0;static double tf=0,ts=0;
122c122
< int main(int ac,char**av){if(ac<15)return 1;mode=atoi(av[3]);if(ac>15)every=atoi(av[15]);mu=atof(av[4]);th=atof(av[5]);a0=atof(av[6]);G=atof(av[7]);nx=atoi(av[8]);ny=atoi(av[9]);nz=atoi(av[10]);dx=atof(av[11]);int settle=atoi(av[12]);double tmax=atof(av[13]);alpha=atof(av[14]);
---
> int main(int ac,char**av){if(ac<15)return 1;mode=atoi(av[3]);if(ac>15)every=atoi(av[15]);if(ac>16)side=atoi(av[16]);mu=atof(av[4]);th=atof(av[5]);a0=atof(av[6]);G=atof(av[7]);nx=atoi(av[8]);ny=atoi(av[9]);nz=atoi(av[10]);dx=atof(av[11]);int settle=atoi(av[12]);double tmax=atof(av[13]);alpha=atof(av[14]);
139c139
<       double d[3],v[3],s=0,r=0,vv=0;for(int c=0;c<3;c++){d[c]=gal[0][c]-gal[1][c];v[c]=gv[0][c]-gv[1][c];s+=d[c]*d[c];r+=d[c]*v[c];vv+=v[c]*v[c];}sep=sqrt(s);rate=r/sep;if(!isfinite(sep)){redo=1;break;}if(sep<smin){smin=sep;vp=sqrt(vv);tp=t;}
---
>       double d[3],v[3],s=0,r=0,vv=0;for(int c=0;c<3;c++){d[c]=gal[0][c]-gal[1][c];v[c]=gv[0][c]-gv[1][c];s+=d[c]*d[c];r+=d[c]*v[c];vv+=v[c]*v[c];}sep=sqrt(s);rate=r/sep;double sky=sep;if(side){sky=sqrt(d[0]*d[0]+d[2]*d[2]);rate=(d[0]*v[0]+d[2]*v[2])/sky;}skyd=sky;if(!isfinite(sep)){redo=1;break;}if(sep<smin){smin=sep;vp=sqrt(vv);tp=t;}
141c141
<       if(sep>smin+.02&&rate>0&&sep>=.721){scene=1;break;}if((rate<0&&t>tp+.03&&sep>smin+.02)||t>tmax)break;}}
---
>       if(sep>smin+.02&&rate>0&&sky>=.721){scene=1;break;}if((rate<0&&t>tp+(side?.06:.03)&&sep>smin+.02)||t>tmax)break;}}
143c143
<   printf("RESULT {\"scene\": %d, \"sep\": %.5f, \"rate\": %.5f, \"smin\": %.5f, \"vpass\": %.4f, \"tpass\": %.4f, \"t\": %.4f, \"dp\": %.6f, \"steps\": %d, \"maxres\": %.5f, \"wall\": %.1f, \"grid_s\": %.1f, \"sph_s\": %.1f, \"nan\": %d}\n",scene,sep,rate,smin,vp,tp,t,dp,stepno,maxres,now()-T0,tf,ts,redo);
---
>   printf("RESULT {\"scene\": %d, \"sep\": %.5f, \"skysep\": %.5f, \"rate\": %.5f, \"smin\": %.5f, \"vpass\": %.4f, \"tpass\": %.4f, \"t\": %.4f, \"dp\": %.6f, \"steps\": %d, \"maxres\": %.5f, \"wall\": %.1f, \"grid_s\": %.1f, \"sph_s\": %.1f, \"nan\": %d}\n",scene,sep,skyd,rate,smin,vp,tp,t,dp,stepno,maxres,now()-T0,tf,ts,redo);
```

## Changed lines, reading program

```
26,27c26,27
< def sim(a, b, mode, mu, th, a0, G, n, dx, settle, tmax, log, alpha=1., every=2):
<     with open(log, "w") as f: subprocess.run([H + "/soft_sph", a, b, str(mode), *map(str, (mu, th, a0, G, *n, dx, settle, tmax, alpha, every))], stdout=f, check=True)
---
> def sim(a, b, mode, mu, th, a0, G, n, dx, settle, tmax, log, alpha=1., every=2, side=0):
>     with open(log, "w") as f: subprocess.run([H + "/soft_sph_side", a, b, str(mode), *map(str, (mu, th, a0, G, *n, dx, settle, tmax, alpha, every, side))], stdout=f, check=True)
68,69c68,70
< def grade(fn, mg):
<     _, g, gv, o, _ = read(fn); (xc, vc, mc, _, _, tc, _), (xg, _, m2, K, _, tg, rho) = o; g2 = g[:, :2]; S = smap(np.r_[xc, xg, g], np.r_[mc, m2, [mg]*2]); Xr = blur(smap(xg, m2*rho*np.sqrt(K*rho**(2/3)))); out = {}
---
> def grade(fn, mg, side):
>     _, g, gv, o, _ = read(fn); (xc, vc, mc, _, _, tc, _), (xg, _, m2, K, _, tg, rho) = o; sw = [0, 2, 1] if side else [0, 1, 2]; g, xc, xg = g[:, sw], xc[:, sw], xg[:, sw];  # side view: the sky is x and z
>     g2 = g[:, :2]; S = smap(np.r_[xc, xg, g], np.r_[mc, m2, [mg]*2]); Xr = blur(smap(xg, m2*rho*np.sqrt(K*rho**(2/3)))); out = {}
73c74
<         out[f"map{int(1000*k)}"] = dict(chi(gal, [disc(B, px[i]) for i in ip], d, s), d=d, s=s, gal=gal, npeaks=[len(pl), len(px)])
---
>         out[f"map{int(1000*k)}"] = dict(chi(gal, [disc(B, px[i]) for i in ip], d, s), d=d, s=s, gal=gal, npeaks=[len(pl), len(px)], half=[int((((pl - g2[0])@u) < np.linalg.norm(g2[1] - g2[0])/2).sum()), int((((pl - g2[0])@u) >= np.linalg.norm(g2[1] - g2[0])/2).sum())])
80c81
<     for k, v in dict(ft="canonical", th=.5, mode="soft", mg=1.5, gas=.17, lens=1., res=1., dx=.032, alpha=1.).items(): j.setdefault(k, v)
---
>     for k, v in dict(ft="canonical", th=.5, mode="soft", mg=1.5, gas=.17, lens=1., res=1., dx=.032, alpha=1., side=1, out="runs_side").items(): j.setdefault(k, v)
84c85
<         v = q*vff; vo = [np.array([v*f2, 0, 0]), np.array([-v*f1, 0, 0])]; key = "_".join(str(j[k]) for k in ("mode", "ft", "th", "mu", "b", "mg", "gas", "lens", "res", "dx", "alpha")) + f"_x{q:.3f}"; a = f"{X}/{key}.in"; o = f"{X}/{key}.out"
---
>         v = q*vff; vo = [np.array([v*f2, 0, 0]), np.array([-v*f1, 0, 0])]; key = "_".join(str(j[k]) for k in ("mode", "ft", "th", "mu", "b", "mg", "gas", "lens", "res", "dx", "alpha")) + ("_side" if j["side"] else "_above") + f"_x{q:.3f}"; a = f"{X}/{key}.in"; o = f"{X}/{key}.out"
86c87
<         n = (int(np.ceil(5.1/j["dx"]/16)*16), int(np.ceil(2.5/j["dx"]/16)*16), int(np.ceil(2.4/j["dx"]/16)*16)); r = sim(a, o, MODE[j["mode"]], j["mu"], j["th"], A0[j["ft"]], G0, n, j["dx"], 0, 3., f"{X}/{key}.log", j["alpha"]); os.remove(a)
---
>         n = (int(np.ceil(5.1/j["dx"]/16)*16), int(np.ceil(2.5/j["dx"]/16)*16), int(np.ceil(2.4/j["dx"]/16)*16)); r = sim(a, o, MODE[j["mode"]], j["mu"], j["th"], A0[j["ft"]], G0, n, j["dx"], 0, 3., f"{X}/{key}.log", j["alpha"], side=j["side"]); os.remove(a)
88,89c89,90
<         if r["scene"]: r["read"] = grade(o, j["mg"]/100)
<         if os.path.exists(o) and not j.get("keep"): os.remove(o)
---
>         if r["scene"]: r["read"] = grade(o, j["mg"]/100, j["side"])
>         if os.path.exists(o) and j.get("drop"): os.remove(o)
91c92
<         w = r.get("read", {}).get("map50", {}); print(time.strftime("%H:%M:%S"), key, "speed %.0f" % y, w.get("word"), "chi2 %.1f = %.1f + %.1f" % (w["chi2"], w["mass"], w["peaks"]) if w else "", "dS", np.round(w.get("dS", []), 2), "closest %.0f kpc at %.0f km/s" % (1000*r["smin"], 1000*r["vpass"]), "dp %.4f res %.3f wall %.0f" % (r["dp_share"], r["maxres"], r["wall"]), flush=True); got.append((q, y)); return y
---
>         w = r.get("read", {}).get("map50", {}); print(time.strftime("%H:%M:%S"), key, "speed %.0f" % y, w.get("word"), "chi2 %.1f = %.1f + %.1f" % (w["chi2"], w["mass"], w["peaks"]) if w else "", "dS", np.round(w.get("dS", []), 2), "closest %.0f kpc at %.0f km/s" % (1000*r["smin"], 1000*r["vpass"]), "half", w.get("half"), "gas lag", np.round(w.get("s", [])), "dp %.4f res %.3f wall %.0f" % (r["dp_share"], r["maxres"], r["wall"]), flush=True); got.append((q, y)); return y
```

sha256:
f6b00dc2bcb970cdc10088765814c3f5a37bd08c5f0aaa5a32622f8d2b54b1e9  soft_sph_side.c
12404e214b0816b1c65d738a26118ab369e51eb5fc9c844e4807d329bae94434  scene_side.py
f59d28077683254e5937f4bd40a8dad99008096defc3e56eb3112af78e22e3d0  rest.c
27fc459294a06a373420f75c89e6facd5aaa3debc697034bb6fecf9da44fa4cf  halo.py
e786a48785c9cc93cada83da4f229e71ba7c91991f04e2e3dab1c957022d2ce0  lists/S0
8c5b69b54bb4d457a74860dc456f2b13b5ea56476c8374e4302230a0087d5dec  lists/S1
0a77e25ec07c8a67c226a04d8b458259ee6b2b1799d1d61c06aa37a1b5613e24  lists/S2
ac00b94559ed03b0c8658c82c1dcb527d4276a9bbe94c7c0d209ff8ff738eb42  lists/S3

CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled

**After the plan:** lists F1 to F4 (finer cells for R 0.35, mu 8 and mu 10; twice the particles for mu 8) and grade_side.py were written after the first side results.

CXC4 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled

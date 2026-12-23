"""CXC1/CXC2 blind: tunes the start speed until the galaxies, first time 721 kpc apart after the closest passage, part at the asked speed
within 5 per cent. usage: scene.py LISTFILE; each line: guess, then the arguments of scene5b.py"""
import sys, runpy, json, os, traceback, time, warnings, glob
warnings.filterwarnings("ignore"); sys.path.insert(0, '../CXC1_clocks_cannot_cross/blind'); H = os.path.dirname(os.path.abspath(__file__)); os.makedirs("runs_b", exist_ok=True)
def one(args, vf):
    sys.argv = ["x"] + args + ["--vf", f"{vf:.5g}", "--out", "runs_b"]
    try: runpy.run_path(os.path.join(H, "scene5b.py"), run_name="__main__")
    except SystemExit: pass
    r = json.load(open(max(glob.glob("runs_b/*.json"), key=os.path.getmtime))) if False else None
def getr(args, vf):
    before = time.time(); one(args, vf); f = [q for q in glob.glob("runs_b/*.json") if os.path.getmtime(q) >= before and f"_vf{vf:.4g}_" in q]
    import argparse; tw = "--twin" in args; f = [q for q in f if os.path.basename(q).startswith("twin" if tw else "clock") and f"_R{float(args[args.index('--R')+1]):g}_b{float(args[args.index('--b')+1]):g}_" in q]
    return json.load(open(f[0]))
for l in open(sys.argv[1]).read().splitlines():
    if not l.strip() or l[0] == "#": continue
    w = l.split(); vf = float(w[0]); args = w[1:]; want = float(args[args.index("--scene") + 1]); lo = (0., None); hi = (5., None); tries = []; print("==", l, time.strftime("%H:%M:%S"), flush=True)
    try:
        for k in range(9):
            vf = float(f"{vf:.4g}"); r = getr(args, vf); y = r["rate"] if r["scene"] else 0.; tries.append((vf, y)); print("try", vf, "speed in scene", round(y), "wall", round(r["wall"]), flush=True)
            if abs(y / want - 1) <= .05: r["fits"] = True; break
            if y < want: lo = (vf, y)
            else: hi = (vf, y)
            if y == 0: vf = min(vf * 1.3, 5) if hi[1] is None else .5 * (vf + hi[0])
            else:
                p = [q for q in tries if q[1] > 0]
                sl = (p[-1][1] - p[-2][1]) / (p[-1][0] - p[-2][0]) if len(p) > 1 and p[-1][0] != p[-2][0] else 2500.
                vf = vf + (want - y) / max(sl, 600.); 
                if not lo[0] < vf < hi[0]: vf = .5 * (lo[0] + hi[0])
            if vf >= 5 and tries[-1][0] >= 5: break
        r["tries"] = tries; r["args"] = l; r.setdefault("fits", False); json.dump(r, open("runs_b/FINAL_" + r["name"] + ".json", "w"))
    except Exception: traceback.print_exc()
    print("== done", flush=True)

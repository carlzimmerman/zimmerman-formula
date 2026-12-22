import json,sys,os
H=os.path.dirname(os.path.abspath(__file__))
import numpy as np
for f in sys.argv[1:]:
    L=[json.loads(l) for l in open(f"{H}/rp_B2_{f}.jsonl")]; J=L[1:]; E=np.array([j["E"] for j in J]); K=np.array([j["K"] for j in J]); T=np.array([j["t"] for j in J])/977.8; X=np.array([j["com"] for j in J]); Vc=np.array([j["vcom"] for j in J]); Ce=np.array([j["centre"] for j in J]); d=lambda A:np.linalg.norm(A,axis=1)
    print(f"{f}: to {J[-1]['t']:.0f} Myr; energy off by at most {abs(E-E[0]).max()/K[0]:.1e} of kinetic; particles outside {max(j['out'] for j in J)}; spin change {J[-1]['Lz']/J[0]['Lz']-1:.1e}")
    print(f"   centre of mass: moved {d(X)[-1]:.3f} kpc, mean speed {d(X)[-1]/T[-1]:.3f} km/s, largest speed {d(Vc).max():.3f}; densest centre: moved {d(Ce-Ce[0])[-1]:.3f} kpc, {d(Ce-Ce[0])[-1]/T[-1]:.3f} km/s; largest gap between them {d(Ce-X).max():.3f} kpc")
    print(f"   lumps beyond 1 length: largest mass share {max(j['lump'] for j in J):.4f}, end {J[-1]['lump']:.4f}; beyond half a length {max(j['lump_in'] for j in J):.4f}; highest density over the ring mean {max(j['lump_max'] for j in J):.2f}, end {J[-1]['lump_max']:.2f}")
    print("   t, thick at 2 lengths (rms, median), half-mass R, R10, R90, random speed at 2 lengths, two-wave by radius, one-wave, COM speed, peaks")
    for j in J[::max(1,len(J)//int(os.environ.get('ROWS',10)))]+[J[-1]]: print("  ",round(j["t"]),[round(a,3) for a in j["thick2"]],round(j["r_half"],2),round(j["r10"],2),round(j["r90"],2),round(j["sR2"],1),j["A"]["2"],j["A"]["1"],round(float(np.linalg.norm(j["vcom"])),3),j["peaks"])

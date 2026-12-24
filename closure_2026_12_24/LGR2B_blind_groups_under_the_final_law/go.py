"""LGR2B runs. python3 go.py SEED BODY canonical|alt DRAW VARIANT  -> _external_data/lgr2b/SEED_BODY_FOOT_DRAW_VARIANT.npz, can be resumed.
VARIANT: vote | allmeet (row f) | half (row b) | old (known answer d: GWP13's law in LGR1B's own class). Seed 0: LGR1B's round start."""
from law import *
def halve(seed, B, fine, x, v, m, nc, info):
    """row b: every light cold point becomes two of half its weight, a quarter of a place apart from its middle each way along the diagonal, the displacement read there from the same waves"""
    psi, _ = field(seed, B); q, qb, keep, bl = places(B); L = box(B); d1 = L / NG; k = 2 * np.pi * np.fft.fftfreq(NG, d1); kr = 2 * np.pi * np.fft.rfftfreq(NG, d1); ff = (fine & info['keep']).repeat(2, 0).repeat(2, 1).repeat(2, 2); n = info['nfine']
    z = 30.; a = 1 / 31.; D = grow(z) / grow(0); f = (Om * 31 ** 3 * H0 ** 2 / H(z) ** 2) ** .55; X, V = [], []
    for sg in (-1, 1):
        ph = np.exp(1j * sg * d1 / 4 * (k[:, None, None] + k[None, :, None] + kr[None, None, :])); S = np.stack([np.fft.irfftn(np.fft.rfftn(psi[..., c]) * ph, (NG,) * 3, axes=(0, 1, 2)) for c in range(3)], -1)[ff]; Q = q[ff] + sg * d1 / 4; y = a * (Q + D * S); X.append(y); V.append(H(z) * y + a * f * H(z) * D * S)
    return np.r_[X[0], X[1], x[n:]], np.r_[V[0], V[1], v[n:]], np.r_[np.full(2 * n, m[0] / 2), m[n:]], nc + n
def main(seed, st, foot, draw, var):
    out = fnew(seed, st, foot, draw, var)
    if os.path.exists(out): return
    B = body(st); fine = np.load(fold('coarse', seed, st))['fine'] if seed else np.sqrt((places(B)[1] ** 2).sum(-1)) < (3 * 1.2 * 6.41 * B['Mt'] / (4 * np.pi * RHO)) ** (1 / 3)
    if seed == 131 and var != 'old': fine = R1.wider(seed, st, 'canonical', B, fine)
    x, v, m, nc, t0, info = begin(seed, B, fine)
    if var == 'half': x, v, m, nc = halve(seed, B, fine, x, v, m, nc, info)
    cls = lib.Run if var == 'old' else Final; S = cls(x, v, m, nc, t0, B, foot, seed=1000 * draw + seed); S.still = var != 'allmeet'; name = f'{seed} body {st} {foot} draw {draw} {var}'
    print(f"{name}: {nc} cold points, {info['nfine']} light places, {info['nheavy']} heavy, {info['nfar']} far, {info['nord']} ordinary, light point {m[0]:.2e}e12", flush=True)
    O, fell = R1.go(S, .2 * box(B) / NG, name, ck=out + '.ck'); bk = np.concatenate(S.brk) if S.brk else np.zeros((0, 2))
    np.savez(out + '.part.npz', **O, led=S.led, cnt=getattr(S, 'cnt', 0), brk=bk, calm=S.calm, x=S.x.astype(np.float32), v=S.v.astype(np.float32), m=S.m, nc=nc, xb=S.xb, share=S.mb / B['Mt'], n1=len(fell['z1']), n2=len(fell['z2']), n05=len(fell['z05']), z1=fell['z1'], z2=fell['z2'], z05=fell['z05']); os.replace(out + '.part.npz', out); os.path.exists(out + '.ck') and os.remove(out + '.ck')
    if var != 'old': print(f"{name}: odds drawn from, meetings drawn, odds asked for by the separate count (light; heavy): {S.cnt.round(0).tolist()}", flush=True)
if __name__ == '__main__': a = sys.argv; main(int(a[1]), int(a[2]), a[3], int(a[4]), a[5])

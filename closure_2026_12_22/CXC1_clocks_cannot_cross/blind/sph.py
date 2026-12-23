"""CXC1 blind program, part 1: smoothed-particle fluid + mesh gravity on the graphics processor.
Units: Mpc, 1000 km/s, 1e14 Msun. Time unit 0.97779 Gyr."""
import math, numpy as np, torch
DEV = torch.device("mps"); F = torch.float32
G0 = 0.4300917; TGYR = 0.977792
LEAF = 32

def kd_order(x):
    """balanced k-d ordering; len(x) must be LEAF*2^L"""
    N = x.shape[0]; L = int(round(math.log2(N // LEAF)))
    order = torch.arange(N, device=x.device)
    for l in range(L):
        nb = 2 ** l
        xb = x[order].view(nb, -1, 3)
        ax = (xb.amax(1) - xb.amin(1)).argmax(1)
        key = xb.gather(2, ax.view(nb, 1, 1).expand(nb, xb.shape[1], 1)).squeeze(2)
        s = torch.argsort(key, dim=1)
        order = order.view(nb, -1).gather(1, s).reshape(-1)
    return order

SHADER = """
#include <metal_stdlib>
using namespace metal;
inline float2 ker(float u) {              // cubic spline, support 1: value and slope
    float a = max(1.f - u, 0.f), b = max(.5f - u, 0.f); float s = 2.5464790895f;
    return float2(s * (2 * a * a * a - 8 * b * b * b), s * (-6 * a * a + 24 * b * b)); }
inline float box2(float3 p, float4 lo, float4 hi) { float3 d = max(max(lo.xyz - p, p - hi.xyz), 0.f); return dot(d, d); }
// xm: place, mass. vk: speed, pressure constant. par: nngb, Hmin, gam, press, alpha, beta
kernel void dens(device const float4* xm [[buffer(0)]], device const float4* vk [[buffer(1)]], device float* H [[buffer(2)]],
                 device const float4* lo [[buffer(3)]], device const float4* hi [[buffer(4)]], device float4* out [[buffer(5)]],
                 device float* bal [[buffer(6)]], constant float* par [[buffer(7)]], constant uint& nl [[buffer(8)]], uint i [[thread_position_in_grid]]) {
    float3 p = xm[i].xyz; float mi = xm[i].w; if (mi <= 0) { out[i] = float4(1e-20f, 1, 0, 0); bal[i] = 0; return; }
    float h = H[i], rho = 0, dr = 0, hu = h, div = 0; float3 cu = 0;
    for (int it = 0; it < 12; it++) {
        rho = 0; dr = 0; div = 0; cu = 0; hu = h; float h2 = h * h, ih = 1 / h;
        for (uint l = 0; l < nl; l++) { if (box2(p, lo[l], hi[l]) >= h2) continue;
            for (uint j = l * 32; j < l * 32 + 32; j++) { float3 d = p - xm[j].xyz; float r2 = dot(d, d); if (r2 >= h2) continue;
                float u = sqrt(r2) * ih; float2 w = ker(u) * xm[j].w; rho += w.x; dr += 3 * w.x + u * w.y;
                if (r2 > 1e-13f) { float3 g = d * (w.y / (u * h)); float3 dv = vk[i].xyz - vk[j].xyz; div -= dot(g, dv); cu += cross(dv, g); } } }
        float i3 = ih * ih * ih; rho *= i3; dr *= -i3 * ih; float cn = 4.18879020479f * h2 * h / mi, gg = rho * cn - par[0], dg = 3 * rho * cn * ih + dr * cn;   // mass inside the kernel grows with h, so this root is safe
        float hn = h - gg / max(dg, 1e-3f * ih * rho * cn); if (!(hn > 0)) hn = h; hn = clamp(hn, .8f * h, 1.25f * h); hn = max(hn, par[1]);
        if (abs(hn - h) < 1e-3f * h) break; h = hn; }
    H[i] = hu; float gam = par[2]; float P = par[3] * vk[i].w * pow(rho, gam); float c = sqrt(gam * P / rho);
    float i4 = 1 / (hu * hu * hu * hu); div = abs(div) * i4 / rho; float cl = length(cu) * i4 / rho;
    out[i] = float4(rho, clamp(1 + hu / (3 * rho) * dr, .2f, 3.f), P, c); bal[i] = div / (div + cl + 1e-4f * c / hu + 1e-8f); }
kernel void force(device const float4* xm [[buffer(0)]], device const float4* vk [[buffer(1)]], device const float* H [[buffer(2)]],
                 device const float4* lo [[buffer(3)]], device const float4* hi [[buffer(4)]], device const float4* st [[buffer(5)]],
                 device const float* bal [[buffer(6)]], constant float* par [[buffer(7)]], constant uint& nl [[buffer(8)]], device float4* acc [[buffer(9)]],
                 device float* dt [[buffer(10)]], uint i [[thread_position_in_grid]]) {
    float3 p = xm[i].xyz; float mi = xm[i].w; acc[i] = 0; dt[i] = 1e3; if (mi <= 0) return;
    float h = H[i], h2 = h * h; float rho = st[i].x, fi = st[i].z / (st[i].y * rho * rho), c = st[i].w; float3 a = 0; float ud = 0, mm = 0; float i4 = 1 / (h2 * h2);
    for (uint l = 0; l < nl; l++) { float hl = max(h, lo[l].w); if (box2(p, lo[l], hi[l]) >= hl * hl) continue;
        for (uint j = l * 32; j < l * 32 + 32; j++) { float3 d = p - xm[j].xyz; float r2 = dot(d, d), hj = H[j]; if (r2 >= max(h2, hj * hj) || r2 < 1e-13f || xm[j].w <= 0) continue;
            float r = sqrt(r2), gi = ker(r / h).y * i4 / r, gj = ker(r / hj).y / (hj * hj * hj * hj) / r, rj = st[j].x;
            float3 dv = vk[i].xyz - vk[j].xyz; float vr = dot(dv, d), Pi = 0;
            if (vr < 0) { float hb = .25f * (h + hj), mu = hb * vr / (r2 + .01f * hb * hb), cb = .5f * (c + st[j].w); mm = max(mm, -mu);
                Pi = (-par[4] * cb * mu + par[5] * mu * mu) / (.5f * (rho + rj)) * .5f * (bal[i] + bal[j]); }
            float fj = st[j].z / (st[j].y * rj * rj), gb = .5f * (gi + gj), mj = xm[j].w;
            a -= mj * (fi * gi + fj * gj + Pi * gb) * d; ud += .5f * mj * Pi * vr * gb; } }
    acc[i] = float4(a, ud); dt[i] = .5f * h / (c + 1.2f * (par[4] * c + par[5] * mm)); }
kernel void pull(device const float4* x [[buffer(0)]], device const float* ph [[buffer(1)]], device float4* acc [[buffer(2)]], constant float* par [[buffer(3)]],
                 constant int& n [[buffer(4)]], uint i [[thread_position_in_grid]]) {
    // par: half, dx, G*M, centre of mass
    float3 q = (x[i].xyz + par[0]) / par[1] - .5f, f = floor(q); int3 k = int3(f); f = q - f;
    if (any(k < 2) || any(k > n - 4)) { float3 r = x[i].xyz - float3(par[3], par[4], par[5]); float s = dot(r, r) + 1e-6f; acc[i] = float4(-par[2] * r / (s * sqrt(s)), 0); return; }
    float3 a = 0; int sx = n * n, sy = n;
    for (int c = 0; c < 8; c++) { int3 o = int3(c & 1, (c >> 1) & 1, c >> 2); float3 w3 = select(1 - f, f, o == 1); float w = w3.x * w3.y * w3.z;
        int id = (k.x + o.x) * sx + (k.y + o.y) * sy + k.z + o.z;
        a.x += w * (8 * (ph[id + sx] - ph[id - sx]) - (ph[id + 2 * sx] - ph[id - 2 * sx]));
        a.y += w * (8 * (ph[id + sy] - ph[id - sy]) - (ph[id + 2 * sy] - ph[id - 2 * sy]));
        a.z += w * (8 * (ph[id + 1] - ph[id - 1]) - (ph[id + 2] - ph[id - 2])); }
    acc[i] = float4(-a / (12 * par[1]), 0); }
"""
LIB = torch.mps.compile_shader(SHADER)
def f4(a, b): return torch.cat([a, b[:, None]], 1).contiguous()

class Fluid:
    """entropic particles: P = K rho^gam. heat: shock heat goes into K, or is thrown away. All pairs inside either kernel are found by boxes, none is dropped."""
    def __init__(s, x, m, K, gam, heat, nngb=45, alpha=1.0, beta=2.0, Hmin=0.012):
        s.m = m; s.K = K; s.gam = gam; s.heat = heat; s.nngb = nngb; s.alpha = alpha; s.beta = beta; s.Hmin = Hmin; s.press = 1.0
        s.o = None; s.H = None; s.dK = torch.zeros_like(K); s.over = 0.0; s.cfl = .35
        n = len(m); s.N = LEAF * 2 ** max(1, math.ceil(math.log2(n / LEAF))); k = s.N - n
        s.pad = 60 + torch.rand((k, 3), device=DEV); s.z = torch.zeros(k, device=DEV)
    def seedH(s, rho): s.H = torch.clamp((3 * s.nngb * s.m / (4 * math.pi * rho)) ** (1 / 3), min=s.Hmin)
    def forces(s, x, v, rebuild):
        n = len(x); xp = torch.cat([x, s.pad])
        if rebuild or s.o is None: s.o = kd_order(xp)
        o = s.o; nl = s.N // LEAF
        xm = f4(xp, torch.cat([s.m, s.z]))[o]; vk = f4(torch.cat([v, 0 * s.pad]), torch.cat([s.K, s.z]))[o]; H = torch.cat([s.H, s.z + 1e-3])[o]
        xb = xm[:, :3].reshape(nl, LEAF, 3); lo, hi = xb.amin(1), xb.amax(1); one = torch.zeros(nl, device=DEV)
        st = torch.empty((s.N, 4), device=DEV); bal = torch.empty(s.N, device=DEV); acc = torch.empty((s.N, 4), device=DEV); dt = torch.empty(s.N, device=DEV)
        par = [float(q) for q in (s.nngb, s.Hmin, s.gam, s.press, s.alpha, s.beta)]
        LIB.dens(xm, vk, H, f4(lo, one), f4(hi, one), st, bal, par, nl, threads=s.N)
        LIB.force(xm, vk, H, f4(lo, H.view(nl, LEAF).amax(1)), f4(hi, one), st, bal, par, nl, acc, dt, threads=s.N)
        s.keep = (getattr(s, 'keep', (None,))[-1], (xm, vk, H, lo, hi, one, st, bal, acc, dt, o))   # hold the buffers over the next call
        i = torch.empty_like(o); i[o] = torch.arange(s.N, device=DEV); i = i[:n]
        s.H = H[i]; q = st[i]; s.rho, s.om, s.P, s.c = q[:, 0], q[:, 1], q[:, 2], q[:, 3]; a = acc[i]; s.udot = a[:, 3]
        s.dK = (s.gam - 1) * s.udot / s.rho ** (s.gam - 1) if s.heat else torch.zeros_like(s.udot)
        s.dt = s.cfl * dt.amin()
        return a[:, :3]

class Mesh:
    """isolated gravity: cloud-in-cell, zero-padded transform, softened 1/r"""
    def __init__(s, half, n, G):
        s.n = n; s.half = half; s.dx = 2 * half / n; s.G = G; p = 2 * n; s.p = p
        i = torch.arange(p, device=DEV); i = torch.minimum(i, p - i).to(F) * s.dx
        g = -G / torch.sqrt(i[:, None, None] ** 2 + i[None, :, None] ** 2 + i[None, None, :] ** 2 + (0.6 * s.dx) ** 2)
        s.gk = torch.fft.rfftn(g).real.clone(); del g
        s.off = torch.tensor([[a, b, c] for a in (0, 1) for b in (0, 1) for c in (0, 1)], device=DEV)
    def cic(s, x):
        q = (x + s.half) / s.dx - 0.5; i = torch.floor(q); f = q - i
        ins = ((i >= 2) & (i <= s.n - 4)).all(1); i = torch.clamp(i, 2, s.n - 4).long()
        w = torch.stack([1 - f, f], 1)                 # (N,2,3)
        ws = torch.stack([w[:, o[0], 0] * w[:, o[1], 1] * w[:, o[2], 2] for o in s.off.tolist()], 1)
        ids = torch.stack([((i[:, 0] + o[0]) * s.n + i[:, 1] + o[1]) * s.n + i[:, 2] + o[2] for o in s.off.tolist()], 1)
        return ids, ws, ins
    def solve(s, x, m):
        ids, w, ins = s.cic(x); n = s.n
        d = torch.zeros(n ** 3, device=DEV); d.index_add_(0, ids.reshape(-1), (w * (m * ins)[:, None]).reshape(-1))
        k = torch.fft.rfftn(d.view(n, n, n), s=(s.p,) * 3)
        phi = torch.fft.irfftn(k * s.gk, s=(s.p,) * 3)[:n, :n, :n].contiguous(); del k
        s.phi = phi.reshape(-1).contiguous(); s.mt = (m * ins).sum(); s.cm = (x * (m * ins)[:, None]).sum(0) / s.mt
        return ids, w, ins
    def acc(s, x, *a):
        out = torch.empty((len(x), 4), device=DEV)
        LIB.pull(f4(x, x[:, 0] * 0), s.phi, out, torch.cat([torch.tensor([s.half, s.dx], device=DEV, dtype=F), (s.G * s.mt)[None], s.cm]), s.n, threads=len(x)); return out[:, :3]

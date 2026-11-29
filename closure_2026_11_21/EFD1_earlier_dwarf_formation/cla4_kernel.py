"""CLA4 fused direct-sum gravity kernel (MLX custom Metal kernel, float32, Plummer softening, pairwise differences).
acc_i = sum_j m_j (x_j - x_i) / (|x_j - x_i|^2 + e2)^1.5  (self term is zero). Used by cla4_nbody.py in place of CLA3's
torch matmul-expansion kernel (same physics; the expansion |xi|^2 - 2 xi.xj + |xj|^2 is replaced by the direct difference).
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import numpy as np
import mlx.core as mx
TG = 256
_SRC = """
    uint i = thread_position_in_grid.x;
    uint lid = thread_position_in_threadgroup.x;
    int n = nn[0];
    float e2 = ee[0];
    threadgroup float4 sh[256];
    float3 xi = float3(0.0f);
    if ((int)i < n) xi = float3(pos[3*i], pos[3*i+1], pos[3*i+2]);
    float3 acc = float3(0.0f);
    for (int base = 0; base < n; base += 256) {
        int j = base + (int)lid;
        sh[lid] = (j < n) ? float4(pos[3*j], pos[3*j+1], pos[3*j+2], ms[j]) : float4(0.0f);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        #pragma unroll 16
        for (int k = 0; k < 256; k++) {
            float4 p = sh[k];
            float3 d = p.xyz - xi;
            float r2 = dot(d, d) + e2;
            float inv = rsqrt(r2);
            acc += (p.w * inv * inv * inv) * d;
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if ((int)i < n) { out[3*i] = acc.x; out[3*i+1] = acc.y; out[3*i+2] = acc.z; }
"""
_K = mx.fast.metal_kernel(name="cla4_direct_sum", input_names=["pos", "ms", "nn", "ee"], output_names=["out"], source=_SRC)
def accel_np(pos, m, e2):
    """pos (N,3) float32, m (N,) float32 -> (N,3) float32 sum_j m_j d / (r^2+e2)^1.5 (no G)."""
    n = pos.shape[0]; ng = ((n + TG - 1) // TG) * TG
    o = _K(inputs=[mx.array(np.ascontiguousarray(pos, np.float32).reshape(-1)), mx.array(np.ascontiguousarray(m, np.float32)),
                   mx.array(np.array([n], np.int32)), mx.array(np.array([e2], np.float32))],
           grid=(ng, 1, 1), threadgroup=(TG, 1, 1), output_shapes=[(n * 3,)], output_dtypes=[mx.float32])[0]
    mx.eval(o); return np.array(o).reshape(n, 3)

_SRCP = """
    uint i = thread_position_in_grid.x;
    uint lid = thread_position_in_threadgroup.x;
    int n = nn[0];
    float e2 = ee[0];
    threadgroup float4 sh[256];
    float3 xi = float3(0.0f);
    if ((int)i < n) xi = float3(pos[3*i], pos[3*i+1], pos[3*i+2]);
    float phi = 0.0f;
    for (int base = 0; base < n; base += 256) {
        int j = base + (int)lid;
        sh[lid] = (j < n) ? float4(pos[3*j], pos[3*j+1], pos[3*j+2], ms[j]) : float4(0.0f);
        threadgroup_barrier(mem_flags::mem_threadgroup);
        for (int k = 0; k < 256; k++) {
            float4 p = sh[k];
            float3 d = p.xyz - xi;
            phi -= p.w * rsqrt(dot(d, d) + e2);
        }
        threadgroup_barrier(mem_flags::mem_threadgroup);
    }
    if ((int)i < n) out[i] = phi;
"""
_KP = mx.fast.metal_kernel(name="cla4_direct_pot", input_names=["pos", "ms", "nn", "ee"], output_names=["out"], source=_SRCP)
def pot_np(pos, m, e2):
    """softened potential per particle without G (includes the self term -m_i / eps)."""
    n = pos.shape[0]; ng = ((n + TG - 1) // TG) * TG
    o = _KP(inputs=[mx.array(np.ascontiguousarray(pos, np.float32).reshape(-1)), mx.array(np.ascontiguousarray(m, np.float32)),
                    mx.array(np.array([n], np.int32)), mx.array(np.array([e2], np.float32))],
            grid=(ng, 1, 1), threadgroup=(TG, 1, 1), output_shapes=[(n,)], output_dtypes=[mx.float32])[0]
    mx.eval(o); return np.array(o)

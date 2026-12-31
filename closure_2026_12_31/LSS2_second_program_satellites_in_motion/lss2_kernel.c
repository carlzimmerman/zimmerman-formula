/* LSS2: the sums over the bits, compiled. Each routine does what the lines of lss2.py marked "reference" do;
   lss2_checks.py c5 holds the two against each other. Plain C, one thread, no fast-math. */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define KMAX 96
#define MMAX 192

/* 1. distance from the middle, direction, harmonics Y, r grad Y, and powers of the distance, for every bit */
void k_harm(int64_t N, int L, int K, int nm, const double *x, const double *cen, double smin,
            const int *ea, const int *eb, const int *ec, const int *mlo, const int *mhi, const double *C, const int *lk,
            double *r, double *rs, double *n, double *Y, double *T, double *rp)
{
    for (int64_t i = 0; i < N; i++) {
        double d0 = x[3 * i] - cen[0], d1 = x[3 * i + 1] - cen[1], d2 = x[3 * i + 2] - cen[2];
        double rr = sqrt(d0 * d0 + d1 * d1 + d2 * d2), q = rr > 1e-12 ? rr : 1e-12, u[3] = {d0 / q, d1 / q, d2 / q};
        double s_ = rr > smin ? rr : smin, *p = rp + i * (L + 2), pw[3][12], mo[MMAX], mx[MMAX], my[MMAX], mz[MMAX];
        r[i] = rr; rs[i] = s_; n[3 * i] = u[0]; n[3 * i + 1] = u[1]; n[3 * i + 2] = u[2];
        p[0] = 1.; for (int l = 1; l <= L + 1; l++) p[l] = p[l - 1] * s_;
        for (int c = 0; c < 3; c++) { pw[c][0] = 1.; for (int e = 1; e <= L; e++) pw[c][e] = pw[c][e - 1] * u[c]; }
        for (int j = 0; j < nm; j++) {
            int a = ea[j], b = eb[j], c = ec[j]; double X = pw[0][a], Yy = pw[1][b], Z = pw[2][c];
            mo[j] = X * Yy * Z; mx[j] = a ? a * pw[0][a - 1] * Yy * Z : 0.; my[j] = b ? b * X * pw[1][b - 1] * Z : 0.; mz[j] = c ? c * X * Yy * pw[2][c - 1] : 0.;
        }
        double *Yi = Y + i * K, *Ti = T + i * K * 3;
        for (int k = 0; k < K; k++) {
            double y = 0., gx = 0., gy = 0., gz = 0.;
            for (int j = mlo[k]; j < mhi[k]; j++) { double c_ = C[j * K + k]; y += mo[j] * c_; gx += mx[j] * c_; gy += my[j] * c_; gz += mz[j] * c_; }
            double ly = lk[k] * y; Yi[k] = y; Ti[3 * k] = gx - ly * u[0]; Ti[3 * k + 1] = gy - ly * u[1]; Ti[3 * k + 2] = gz - ly * u[2];
        }
    }
}

/* 2. the pull: exact sums in the order of distance (o), each bit against all inside and all outside it; also the mass inside, and of G inside plus half the bit */
void k_pull(int64_t N, int K, int L, const int64_t *o, const double *m, const double *mG, const double *n, const double *Y, const double *T, const double *rp,
            const int *lk, double Gc, double *a, double *Ma, double *Mg, double *W)
{
    double A[KMAX], B[KMAX], ck[KMAX], sm = 0., sg = 0., w = 0.;
    double *ar = (double *)calloc(N, sizeof(double)), *at = (double *)calloc(3 * N, sizeof(double));
    for (int k = 0; k < K; k++) { A[k] = B[k] = 0.; ck[k] = 4. * M_PI * Gc / (2 * lk[k] + 1); }
    for (int64_t idx = 0; idx < N; idx++) {
        int64_t i = o[idx]; const double *p = rp + i * (L + 2), *Yi = Y + i * K, *Ti = T + i * K * 3; double rad = -Gc * sm / (p[1] * p[1]), e = 0., t0 = 0., t1 = 0., t2 = 0.;
        Ma[i] = sm; Mg[i] = sg + .5 * mG[i]; w += -Gc * m[i] * sm / p[1];
        for (int k = 0; k < K; k++) {
            int l = lk[k]; double f = ck[k] * A[k] / (p[l + 1] * p[1]);
            rad += -(l + 1) * f * Yi[k]; t0 += f * Ti[3 * k]; t1 += f * Ti[3 * k + 1]; t2 += f * Ti[3 * k + 2]; e += -ck[k] * A[k] / p[l + 1] * Yi[k];
        }
        w += m[i] * e; ar[i] = rad; at[3 * i] = t0; at[3 * i + 1] = t1; at[3 * i + 2] = t2;
        for (int k = 0; k < K; k++) A[k] += m[i] * p[lk[k]] * Yi[k];
        sm += m[i]; sg += mG[i];
    }
    for (int64_t idx = N - 1; idx >= 0; idx--) {
        int64_t i = o[idx]; const double *p = rp + i * (L + 2), *Yi = Y + i * K, *Ti = T + i * K * 3; double rad = 0., t0 = 0., t1 = 0., t2 = 0.;
        for (int k = 0; k < K; k++) {
            int l = lk[k]; double f = ck[k] * B[k] * p[l - 1];
            rad += l * f * Yi[k]; t0 += f * Ti[3 * k]; t1 += f * Ti[3 * k + 1]; t2 += f * Ti[3 * k + 2];
        }
        ar[i] += rad; at[3 * i] += t0; at[3 * i + 1] += t1; at[3 * i + 2] += t2;
        for (int k = 0; k < K; k++) B[k] += m[i] * Yi[k] / p[lk[k] + 1];
    }
    for (int64_t i = 0; i < N; i++) for (int c = 0; c < 3; c++) a[3 * i + c] = ar[i] * n[3 * i + c] + at[3 * i + c];
    *W = w; free(ar); free(at);
}

/* 3. the lumps of the push, forward: each bit of the kind is spread over one spacing of the fixed spheres; sums sphere by sphere, then inward or outward */
void k_nodes(int64_t N, int K, int L, const int64_t *o, const unsigned char *sel, const double *m, const double *rs, const double *Y, const double *rp, const int *lk,
             int64_t J, const double *rn, int64_t *jn, double *S, double *dS, double *M0, double *An, double *Bn)
{
    double *n0 = (double *)calloc(2 * J, sizeof(double)), *nS0 = n0 + J, *nA = (double *)calloc(4 * J * (K + 1), sizeof(double)), *nSA = nA + J * K, *nB = nSA + J * K, *nSB = nB + J * K;
    int64_t jj = 0;
    for (int64_t idx = 0; idx < N; idx++) {
        int64_t i = o[idx]; if (!sel[i]) continue;
        double rr = rs[i]; while (jj < J - 2 && rn[jj + 1] < rr) jj++;
        double du = 1. / (rn[jj + 1] - rn[jj]), u = jj + (rr - rn[jj]) * du, jr = rint(u); if (jr < 0.) jr = 0.; if (jr > J - 1) jr = (double)(J - 1);
        int64_t j = (int64_t)jr; double tau = jr - u + .5; if (tau < 0.) tau = 0.; if (tau > 1.) tau = 1.;
        double s_ = tau * tau * (3. - 2. * tau), mi = m[i]; const double *p = rp + i * (L + 2), *Yi = Y + i * K;
        jn[i] = j; S[i] = s_; dS[i] = -6. * tau * (1. - tau) * du; n0[j] += mi; nS0[j] += mi * s_;
        for (int k = 0; k < K; k++) { int l = lk[k]; double a_ = mi * p[l] * Yi[k], b_ = mi * Yi[k] / p[l + 1]; nA[j * K + k] += a_; nSA[j * K + k] += s_ * a_; nB[j * K + k] += b_; nSB[j * K + k] += (1. - s_) * b_; }
    }
    double run = 0.; for (int64_t j = 0; j < J; j++) { M0[j] = run + nS0[j]; run += n0[j]; }
    for (int k = 0; k < K; k++) {
        run = 0.; for (int64_t j = 0; j < J; j++) { An[j * K + k] = run + nSA[j * K + k]; run += nA[j * K + k]; }
        run = 0.; for (int64_t j = J - 1; j >= 0; j--) { Bn[j * K + k] = run + nSB[j * K + k]; run += nB[j * K + k]; }
    }
    free(n0); free(nA);
}

/* 4. the lumps of the push, backward: the slope of the energy on the spheres with respect to each bit of the kind */
void k_back(int64_t N, int K, int L, const unsigned char *sel, const double *n, const double *Y, const double *T, const double *rp, const int *lk,
            const int64_t *jn, const double *S, const double *dS, const double *g0, const double *gA, const double *gB, const double *CA, const double *CB, double *out)
{
    for (int64_t i = 0; i < N; i++) {
        if (!sel[i]) continue;
        int64_t j = jn[i]; const double *p = rp + i * (L + 2), *Yi = Y + i * K, *Ti = T + i * K * 3; double s_ = S[i], ds = dS[i], dpsi = ds * g0[j], t0 = 0., t1 = 0., t2 = 0., r1 = p[1];
        for (int k = 0; k < K; k++) {
            int l = lk[k]; double rl = p[l], a_ = gA[j * K + k], b_ = gB[j * K + k], PA = CA[j * K + k] + s_ * a_, PB = CB[j * K + k] + (1. - s_) * b_;
            dpsi += Yi[k] * (ds * (rl * a_ - b_ / (rl * r1)) + l * rl / r1 * PA - (l + 1) * PB / (rl * r1 * r1));
            double f = (rl * PA + PB / (rl * r1)) / r1; t0 += f * Ti[3 * k]; t1 += f * Ti[3 * k + 1]; t2 += f * Ti[3 * k + 2];
        }
        out[3 * i] = -(dpsi * n[3 * i] + t0); out[3 * i + 1] = -(dpsi * n[3 * i + 1] + t1); out[3 * i + 2] = -(dpsi * n[3 * i + 2] + t2);
    }
}

/* 5. set J: shapes carried by the flow, their energy, and the force as the partner of the flow, pair by pair */
static void inv3(const double *M, double *I)
{
    double c0 = M[4] * M[8] - M[5] * M[7], c1 = M[5] * M[6] - M[3] * M[8], c2 = M[3] * M[7] - M[4] * M[6], det = M[0] * c0 + M[1] * c1 + M[2] * c2, q = 1. / det;
    I[0] = c0 * q; I[1] = (M[2] * M[7] - M[1] * M[8]) * q; I[2] = (M[1] * M[5] - M[2] * M[4]) * q;
    I[3] = c1 * q; I[4] = (M[0] * M[8] - M[2] * M[6]) * q; I[5] = (M[2] * M[3] - M[0] * M[5]) * q;
    I[6] = c2 * q; I[7] = (M[1] * M[6] - M[0] * M[7]) * q; I[8] = (M[0] * M[4] - M[1] * M[3]) * q;
}
static void mul3(const double *A, const double *B, double *C) { for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) C[3 * a + b] = A[3 * a] * B[b] + A[3 * a + 1] * B[3 + b] + A[3 * a + 2] * B[6 + b]; }

typedef struct { double T, Dl, i11, i12, i22, p1, p2, q, den, hnn, S2; } parts_t;
static parts_t parts(const double *h, const double *n, const double *e1, const double *e2)
{
    double hn[3], h1[3], h2[3]; parts_t z;
    for (int a = 0; a < 3; a++) { hn[a] = h[3 * a] * n[0] + h[3 * a + 1] * n[1] + h[3 * a + 2] * n[2]; h1[a] = h[3 * a] * e1[0] + h[3 * a + 1] * e1[1] + h[3 * a + 2] * e1[2]; h2[a] = h[3 * a] * e2[0] + h[3 * a + 1] * e2[1] + h[3 * a + 2] * e2[2]; }
    double hnn = hn[0] * n[0] + hn[1] * n[1] + hn[2] * n[2], k1 = hn[0] * e1[0] + hn[1] * e1[1] + hn[2] * e1[2], k2 = hn[0] * e2[0] + hn[1] * e2[1] + hn[2] * e2[2];
    double H11 = h1[0] * e1[0] + h1[1] * e1[1] + h1[2] * e1[2], H12 = h1[0] * e2[0] + h1[1] * e2[1] + h1[2] * e2[2], H22 = h2[0] * e2[0] + h2[1] * e2[1] + h2[2] * e2[2];
    z.T = H11 + H22; z.Dl = H11 * H22 - H12 * H12; z.i11 = H22 / z.Dl; z.i12 = -H12 / z.Dl; z.i22 = H11 / z.Dl; z.p1 = z.i11 * k1 + z.i12 * k2; z.p2 = z.i12 * k1 + z.i22 * k2;
    z.q = k1 * z.p1 + k2 * z.p2; z.den = hnn - z.q; z.hnn = hnn; z.S2 = (z.T * z.T - 4. * z.Dl) / (8. * z.Dl) + z.q / (2. * z.den); return z;
}

void k_shapes(int64_t N, int nn, const double *x, const double *v, const int64_t *nb, const unsigned char *car, double *h, const unsigned char *old, double flow, const double *cen,
              const double *Wd, const double *minv, double *acc, double *res)
{
    static const double I3[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
    double E = 0., thrown = 0., s2sum = 0., s2max = 0.; int64_t guard = 0, nact = 0;
    memset(acc, 0, 3 * N * sizeof(double));
    for (int64_t i = 0; i < N; i++) {
        if (!car[i]) continue;
        const double *xi = x + 3 * i, *vi = v + 3 * i; double *hi = h + 9 * i, M[9] = {0}, Mi[9], c[64][3], dist[64], dl = 0.; int ok[64], nv = 0;
        for (int j = 0; j < nn; j++) {
            int64_t q = nb[i * nn + j]; ok[j] = q >= 0 && car[q]; c[j][0] = c[j][1] = c[j][2] = 0.; if (!ok[j]) continue;
            const double *xq = x + 3 * q; for (int a = 0; a < 3; a++) c[j][a] = xq[a] - xi[a];
            dist[j] = sqrt(c[j][0] * c[j][0] + c[j][1] * c[j][1] + c[j][2] * c[j][2]); if (dist[j] > dl) dl = dist[j]; nv++;
        }
        if (!old[i]) memcpy(hi, I3, sizeof(I3));
        if (nv < 6) continue;
        double hk = 1.0001 * dl;
        for (int j = 0; j < nn; j++) {
            if (!ok[j]) continue;
            double t = dist[j] / hk, w = (1. - t * t) * (1. - t * t);
            for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) M[3 * a + b] += w * c[j][a] * c[j][b];
            for (int a = 0; a < 3; a++) c[j][a] *= w;
        }
        double tr = 1e-10 * (M[0] + M[4] + M[8]); M[0] += tr; M[4] += tr; M[8] += tr; inv3(M, Mi);
        for (int j = 0; j < nn; j++) { double w0 = c[j][0], w1 = c[j][1], w2 = c[j][2]; for (int a = 0; a < 3; a++) c[j][a] = Mi[3 * a] * w0 + Mi[3 * a + 1] * w1 + Mi[3 * a + 2] * w2; }
        if (old[i] && flow != 0.) {
            double Lm[9] = {0}, P[9], Q[9], Qi[9], A[9], hA[9], hn[9];
            for (int j = 0; j < nn; j++) { if (!ok[j]) continue; const double *vq = v + 3 * nb[i * nn + j]; for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++) Lm[3 * a + b] += (vq[a] - vi[a]) * c[j][b]; }
            for (int a = 0; a < 9; a++) { P[a] = I3[a] - .5 * flow * Lm[a]; Q[a] = I3[a] + .5 * flow * Lm[a]; }
            inv3(Q, Qi); mul3(P, Qi, A); mul3(hi, A, hA);
            for (int a = 0; a < 3; a++) for (int d_ = 0; d_ < 3; d_++) hn[3 * a + d_] = A[a] * hA[d_] + A[3 + a] * hA[3 + d_] + A[6 + a] * hA[6 + d_];
            memcpy(hi, hn, sizeof(hn));
        }
        double dd[3] = {xi[0] - cen[0], xi[1] - cen[1], xi[2] - cen[2]}, rr = sqrt(dd[0] * dd[0] + dd[1] * dd[1] + dd[2] * dd[2]); if (rr < 1e-12) rr = 1e-12;
        double nv_[3] = {dd[0] / rr, dd[1] / rr, dd[2] / rr}, ref[3] = {0., 0., 1.}; if (!(fabs(nv_[2]) < .9)) { ref[0] = 1.; ref[2] = 0.; }
        double e1[3] = {nv_[1] * ref[2] - nv_[2] * ref[1], nv_[2] * ref[0] - nv_[0] * ref[2], nv_[0] * ref[1] - nv_[1] * ref[0]}, en_ = sqrt(e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2]);
        e1[0] /= en_; e1[1] /= en_; e1[2] /= en_;
        double e2[3] = {nv_[1] * e1[2] - nv_[2] * e1[1], nv_[2] * e1[0] - nv_[0] * e1[2], nv_[0] * e1[1] - nv_[1] * e1[0]};
        double VW = 4. / 3. * M_PI * dl * dl * dl / nv * Wd[i]; parts_t z = parts(hi, nv_, e1, e2);
        if (!(z.S2 <= 100.)) { guard++; thrown += VW * (isfinite(z.S2) ? z.S2 : 100.); memcpy(hi, I3, sizeof(I3)); z = parts(hi, nv_, e1, e2); }
        E += VW * z.S2; s2sum += z.S2; nact++; if (z.S2 > s2max) s2max = z.S2;
        double Bq = z.hnn / (2. * z.den * z.den), Bn = -z.q / (2. * z.den * z.den), f = z.T / (4. * z.Dl), g_ = z.T * z.T / (8. * z.Dl);
        double a11 = f - g_ * z.i11 - Bq * z.p1 * z.p1, a12 = -g_ * z.i12 - Bq * z.p1 * z.p2, a22 = f - g_ * z.i22 - Bq * z.p2 * z.p2, Gm[9], sg[9];
        for (int a = 0; a < 3; a++) for (int b = 0; b < 3; b++)
            Gm[3 * a + b] = a11 * e1[a] * e1[b] + a12 * (e1[a] * e2[b] + e2[a] * e1[b]) + a22 * e2[a] * e2[b] + Bq * z.p1 * (nv_[a] * e1[b] + e1[a] * nv_[b]) + Bq * z.p2 * (nv_[a] * e2[b] + e2[a] * nv_[b]) + Bn * nv_[a] * nv_[b];
        mul3(Gm, hi, sg);
        for (int j = 0; j < nn; j++) {
            if (!ok[j]) continue;
            double *aq = acc + 3 * nb[i * nn + j], *ai = acc + 3 * i;
            for (int b = 0; b < 3; b++) { double g = 2. * VW * (sg[b] * c[j][0] + sg[3 + b] * c[j][1] + sg[6 + b] * c[j][2]); aq[b] += g; ai[b] -= g; }
        }
    }
    for (int64_t i = 0; i < N; i++) for (int b = 0; b < 3; b++) acc[3 * i + b] *= minv[i];
    res[0] = E; res[1] = thrown; res[2] = (double)guard; res[3] = nact ? s2sum / nact : 0.; res[4] = s2max; res[5] = (double)nact;
}

/* MBF8 blind circular-orbit solver: C kernels (called from mbf8.py through ctypes).
 * Cell-centred finite volumes on a stretched tensor grid, half space z >= 0 with a mirror at z = 0,
 * Dirichlet data on the faces x = +-L, y = +-L, z = +L.  Units: G = 1, a0 = 1, length r_M.
 * Arrays are C-ordered (i, j, k) with index (i*ny + j)*nz + k.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define IDX(i,j,k) (((long)(i)*ny + (j))*nz + (k))

/* coefficient k(x) and dk/dx for kind: 0 linear, 1 hold nu = 1/(1+x), 2 AQUAL mu = x/(1+x) */
static inline void coef(int kind, double x, double *k, double *dk) {
    if (kind == 0) { *k = 1.0; *dk = 0.0; return; }
    double d = 1.0 / (1.0 + x);
    if (kind == 1) { *k = d; *dk = -d * d; }
    else { *k = x * d; *dk = d * d; }
}

/* cell-centred gradient as the mean of the two face-normal gradients of each direction */
void cell_grad(int nx, int ny, int nz,
               const double *cx, const double *cy, const double *cz,
               const double *wx, const double *wy, const double *wz,
               const double *u,
               const double *bxm, const double *bxp, const double *bym, const double *byp, const double *bzp,
               double *gx, double *gy, double *gz)
{
    for (int i = 0; i < nx; i++)
    for (int j = 0; j < ny; j++)
    for (int k = 0; k < nz; k++) {
        long c = IDX(i,j,k);
        double uc = u[c], gl, gr;
        /* x */
        if (i == 0) gl = (uc - (bxm ? bxm[j*nz+k] : 0.0)) / (0.5*wx[0]);
        else gl = (uc - u[IDX(i-1,j,k)]) / (cx[i]-cx[i-1]);
        if (i == nx-1) gr = ((bxp ? bxp[j*nz+k] : 0.0) - uc) / (0.5*wx[nx-1]);
        else gr = (u[IDX(i+1,j,k)] - uc) / (cx[i+1]-cx[i]);
        gx[c] = 0.5*(gl+gr);
        /* y */
        if (j == 0) gl = (uc - (bym ? bym[i*nz+k] : 0.0)) / (0.5*wy[0]);
        else gl = (uc - u[IDX(i,j-1,k)]) / (cy[j]-cy[j-1]);
        if (j == ny-1) gr = ((byp ? byp[i*nz+k] : 0.0) - uc) / (0.5*wy[ny-1]);
        else gr = (u[IDX(i,j+1,k)] - uc) / (cy[j+1]-cy[j]);
        gy[c] = 0.5*(gl+gr);
        /* z: mirror at z = 0 (face gradient 0) */
        if (k == 0) gl = 0.0;
        else gl = (uc - u[IDX(i,j,k-1)]) / (cz[k]-cz[k-1]);
        if (k == nz-1) gr = ((bzp ? bzp[i*ny+j] : 0.0) - uc) / (0.5*wz[nz-1]);
        else gr = (u[IDX(i,j,k+1)] - uc) / (cz[k+1]-cz[k]);
        gz[c] = 0.5*(gl+gr);
    }
}

/* Integrated outward flux div of k(|g|) g over each cell.
 * If v != NULL: returns the linearisation J v about u (v has homogeneous boundary data), using
 * gvx.. (cell gradients of v, precomputed by caller) ; gux.. are cell gradients of u.
 * If tx != NULL: writes preconditioner conductances A_f/d_f * dF_n/dg_n on all faces
 * (tx: (nx+1)*ny*nz, ty: nx*(ny+1)*nz, tz: nx*ny*(nz+1); the mirror face z=0 gets 0).
 */
void flux_div(int nx, int ny, int nz,
              const double *cx, const double *cy, const double *cz,
              const double *wx, const double *wy, const double *wz,
              const double *u,
              const double *bxm, const double *bxp, const double *bym, const double *byp, const double *bzp,
              const double *gux, const double *guy, const double *guz,
              const double *v, const double *gvx, const double *gvy, const double *gvz,
              int kind, double *out, double *tx, double *ty, double *tz)
{
    long n = (long)nx*ny*nz;
    memset(out, 0, sizeof(double)*n);
    /* x faces */
    for (int i = 0; i <= nx; i++)
    for (int j = 0; j < ny; j++)
    for (int k = 0; k < nz; k++) {
        double A = wy[j]*wz[k], d, gn, g1, g2, vn = 0, v1 = 0, v2 = 0;
        long cl = -1, cr = -1;
        if (i == 0) { cr = IDX(0,j,k); d = 0.5*wx[0];
            gn = (u[cr] - bxm[j*nz+k]) / d; g1 = guy[cr]; g2 = guz[cr];
            if (v) { vn = v[cr]/d; v1 = gvy[cr]; v2 = gvz[cr]; } }
        else if (i == nx) { cl = IDX(nx-1,j,k); d = 0.5*wx[nx-1];
            gn = (bxp[j*nz+k] - u[cl]) / d; g1 = guy[cl]; g2 = guz[cl];
            if (v) { vn = -v[cl]/d; v1 = gvy[cl]; v2 = gvz[cl]; } }
        else { cl = IDX(i-1,j,k); cr = IDX(i,j,k); d = cx[i]-cx[i-1];
            gn = (u[cr]-u[cl]) / d; g1 = 0.5*(guy[cl]+guy[cr]); g2 = 0.5*(guz[cl]+guz[cr]);
            if (v) { vn = (v[cr]-v[cl])/d; v1 = 0.5*(gvy[cl]+gvy[cr]); v2 = 0.5*(gvz[cl]+gvz[cr]); } }
        double gm = sqrt(gn*gn + g1*g1 + g2*g2), kk, dk;
        coef(kind, gm, &kk, &dk);
        double F;
        if (v) { double gdv = (gm > 1e-300) ? (gn*vn + g1*v1 + g2*v2)/gm : 0.0; F = kk*vn + dk*gdv*gn; }
        else F = kk*gn;
        F *= A;
        if (cl >= 0) out[cl] += F;
        if (cr >= 0) out[cr] -= F;
        if (tx) { double kn = kk + ((gm > 1e-300) ? dk*gn*gn/gm : 0.0); tx[((long)i*ny + j)*nz + k] = A*kn/d; }
    }
    /* y faces */
    for (int i = 0; i < nx; i++)
    for (int j = 0; j <= ny; j++)
    for (int k = 0; k < nz; k++) {
        double A = wx[i]*wz[k], d, gn, g1, g2, vn = 0, v1 = 0, v2 = 0;
        long cl = -1, cr = -1;
        if (j == 0) { cr = IDX(i,0,k); d = 0.5*wy[0];
            gn = (u[cr] - bym[i*nz+k]) / d; g1 = gux[cr]; g2 = guz[cr];
            if (v) { vn = v[cr]/d; v1 = gvx[cr]; v2 = gvz[cr]; } }
        else if (j == ny) { cl = IDX(i,ny-1,k); d = 0.5*wy[ny-1];
            gn = (byp[i*nz+k] - u[cl]) / d; g1 = gux[cl]; g2 = guz[cl];
            if (v) { vn = -v[cl]/d; v1 = gvx[cl]; v2 = gvz[cl]; } }
        else { cl = IDX(i,j-1,k); cr = IDX(i,j,k); d = cy[j]-cy[j-1];
            gn = (u[cr]-u[cl]) / d; g1 = 0.5*(gux[cl]+gux[cr]); g2 = 0.5*(guz[cl]+guz[cr]);
            if (v) { vn = (v[cr]-v[cl])/d; v1 = 0.5*(gvx[cl]+gvx[cr]); v2 = 0.5*(gvz[cl]+gvz[cr]); } }
        double gm = sqrt(gn*gn + g1*g1 + g2*g2), kk, dk;
        coef(kind, gm, &kk, &dk);
        double F;
        if (v) { double gdv = (gm > 1e-300) ? (gn*vn + g1*v1 + g2*v2)/gm : 0.0; F = kk*vn + dk*gdv*gn; }
        else F = kk*gn;
        F *= A;
        if (cl >= 0) out[cl] += F;
        if (cr >= 0) out[cr] -= F;
        if (ty) { double kn = kk + ((gm > 1e-300) ? dk*gn*gn/gm : 0.0); ty[((long)i*(ny+1) + j)*nz + k] = A*kn/d; }
    }
    /* z faces: k = 0 is the mirror (no flux) */
    for (int i = 0; i < nx; i++)
    for (int j = 0; j < ny; j++)
    for (int k = 0; k <= nz; k++) {
        if (k == 0) { if (tz) tz[((long)i*ny + j)*(nz+1)] = 0.0; continue; }
        double A = wx[i]*wy[j], d, gn, g1, g2, vn = 0, v1 = 0, v2 = 0;
        long cl = -1, cr = -1;
        if (k == nz) { cl = IDX(i,j,nz-1); d = 0.5*wz[nz-1];
            gn = (bzp[i*ny+j] - u[cl]) / d; g1 = gux[cl]; g2 = guy[cl];
            if (v) { vn = -v[cl]/d; v1 = gvx[cl]; v2 = gvy[cl]; } }
        else { cl = IDX(i,j,k-1); cr = IDX(i,j,k); d = cz[k]-cz[k-1];
            gn = (u[cr]-u[cl]) / d; g1 = 0.5*(gux[cl]+gux[cr]); g2 = 0.5*(guy[cl]+guy[cr]);
            if (v) { vn = (v[cr]-v[cl])/d; v1 = 0.5*(gvx[cl]+gvx[cr]); v2 = 0.5*(gvy[cl]+gvy[cr]); } }
        double gm = sqrt(gn*gn + g1*g1 + g2*g2), kk, dk;
        coef(kind, gm, &kk, &dk);
        double F;
        if (v) { double gdv = (gm > 1e-300) ? (gn*vn + g1*v1 + g2*v2)/gm : 0.0; F = kk*vn + dk*gdv*gn; }
        else F = kk*gn;
        F *= A;
        if (cl >= 0) out[cl] += F;
        if (cr >= 0) out[cr] -= F;
        if (tz) { double kn = kk + ((gm > 1e-300) ? dk*gn*gn/gm : 0.0); tz[((long)i*ny + j)*(nz+1) + k] = A*kn/d; }
    }
}

/* ---------------- multigrid on the 7-point operator (A u)_c = sum_f T_f (u_c - u_nb), u_nb = 0 outside -------- */
void op7(int nx, int ny, int nz, const double *tx, const double *ty, const double *tz, const double *u, double *out)
{
    for (int i = 0; i < nx; i++)
    for (int j = 0; j < ny; j++)
    for (int k = 0; k < nz; k++) {
        long c = IDX(i,j,k);
        double txl = tx[((long)i*ny+j)*nz+k], txr = tx[((long)(i+1)*ny+j)*nz+k];
        double tyl = ty[((long)i*(ny+1)+j)*nz+k], tyr = ty[((long)i*(ny+1)+j+1)*nz+k];
        double tzl = tz[((long)i*ny+j)*(nz+1)+k], tzr = tz[((long)i*ny+j)*(nz+1)+k+1];
        double s = (txl+txr+tyl+tyr+tzl+tzr)*u[c];
        if (i > 0) s -= txl*u[IDX(i-1,j,k)];
        if (i < nx-1) s -= txr*u[IDX(i+1,j,k)];
        if (j > 0) s -= tyl*u[IDX(i,j-1,k)];
        if (j < ny-1) s -= tyr*u[IDX(i,j+1,k)];
        if (k > 0) s -= tzl*u[IDX(i,j,k-1)];
        if (k < nz-1) s -= tzr*u[IDX(i,j,k+1)];
        out[c] = s;
    }
}

/* red-black Gauss-Seidel sweeps on A u = f; order 0: red then black, 1: black then red */
void rbgs(int nx, int ny, int nz, const double *tx, const double *ty, const double *tz,
          const double *f, double *u, int nsweep, int order)
{
    for (int s = 0; s < nsweep; s++)
    for (int col = 0; col < 2; col++) {
        int colour = order ? 1 - col : col;
        for (int i = 0; i < nx; i++)
        for (int j = 0; j < ny; j++) {
            int k0 = (i + j + colour) & 1;
            for (int k = k0; k < nz; k += 2) {
                long c = IDX(i,j,k);
                double txl = tx[((long)i*ny+j)*nz+k], txr = tx[((long)(i+1)*ny+j)*nz+k];
                double tyl = ty[((long)i*(ny+1)+j)*nz+k], tyr = ty[((long)i*(ny+1)+j+1)*nz+k];
                double tzl = tz[((long)i*ny+j)*(nz+1)+k], tzr = tz[((long)i*ny+j)*(nz+1)+k+1];
                double D = txl+txr+tyl+tyr+tzl+tzr;
                double s = f[c];
                if (i > 0) s += txl*u[IDX(i-1,j,k)];
                if (i < nx-1) s += txr*u[IDX(i+1,j,k)];
                if (j > 0) s += tyl*u[IDX(i,j-1,k)];
                if (j < ny-1) s += tyr*u[IDX(i,j+1,k)];
                if (k > 0) s += tzl*u[IDX(i,j,k-1)];
                if (k < nz-1) s += tzr*u[IDX(i,j,k+1)];
                u[c] = (D > 0) ? s / D : 0.0;
            }
        }
    }
}

/* sum of the 8 children */
void restrict_sum(int nxc, int nyc, int nzc, const double *rf, double *rc)
{
    int nxf = 2*nxc, nyf = 2*nyc, nzf = 2*nzc;
    for (int I = 0; I < nxc; I++)
    for (int J = 0; J < nyc; J++)
    for (int K = 0; K < nzc; K++) {
        double s = 0;
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++)
            s += rf[((long)(2*I+a)*nyf + (2*J+b))*nzf + (2*K+c)];
        rc[((long)I*nyc + J)*nzc + K] = s;
    }
}

/* trilinear cell-centred prolongation, added to uf. Dirichlet sides: ghost = -parent; mirror z=0: ghost = parent */
void prolong_add(int nxc, int nyc, int nzc, const double *ec, double *uf)
{
    int nxf = 2*nxc, nyf = 2*nyc, nzf = 2*nzc;
    for (int i = 0; i < nxf; i++) {
        int I = i/2, Ii = (i & 1) ? I+1 : I-1; double sx = 1.0;
        if (Ii < 0 || Ii >= nxc) { Ii = I; sx = -1.0; }
        for (int j = 0; j < nyf; j++) {
            int J = j/2, Jj = (j & 1) ? J+1 : J-1; double sy = 1.0;
            if (Jj < 0 || Jj >= nyc) { Jj = J; sy = -1.0; }
            for (int k = 0; k < nzf; k++) {
                int K = k/2, Kk = (k & 1) ? K+1 : K-1; double sz = 1.0;
                if (Kk < 0) { Kk = K; sz = 1.0; }
                else if (Kk >= nzc) { Kk = K; sz = -1.0; }
                double val = 0;
                for (int a = 0; a < 2; a++) { int II = a ? Ii : I; double wa = a ? 0.25*sx : 0.75;
                for (int b = 0; b < 2; b++) { int JJ = b ? Jj : J; double wb = b ? 0.25*sy : 0.75;
                for (int c = 0; c < 2; c++) { int KK = c ? Kk : K; double wc = c ? 0.25*sz : 0.75;
                    val += wa*wb*wc*ec[((long)II*nyc + JJ)*nzc + KK]; } } }
                uf[((long)i*nyf + j)*nzf + k] += val;
            }
        }
    }
}

/* coarse conductances: T_C = sum(T_f d_f)/d_C over the 4 fine faces of each coarse face.
 * dfx: fine face distances (nxf+1), dcx: coarse (nxc+1); same for y, z. */
void coarsen_T(int nxc, int nyc, int nzc,
               const double *txf, const double *tyf, const double *tzf,
               const double *dfx, const double *dfy, const double *dfz,
               const double *dcx, const double *dcy, const double *dcz,
               double *txc, double *tyc, double *tzc)
{
    int nyf = 2*nyc, nzf = 2*nzc, nxf = 2*nxc;
    for (int I = 0; I <= nxc; I++) for (int J = 0; J < nyc; J++) for (int K = 0; K < nzc; K++) {
        int i = 2*I; double s = 0;
        for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++)
            s += txf[((long)i*nyf + 2*J+b)*nzf + 2*K+c];
        txc[((long)I*nyc + J)*nzc + K] = s*dfx[i]/dcx[I];
    }
    for (int I = 0; I < nxc; I++) for (int J = 0; J <= nyc; J++) for (int K = 0; K < nzc; K++) {
        int j = 2*J; double s = 0;
        for (int a = 0; a < 2; a++) for (int c = 0; c < 2; c++)
            s += tyf[((long)(2*I+a)*(nyf+1) + j)*nzf + 2*K+c];
        tyc[((long)I*(nyc+1) + J)*nzc + K] = s*dfy[j]/dcy[J];
    }
    for (int I = 0; I < nxc; I++) for (int J = 0; J < nyc; J++) for (int K = 0; K <= nzc; K++) {
        int k = 2*K; double s = 0;
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++)
            s += tzf[((long)(2*I+a)*nyf + 2*J+b)*(nzf+1) + k];
        tzc[((long)I*nyc + J)*(nzc+1) + K] = (K == 0) ? 0.0 : s*dfz[k]/dcz[K];
    }
    (void)nxf;
}

/* ---------------- many-stream tracers of the charge: cloud-in-cell on the stretched grid ---------------- */
static inline int locate(const double *c, int n, double p, double *frac, int mirror)
{
    /* returns lower index l and fraction toward l+1; edges: clamp (NGP), mirror for z below c[0] */
    if (p <= c[0]) { *frac = 0.0; return -1; }
    if (p >= c[n-1]) { *frac = 0.0; return n-1; }
    int lo = 0, hi = n-1;
    while (hi - lo > 1) { int m = (lo+hi)/2; if (c[m] <= p) lo = m; else hi = m; }
    *frac = (p - c[lo])/(c[lo+1]-c[lo]);
    (void)mirror;
    return lo;
}

void cic_deposit(long np, const double *px, const double *py, const double *pz, const double *q,
                 int nx, int ny, int nz, const double *cx, const double *cy, const double *cz, double *grid)
{
    for (long p = 0; p < np; p++) {
        double fx, fy, fz; int lx = locate(cx, nx, px[p], &fx, 0), ly = locate(cy, ny, py[p], &fy, 0), lz = locate(cz, nz, pz[p], &fz, 1);
        int ix[2], iy[2], iz[2]; double ax[2], ay[2], az[2];
        if (lx < 0) { ix[0] = ix[1] = 0; ax[0] = 1; ax[1] = 0; } else if (lx == nx-1) { ix[0] = ix[1] = nx-1; ax[0] = 1; ax[1] = 0; }
        else { ix[0] = lx; ix[1] = lx+1; ax[0] = 1-fx; ax[1] = fx; }
        if (ly < 0) { iy[0] = iy[1] = 0; ay[0] = 1; ay[1] = 0; } else if (ly == ny-1) { iy[0] = iy[1] = ny-1; ay[0] = 1; ay[1] = 0; }
        else { iy[0] = ly; iy[1] = ly+1; ay[0] = 1-fy; ay[1] = fy; }
        if (lz < 0) { iz[0] = iz[1] = 0; az[0] = 1; az[1] = 0; } else if (lz == nz-1) { iz[0] = iz[1] = nz-1; az[0] = 1; az[1] = 0; }
        else { iz[0] = lz; iz[1] = lz+1; az[0] = 1-fz; az[1] = fz; }
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++) {
            double w = ax[a]*ay[b]*az[c];
            if (w != 0.0) grid[IDX(ix[a],iy[b],iz[c])] += w*q[p];
        }
    }
}

void cic_interp(long np, const double *px, const double *py, const double *pz,
                int nx, int ny, int nz, const double *cx, const double *cy, const double *cz,
                const double *fx_, const double *fy_, const double *fz_, double *ox, double *oy, double *oz)
{
    for (long p = 0; p < np; p++) {
        double fx, fy, fz; int lx = locate(cx, nx, px[p], &fx, 0), ly = locate(cy, ny, py[p], &fy, 0), lz = locate(cz, nz, pz[p], &fz, 1);
        int ix[2], iy[2], iz[2]; double ax[2], ay[2], az[2];
        if (lx < 0) { ix[0] = ix[1] = 0; ax[0] = 1; ax[1] = 0; } else if (lx == nx-1) { ix[0] = ix[1] = nx-1; ax[0] = 1; ax[1] = 0; }
        else { ix[0] = lx; ix[1] = lx+1; ax[0] = 1-fx; ax[1] = fx; }
        if (ly < 0) { iy[0] = iy[1] = 0; ay[0] = 1; ay[1] = 0; } else if (ly == ny-1) { iy[0] = iy[1] = ny-1; ay[0] = 1; ay[1] = 0; }
        else { iy[0] = ly; iy[1] = ly+1; ay[0] = 1-fy; ay[1] = fy; }
        int zsign = 1;
        if (lz < 0) { iz[0] = iz[1] = 0; az[0] = 1; az[1] = 0; } else if (lz == nz-1) { iz[0] = iz[1] = nz-1; az[0] = 1; az[1] = 0; }
        else { iz[0] = lz; iz[1] = lz+1; az[0] = 1-fz; az[1] = fz; }
        double sx = 0, sy = 0, sz = 0;
        for (int a = 0; a < 2; a++) for (int b = 0; b < 2; b++) for (int c = 0; c < 2; c++) {
            double w = ax[a]*ay[b]*az[c];
            if (w != 0.0) { long id = IDX(ix[a],iy[b],iz[c]); sx += w*fx_[id]; sy += w*fy_[id]; sz += w*fz_[id]; }
        }
        /* below the first z centre the z force goes linearly to 0 at the mirror */
        if (lz < 0 && cz[0] > 0) sz *= pz[p]/cz[0];
        (void)zsign;
        ox[p] = sx; oy[p] = sy; oz[p] = sz;
    }
}

/* ---------------- single clock: Godunov Hamilton-Jacobi + upwind continuity ----------------
 * Padded arrays (nx+2)(ny+2)(nz+2) for s (ghosts filled by the caller); padded centres pcx (nx+2) etc.
 * Interior cell (i,j,k) is padded (i+1,j+1,k+1).
 */
#define PIDX(i,j,k) (((long)(i)*(ny+2) + (j))*(nz+2) + (k))

void hj_step(int nx, int ny, int nz, const double *pcx, const double *pcy, const double *pcz,
             const double *sp, const double *V, double ux, double uy, double uz, double dt,
             const unsigned char *core, double *snew)
{
    double u2 = 0.5*(ux*ux + uy*uy + uz*uz);
    for (int i = 1; i <= nx; i++)
    for (int j = 1; j <= ny; j++)
    for (int k = 1; k <= nz; k++) {
        long c = IDX(i-1,j-1,k-1);
        double s0 = sp[PIDX(i,j,k)], H = 0, pm, pp, a, b;
        pm = ux + (s0 - sp[PIDX(i-1,j,k)])/(pcx[i]-pcx[i-1]);
        pp = ux + (sp[PIDX(i+1,j,k)] - s0)/(pcx[i+1]-pcx[i]);
        a = pm > 0 ? pm : 0; b = pp < 0 ? pp : 0; H += (a*a > b*b ? a*a : b*b);
        pm = uy + (s0 - sp[PIDX(i,j-1,k)])/(pcy[j]-pcy[j-1]);
        pp = uy + (sp[PIDX(i,j+1,k)] - s0)/(pcy[j+1]-pcy[j]);
        a = pm > 0 ? pm : 0; b = pp < 0 ? pp : 0; H += (a*a > b*b ? a*a : b*b);
        pm = uz + (s0 - sp[PIDX(i,j,k-1)])/(pcz[k]-pcz[k-1]);
        pp = uz + (sp[PIDX(i,j,k+1)] - s0)/(pcz[k+1]-pcz[k]);
        a = pm > 0 ? pm : 0; b = pp < 0 ? pp : 0; H += (a*a > b*b ? a*a : b*b);
        H *= 0.5;
        snew[c] = core && core[c] ? s0 : s0 - dt*(H - u2 + V[c]);
    }
}

/* upwind conservative continuity. rp: padded density (ghost densities set by caller: inflow value or 0;
 * mirror z ghost irrelevant since the z=0 face carries no flux). Velocities from the padded s.
 * Core cells keep their density; flux from a core cell is 0; flux into a core cell is removed and summed in *absorbed.
 * Returns max CFL number in *cfl. vol: cell volumes. */
void cont_step(int nx, int ny, int nz, const double *pcx, const double *pcy, const double *pcz,
               const double *wx, const double *wy, const double *wz,
               const double *sp, const double *rp, double ux, double uy, double uz, double dt,
               const unsigned char *core, double *rnew, double *absorbed, double *outflow)
{
    long n = (long)nx*ny*nz;
    double *acc = (double*)calloc(n, sizeof(double));
    double absb = 0, outb = 0;
    /* x faces */
    for (int i = 0; i <= nx; i++) for (int j = 1; j <= ny; j++) for (int k = 1; k <= nz; k++) {
        int pl = i, pr = i+1;   /* padded indices of left, right */
        double v = ux + (sp[PIDX(pr,j,k)] - sp[PIDX(pl,j,k)])/(pcx[pr]-pcx[pl]);
        int up = v > 0 ? pl : pr;
        int upint = (up >= 1 && up <= nx);
        if (upint && core && core[IDX(up-1,j-1,k-1)]) continue;
        double rf = rp[PIDX(up,j,k)];
        { int uu = v > 0 ? up-1 : up+1, dn = v > 0 ? pr : pl;
          if (upint && uu >= 0 && uu <= nx+1) {
            double s1 = (rp[PIDX(dn,j,k)] - rf)/(pcx[dn]-pcx[up]), s2 = (rf - rp[PIDX(uu,j,k)])/(pcx[up]-pcx[uu]);
            double sl = (s1*s2 > 0) ? (fabs(s1) < fabs(s2) ? s1 : s2) : 0.0;
            double xf = 0.5*(pcx[pl]+pcx[pr]); if (pl == 0) xf = pcx[1] - 0.5*wx[0]; if (pr == nx+1) xf = pcx[nx] + 0.5*wx[nx-1];
            if (!(core && dn >= 1 && dn <= nx && core[IDX(dn-1,j-1,k-1)])) rf += sl*(xf - pcx[up]); } }
        double F = v*rf*wy[j-1]*wz[k-1]*dt;
        int lint = (pl >= 1), rint = (pr <= nx);
        if (lint) { long cl = IDX(pl-1,j-1,k-1); if (core && core[cl]) { if (F < 0) absb += -F; } else acc[cl] -= F; }
        else outb -= F;
        if (rint) { long cr = IDX(pr-1,j-1,k-1); if (core && core[cr]) { if (F > 0) absb += F; } else acc[cr] += F; }
        else outb += F;
    }
    for (int i = 1; i <= nx; i++) for (int j = 0; j <= ny; j++) for (int k = 1; k <= nz; k++) {
        int pl = j, pr = j+1;
        double v = uy + (sp[PIDX(i,pr,k)] - sp[PIDX(i,pl,k)])/(pcy[pr]-pcy[pl]);
        int up = v > 0 ? pl : pr;
        int upint = (up >= 1 && up <= ny);
        if (upint && core && core[IDX(i-1,up-1,k-1)]) continue;
        double rf = rp[PIDX(i,up,k)];
        { int uu = v > 0 ? up-1 : up+1, dn = v > 0 ? pr : pl;
          if (upint && uu >= 0 && uu <= ny+1) {
            double s1 = (rp[PIDX(i,dn,k)] - rf)/(pcy[dn]-pcy[up]), s2 = (rf - rp[PIDX(i,uu,k)])/(pcy[up]-pcy[uu]);
            double sl = (s1*s2 > 0) ? (fabs(s1) < fabs(s2) ? s1 : s2) : 0.0;
            double yf = 0.5*(pcy[pl]+pcy[pr]); if (pl == 0) yf = pcy[1] - 0.5*wy[0]; if (pr == ny+1) yf = pcy[ny] + 0.5*wy[ny-1];
            if (!(core && dn >= 1 && dn <= ny && core[IDX(i-1,dn-1,k-1)])) rf += sl*(yf - pcy[up]); } }
        double F = v*rf*wx[i-1]*wz[k-1]*dt;
        int lint = (pl >= 1), rint = (pr <= ny);
        if (lint) { long cl = IDX(i-1,pl-1,k-1); if (core && core[cl]) { if (F < 0) absb += -F; } else acc[cl] -= F; }
        else outb -= F;
        if (rint) { long cr = IDX(i-1,pr-1,k-1); if (core && core[cr]) { if (F > 0) absb += F; } else acc[cr] += F; }
        else outb += F;
    }
    for (int i = 1; i <= nx; i++) for (int j = 1; j <= ny; j++) for (int k = 1; k <= nz; k++) {
        /* face between padded k and k+1, for k = 1..nz (k = 0..: the z=0 mirror face is between padded 0 and 1: skip) */
        int pl = k, pr = k+1;
        double v = uz + (sp[PIDX(i,j,pr)] - sp[PIDX(i,j,pl)])/(pcz[pr]-pcz[pl]);
        int up = v > 0 ? pl : pr;
        int upint = (up >= 1 && up <= nz);
        if (upint && core && core[IDX(i-1,j-1,up-1)]) continue;
        double rf = rp[PIDX(i,j,up)];
        { int uu = v > 0 ? up-1 : up+1, dn = v > 0 ? pr : pl;
          if (upint && uu >= 0 && uu <= nz+1) {
            double s1 = (rp[PIDX(i,j,dn)] - rf)/(pcz[dn]-pcz[up]), s2 = (rf - rp[PIDX(i,j,uu)])/(pcz[up]-pcz[uu]);
            double sl = (s1*s2 > 0) ? (fabs(s1) < fabs(s2) ? s1 : s2) : 0.0;
            double zf = (pr == nz+1) ? pcz[nz] + 0.5*wz[nz-1] : 0.5*(pcz[pl]+pcz[pr]);
            if (!(core && dn >= 1 && dn <= nz && core[IDX(i-1,j-1,dn-1)])) rf += sl*(zf - pcz[up]); } }
        double F = v*rf*wx[i-1]*wy[j-1]*dt;
        int rint = (pr <= nz);
        long cl = IDX(i-1,j-1,pl-1);
        if (core && core[cl]) { if (F < 0) absb += -F; } else acc[cl] -= F;
        if (rint) { long cr = IDX(i-1,j-1,pr-1); if (core && core[cr]) { if (F > 0) absb += F; } else acc[cr] += F; }
        else outb += F;
    }
    for (int i = 0; i < nx; i++) for (int j = 0; j < ny; j++) for (int k = 0; k < nz; k++) {
        long c = IDX(i,j,k);
        double vol = wx[i]*wy[j]*wz[k];
        rnew[c] = rp[PIDX(i+1,j+1,k+1)] + ((core && core[c]) ? 0.0 : acc[c]/vol);
    }
    free(acc);
    *absorbed += absb; *outflow += outb;
}

/* zebra line Gauss-Seidel along direction dir (0 x, 1 y, 2 z): lines with even then odd parity of the other two
 * indices (reversed if order), each solved exactly by the Thomas algorithm. */
void lgs(int nx, int ny, int nz, const double *tx, const double *ty, const double *tz,
         const double *f, double *u, int dir, int order)
{
    int n = dir == 0 ? nx : (dir == 1 ? ny : nz);
    int na = dir == 0 ? ny : nx, nb = dir == 2 ? ny : nz;
    double *a = (double*)malloc(sizeof(double)*n), *b = (double*)malloc(sizeof(double)*n),
           *c = (double*)malloc(sizeof(double)*n), *r = (double*)malloc(sizeof(double)*n);
    for (int col = 0; col < 2; col++) {
        int colour = order ? 1 - col : col;
        for (int p = 0; p < na; p++)
        for (int q = 0; q < nb; q++) {
            if (((p + q) & 1) != colour) continue;
            for (int s = 0; s < n; s++) {
                int i, j, k;
                if (dir == 0) { i = s; j = p; k = q; } else if (dir == 1) { i = p; j = s; k = q; } else { i = p; j = q; k = s; }
                long cc = IDX(i,j,k);
                double txl = tx[((long)i*ny+j)*nz+k], txr = tx[((long)(i+1)*ny+j)*nz+k];
                double tyl = ty[((long)i*(ny+1)+j)*nz+k], tyr = ty[((long)i*(ny+1)+j+1)*nz+k];
                double tzl = tz[((long)i*ny+j)*(nz+1)+k], tzr = tz[((long)i*ny+j)*(nz+1)+k+1];
                double D = txl+txr+tyl+tyr+tzl+tzr, rhs = f[cc];
                double lo = 0, hi = 0;
                if (dir != 0) { if (i > 0) rhs += txl*u[IDX(i-1,j,k)]; if (i < nx-1) rhs += txr*u[IDX(i+1,j,k)]; }
                else { lo = (i > 0) ? txl : 0; hi = (i < nx-1) ? txr : 0; }
                if (dir != 1) { if (j > 0) rhs += tyl*u[IDX(i,j-1,k)]; if (j < ny-1) rhs += tyr*u[IDX(i,j+1,k)]; }
                else { lo = (j > 0) ? tyl : 0; hi = (j < ny-1) ? tyr : 0; }
                if (dir != 2) { if (k > 0) rhs += tzl*u[IDX(i,j,k-1)]; if (k < nz-1) rhs += tzr*u[IDX(i,j,k+1)]; }
                else { lo = (k > 0) ? tzl : 0; hi = (k < nz-1) ? tzr : 0; }
                a[s] = -lo; b[s] = D; c[s] = -hi; r[s] = rhs;
            }
            /* Thomas */
            for (int s = 1; s < n; s++) { double m = a[s]/b[s-1]; b[s] -= m*c[s-1]; r[s] -= m*r[s-1]; }
            double x = r[n-1]/b[n-1];
            double *xs = a; /* reuse */
            xs[n-1] = x;
            for (int s = n-2; s >= 0; s--) xs[s] = (r[s] - c[s]*xs[s+1])/b[s];
            for (int s = 0; s < n; s++) {
                int i, j, k;
                if (dir == 0) { i = s; j = p; k = q; } else if (dir == 1) { i = p; j = s; k = q; } else { i = p; j = q; k = s; }
                u[IDX(i,j,k)] = xs[s];
            }
        }
    }
    free(a); free(b); free(c); free(r);
}

/* prolongation with geometric linear weights per dimension: for fine index i, parent P[i], neighbour Q[i]
 * (-1: Dirichlet ghost, value 0) and parent weight W[i] (neighbour weight 1 - W[i]). */
void prolong_add2(int nxc, int nyc, int nzc, const double *ec, double *uf,
                  const int *Px, const int *Qx, const double *Wx,
                  const int *Py, const int *Qy, const double *Wy,
                  const int *Pz, const int *Qz, const double *Wz)
{
    int nxf = 2*nxc, nyf = 2*nyc, nzf = 2*nzc;
    for (int i = 0; i < nxf; i++)
    for (int j = 0; j < nyf; j++)
    for (int k = 0; k < nzf; k++) {
        int ii[2] = {Px[i], Qx[i]}, jj[2] = {Py[j], Qy[j]}, kk[2] = {Pz[k], Qz[k]};
        double wa[2] = {Wx[i], 1-Wx[i]}, wb[2] = {Wy[j], 1-Wy[j]}, wc[2] = {Wz[k], 1-Wz[k]};
        double val = 0;
        for (int a = 0; a < 2; a++) { if (ii[a] < 0 || wa[a] == 0) continue;
        for (int b = 0; b < 2; b++) { if (jj[b] < 0 || wb[b] == 0) continue;
        for (int c = 0; c < 2; c++) { if (kk[c] < 0 || wc[c] == 0) continue;
            val += wa[a]*wb[b]*wc[c]*ec[((long)ii[a]*nyc + jj[b])*nzc + kk[c]]; } } }
        uf[((long)i*nyf + j)*nzf + k] += val;
    }
}

/* drift u(t) = int_0^t g n dt': mode 0 none, 1 fixed push along x, 2 circular push (cos Om t, sin Om t) */
static void drift(int mode, double xe, double Om, double t, double *u)
{
    u[0] = u[1] = u[2] = 0.0;
    if (mode == 1) u[0] = xe*t;
    else if (mode == 2) { u[0] = xe*sin(Om*t)/Om; u[1] = xe*(1-cos(Om*t))/Om; }
}

/* fill ghosts of padded s and rho. stream: 0 none, 1 'along' (enters at x = -L, s = ws (x + L) + C),
 * 2 'perp' (enters at y = +L, s = -ws (y - L) + C). */
static void fill_ghosts(int nx, int ny, int nz, const double *pcx, const double *pcy, const double *pcz,
                        const double *s, const double *rho, double *sp, double *rp,
                        int stream, double ws, double L, double Ct, double rhoG)
{
    for (int i = 0; i < nx+2; i++) for (int j = 0; j < ny+2; j++) for (int k = 0; k < nz+2; k++) {
        int ii = i < 1 ? 1 : (i > nx ? nx : i), jj = j < 1 ? 1 : (j > ny ? ny : j), kk = k < 1 ? 1 : (k > nz ? nz : k);
        long c = IDX(ii-1, jj-1, kk-1);
        int ghost = (i != ii) || (j != jj) || (k != kk);
        sp[PIDX(i,j,k)] = s[c];
        rp[PIDX(i,j,k)] = ghost ? rhoG : rho[c];
        if (k == 0 && i == ii && j == jj) rp[PIDX(i,j,k)] = rho[c];   /* mirror */
    }
    if (stream != 0) {
        /* outflow and side faces: linear extrapolation of the clock, so the charge leaves freely (a zero-gradient
         * ghost stops the stream at the far face and sends a false shock back into the box) */
        for (int j = 1; j <= ny; j++) for (int k = 1; k <= nz; k++) {
            if (stream != 1) sp[PIDX(0,j,k)] = sp[PIDX(1,j,k)] + (sp[PIDX(1,j,k)] - sp[PIDX(2,j,k)])*(pcx[0]-pcx[1])/(pcx[1]-pcx[2]);
            sp[PIDX(nx+1,j,k)] = sp[PIDX(nx,j,k)] + (sp[PIDX(nx,j,k)] - sp[PIDX(nx-1,j,k)])*(pcx[nx+1]-pcx[nx])/(pcx[nx]-pcx[nx-1]);
        }
        for (int i = 0; i < nx+2; i++) for (int k = 1; k <= nz; k++) {
            sp[PIDX(i,0,k)] = sp[PIDX(i,1,k)] + (sp[PIDX(i,1,k)] - sp[PIDX(i,2,k)])*(pcy[0]-pcy[1])/(pcy[1]-pcy[2]);
            if (stream != 2) sp[PIDX(i,ny+1,k)] = sp[PIDX(i,ny,k)] + (sp[PIDX(i,ny,k)] - sp[PIDX(i,ny-1,k)])*(pcy[ny+1]-pcy[ny])/(pcy[ny]-pcy[ny-1]);
        }
        for (int i = 0; i < nx+2; i++) for (int j = 0; j < ny+2; j++) {
            sp[PIDX(i,j,nz+1)] = sp[PIDX(i,j,nz)] + (sp[PIDX(i,j,nz)] - sp[PIDX(i,j,nz-1)])*(pcz[nz+1]-pcz[nz])/(pcz[nz]-pcz[nz-1]);
            sp[PIDX(i,j,0)] = sp[PIDX(i,j,1)];                                /* mirror */
        }
    }
    if (stream == 1) {
        for (int j = 0; j < ny+2; j++) for (int k = 0; k < nz+2; k++) sp[PIDX(0,j,k)] = ws*(pcx[0] + L) + Ct;
    } else if (stream == 2) {
        for (int i = 0; i < nx+2; i++) for (int k = 0; k < nz+2; k++) sp[PIDX(i,ny+1,k)] = -ws*(pcy[ny+1] - L) + Ct;
    }
}

static double cfl_of(int nx, int ny, int nz, const double *pcx, const double *pcy, const double *pcz,
                     const double *wx, const double *wy, const double *wz, const double *sp, const double *u)
{
    double m = 0;
    for (int i = 1; i <= nx; i++) for (int j = 1; j <= ny; j++) for (int k = 1; k <= nz; k++) {
        double s0 = sp[PIDX(i,j,k)];
        double a1 = fabs(u[0] + (s0 - sp[PIDX(i-1,j,k)])/(pcx[i]-pcx[i-1])), a2 = fabs(u[0] + (sp[PIDX(i+1,j,k)] - s0)/(pcx[i+1]-pcx[i]));
        double b1 = fabs(u[1] + (s0 - sp[PIDX(i,j-1,k)])/(pcy[j]-pcy[j-1])), b2 = fabs(u[1] + (sp[PIDX(i,j+1,k)] - s0)/(pcy[j+1]-pcy[j]));
        double c1 = fabs(u[2] + (s0 - sp[PIDX(i,j,k-1)])/(pcz[k]-pcz[k-1])), c2 = fabs(u[2] + (sp[PIDX(i,j,k+1)] - s0)/(pcz[k+1]-pcz[k]));
        double v = (a1 > a2 ? a1 : a2)/wx[i-1] + (b1 > b2 ? b1 : b2)/wy[j-1] + (c1 > c2 ? c1 : c2)/wz[k-1];
        if (v > m) m = v;
    }
    return m;
}

/* the stream's clock constant: C(t) = -Int_0^t |u(t') + ws e|^2 / 2 dt', e = +x (stream 1) or -y (stream 2) */
double stream_C(int mode, double xe, double Om, int stream, double ws, double t)
{
    double Iuu = 0, Iue = 0;
    if (mode == 1) { Iuu = xe*xe*t*t*t/3; Iue = (stream == 1) ? xe*t*t/2 : 0.0; }
    else if (mode == 2) {
        double W = xe/Om, S = sin(Om*t)/Om, Cm = (1 - cos(Om*t))/Om;
        Iuu = 2*W*W*(t - S);
        Iue = (stream == 1) ? W*Cm : -W*(t - S);
    }
    return -(Iuu + 2*ws*Iue + ws*ws*t)/2;
}

/* advance the single clock from t0 by dt_field with CFL sub-steps; V frozen. Returns number of sub-steps. */
int ss_advance(int nx, int ny, int nz, const double *pcx, const double *pcy, const double *pcz,
               const double *wx, const double *wy, const double *wz,
               double *s, double *rho, const double *V, const unsigned char *core,
               int dmode, double xe, double Om, double t0, double dt_field, double cflmax,
               int stream, double ws, double L, double rhoG, double *absorbed, double *outflow)
{
    long np_ = (long)(nx+2)*(ny+2)*(nz+2), n = (long)nx*ny*nz;
    double *sp = (double*)malloc(sizeof(double)*np_), *rp = (double*)malloc(sizeof(double)*np_);
    double *snew = (double*)malloc(sizeof(double)*n);
    double tt = 0; int nsub = 0;
    while (tt < dt_field*(1 - 1e-12)) {
        double t = t0 + tt, u[3], Ct = 0;
        drift(dmode, xe, Om, t, u);
        if (stream) Ct = stream_C(dmode, xe, Om, stream, ws, t);
        fill_ghosts(nx, ny, nz, pcx, pcy, pcz, s, rho, sp, rp, stream, ws, L, Ct, rhoG);
        double c = cfl_of(nx, ny, nz, pcx, pcy, pcz, wx, wy, wz, sp, u);
        double h = dt_field - tt, hc = cflmax/(c > 1e-300 ? c : 1e-300);
        if (hc < h) h = hc;
        double tm = t + 0.5*h;
        drift(dmode, xe, Om, tm, u);
        if (stream) Ct = stream_C(dmode, xe, Om, stream, ws, tm);
        fill_ghosts(nx, ny, nz, pcx, pcy, pcz, s, rho, sp, rp, stream, ws, L, Ct, rhoG);
        hj_step(nx, ny, nz, pcx, pcy, pcz, sp, V, u[0], u[1], u[2], h, NULL, snew);
        fill_ghosts(nx, ny, nz, pcx, pcy, pcz, snew, rho, sp, rp, stream, ws, L, Ct, rhoG);
        cont_step(nx, ny, nz, pcx, pcy, pcz, wx, wy, wz, sp, rp, u[0], u[1], u[2], h, core, rho, absorbed, outflow);
        memcpy(s, snew, sizeof(double)*n);
        tt += h; nsub++;
    }
    free(sp); free(rp); free(snew);
    return nsub;
}

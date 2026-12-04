#include "pf.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static inline size_t idx(const PF *pf, int x, int y, int z) {
    return ((size_t)z * pf->S + y) * pf->S + x;
}

static void *xalloc(size_t n) {
    void *p = NULL;
    if (posix_memalign(&p, 64, n) != 0) { fprintf(stderr, "oom\n"); exit(1); }
    memset(p, 0, n);
    return p;
}

/* phi: zero flux (legacy) or pinned to -1 (chemostat, non-wetting).
 * c: Dirichlet bath at c0 (legacy) or zero flux (chemostat). */
static void pf_boundary(PF *pf) {
    const int S = pf->S, N = pf->N, NF = pf->NF;
    const size_t s2 = (size_t)S * S;
    const double c0 = pf->c0;
    const int chemo = pf->chemo;

    for (int f = 0; f < NF; f++) {
        double *p = pf->phi + (size_t)f * s2 * S;
        if (chemo) {
            /* non-wetting wall: phi = -1 in the ghost layer */
            for (int y = 0; y < S; y++)
            for (int x = 0; x < S; x++) {
                p[idx(pf, x, y, 0)]     = -1.0;
                p[idx(pf, x, y, N + 1)] = -1.0;
            }
            for (int z = 0; z < S; z++)
            for (int x = 0; x < S; x++) {
                p[idx(pf, x, 0, z)]     = -1.0;
                p[idx(pf, x, N + 1, z)] = -1.0;
            }
            for (int z = 0; z < S; z++)
            for (int y = 0; y < S; y++) {
                p[idx(pf, 0, y, z)]     = -1.0;
                p[idx(pf, N + 1, y, z)] = -1.0;
            }
            continue;
        }
        for (int y = 0; y < S; y++)
        for (int x = 0; x < S; x++) {
            p[idx(pf, x, y, 0)]     = p[idx(pf, x, y, 1)];
            p[idx(pf, x, y, N + 1)] = p[idx(pf, x, y, N)];
        }
        for (int z = 0; z < S; z++)
        for (int x = 0; x < S; x++) {
            p[idx(pf, x, 0, z)]     = p[idx(pf, x, 1, z)];
            p[idx(pf, x, N + 1, z)] = p[idx(pf, x, N, z)];
        }
        for (int z = 0; z < S; z++)
        for (int y = 0; y < S; y++) {
            p[idx(pf, 0, y, z)]     = p[idx(pf, 1, y, z)];
            p[idx(pf, N + 1, y, z)] = p[idx(pf, N, y, z)];
        }
    }

    double *c = pf->c;
    if (chemo) {
        for (int y = 0; y < S; y++)
        for (int x = 0; x < S; x++) {
            c[idx(pf, x, y, 0)]     = c[idx(pf, x, y, 1)];
            c[idx(pf, x, y, N + 1)] = c[idx(pf, x, y, N)];
        }
        for (int z = 0; z < S; z++)
        for (int x = 0; x < S; x++) {
            c[idx(pf, x, 0, z)]     = c[idx(pf, x, 1, z)];
            c[idx(pf, x, N + 1, z)] = c[idx(pf, x, N, z)];
        }
        for (int z = 0; z < S; z++)
        for (int y = 0; y < S; y++) {
            c[idx(pf, 0, y, z)]     = c[idx(pf, 1, y, z)];
            c[idx(pf, N + 1, y, z)] = c[idx(pf, N, y, z)];
        }
        return;
    }
    for (int y = 0; y < S; y++)
    for (int x = 0; x < S; x++) {
        c[idx(pf, x, y, 0)]     = 2.0 * c0 - c[idx(pf, x, y, 1)];
        c[idx(pf, x, y, N + 1)] = 2.0 * c0 - c[idx(pf, x, y, N)];
    }
    for (int z = 0; z < S; z++)
    for (int x = 0; x < S; x++) {
        c[idx(pf, x, 0, z)]     = 2.0 * c0 - c[idx(pf, x, 1, z)];
        c[idx(pf, x, N + 1, z)] = 2.0 * c0 - c[idx(pf, x, N, z)];
    }
    for (int z = 0; z < S; z++)
    for (int y = 0; y < S; y++) {
        c[idx(pf, 0, y, z)]     = 2.0 * c0 - c[idx(pf, 1, y, z)];
        c[idx(pf, N + 1, y, z)] = 2.0 * c0 - c[idx(pf, N, y, z)];
    }
}

/* Nutrient ghosts only -- used inside the c sub-cycle, where phi does
 * not change and re-doing the phi ghosts every substep is wasted work. */
static void pf_boundary_c(PF *pf) {
    const int N = pf->N, S = pf->S;
    const double c0 = pf->c0;
    double *c = pf->c;
    if (pf->chemo) {
        for (int y = 0; y < S; y++)
        for (int x = 0; x < S; x++) {
            c[idx(pf, x, y, 0)]     = c[idx(pf, x, y, 1)];
            c[idx(pf, x, y, N + 1)] = c[idx(pf, x, y, N)];
        }
        for (int z = 0; z < S; z++)
        for (int x = 0; x < S; x++) {
            c[idx(pf, x, 0, z)]     = c[idx(pf, x, 1, z)];
            c[idx(pf, x, N + 1, z)] = c[idx(pf, x, N, z)];
        }
        for (int z = 0; z < S; z++)
        for (int y = 0; y < S; y++) {
            c[idx(pf, 0, y, z)]     = c[idx(pf, 1, y, z)];
            c[idx(pf, N + 1, y, z)] = c[idx(pf, N, y, z)];
        }
        return;
    }
    for (int y = 0; y < S; y++)
    for (int x = 0; x < S; x++) {
        c[idx(pf, x, y, 0)]     = 2.0 * c0 - c[idx(pf, x, y, 1)];
        c[idx(pf, x, y, N + 1)] = 2.0 * c0 - c[idx(pf, x, y, N)];
    }
    for (int z = 0; z < S; z++)
    for (int x = 0; x < S; x++) {
        c[idx(pf, x, 0, z)]     = 2.0 * c0 - c[idx(pf, x, 1, z)];
        c[idx(pf, x, N + 1, z)] = 2.0 * c0 - c[idx(pf, x, N, z)];
    }
    for (int z = 0; z < S; z++)
    for (int y = 0; y < S; y++) {
        c[idx(pf, 0, y, z)]     = 2.0 * c0 - c[idx(pf, 1, y, z)];
        c[idx(pf, N + 1, y, z)] = 2.0 * c0 - c[idx(pf, N, y, z)];
    }
}

PF *pf_new(int N, int NF) {
    PF *pf = xalloc(sizeof(PF));
    pf->N = N; pf->S = N + 2; pf->NF = NF;
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    pf->phi = xalloc(sizeof(double) * s3 * NF);
    pf->lap = xalloc(sizeof(double) * s3 * NF);
    pf->c   = xalloc(sizeof(double) * s3);
    pf->cn  = xalloc(sizeof(double) * s3);
    pf->pk  = xalloc(sizeof(double) * s3);
    pf->ifd = xalloc(sizeof(double) * s3);
    pf->mask = xalloc(s3);
    pf->stack = xalloc(sizeof(int32_t) * s3);
    pf->cg_r = xalloc(sizeof(double) * s3);
    pf->cg_p = xalloc(sizeof(double) * s3);
    pf->cg_ap = xalloc(sizeof(double) * s3);
    pf->cg_d  = xalloc(sizeof(double) * s3);
    pf->cg_b  = xalloc(sizeof(double) * s3);
    pf->cg_id = xalloc(sizeof(double) * s3);
    pf_defaults(pf);
    pf_reset(pf);
    return pf;
}

void pf_free(PF *pf) {
    if (!pf) return;
    free(pf->phi); free(pf->lap); free(pf->c); free(pf->cn);
    free(pf->pk); free(pf->ifd);
    free(pf->mask); free(pf->stack);
    free(pf->cg_r); free(pf->cg_p); free(pf->cg_ap);
    free(pf->cg_d); free(pf->cg_b); free(pf->cg_id);
    free(pf);
}

void pf_defaults(PF *pf) {
    pf->dt = 0.05;
    pf->M = 1.0;
    pf->kappa = 2.0;
    pf->lam = 1.5;
    pf->cth = 0.45;
    pf->D = 1.0;
    pf->gamma = 0.15;
    pf->ksrc = 0.0;
    pf->Km = 0.0;
    pf->c0 = 1.0;
    pf->chemo = 0;
    pf->vcon = 0;
    pf->v0 = 0.05;
    pf->eta = 0.0;
    pf->eta_tau = 100.0;
    pf->vsum = 0.0;
    pf->cmode = 0;
    pf->csweeps = 400;
    pf->ctol = 1e-9;
    pf->cevery = 40;
    pf->last_sweeps = 0;
    pf->last_resid = 0.0;
    pf->tick = 0;
}

void pf_reset(PF *pf) {
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    memset(pf->phi, 0, sizeof(double) * s3 * pf->NF);
    memset(pf->lap, 0, sizeof(double) * s3 * pf->NF);
    for (size_t i = 0; i < s3; i++) pf->c[i] = pf->c0;
    for (size_t i = 0; i < s3; i++)
        for (int f = 0; f < pf->NF; f++) pf->phi[i * pf->NF + f] = -1.0;
    pf->tick = 0;
}

static uint64_t rng_state;
static double frand(void) {
    rng_state ^= rng_state << 13;
    rng_state ^= rng_state >> 7;
    rng_state ^= rng_state << 17;
    return (double)(rng_state >> 11) / 9007199254740992.0;
}

void pf_seed_spheres(PF *pf, int nseed, double radius, double jitter, uint64_t rng) {
    rng_state = rng ? rng : 88172645463325252ULL;
    const int N = pf->N;
    double margin = radius + 2.0;
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    for (size_t i = 0; i < s3; i++)
        for (int f = 0; f < pf->NF; f++) pf->phi[i * pf->NF + f] = -1.0;

    int per = (int)ceil(pow((double)nseed, 1.0 / 3.0));
    if (per < 1) per = 1;
    double cell = (N - 2.0 * margin) / per;
    int placed = 0;
    for (int iz = 0; iz < per && placed < nseed; iz++)
    for (int iy = 0; iy < per && placed < nseed; iy++)
    for (int ix = 0; ix < per && placed < nseed; ix++) {
        double cx = margin + cell * (ix + 0.5) + (frand() - 0.5) * jitter;
        double cy = margin + cell * (iy + 0.5) + (frand() - 0.5) * jitter;
        double cz = margin + cell * (iz + 0.5) + (frand() - 0.5) * jitter;
        double r  = radius * (1.0 + (frand() - 0.5) * 0.1 * jitter);
        int lo[3], hi[3];
        lo[0] = (int)fmax(1, cx - r - 3); hi[0] = (int)fmin(N, cx + r + 3);
        lo[1] = (int)fmax(1, cy - r - 3); hi[1] = (int)fmin(N, cy + r + 3);
        lo[2] = (int)fmax(1, cz - r - 3); hi[2] = (int)fmin(N, cz + r + 3);
        for (int z = lo[2]; z <= hi[2]; z++)
        for (int y = lo[1]; y <= hi[1]; y++)
        for (int x = lo[0]; x <= hi[0]; x++) {
            double d = sqrt((x-cx)*(x-cx) + (y-cy)*(y-cy) + (z-cz)*(z-cz));
            double v = tanh((r - d) / 1.0);
            size_t i = idx(pf, x, y, z);
            for (int f = 0; f < pf->NF; f++) {
                double cur = pf->phi[i * pf->NF + f];
                if (v > cur) pf->phi[i * pf->NF + f] = v;
            }
        }
        placed++;
    }
    pf_boundary(pf);
}

void pf_seed_noise(PF *pf, double amp, uint64_t rng) {
    rng_state = rng ? rng : 123456789ULL;
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    for (size_t i = 0; i < s3; i++)
        for (int f = 0; f < pf->NF; f++)
            pf->phi[i * pf->NF + f] = -1.0 + 2.0 * amp * frand();
    pf_boundary(pf);
}

static void pf_prepare(PF *pf) {
    const int S = pf->S, N = pf->N, NF = pf->NF;
    double vsum = 0.0;
    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++) {
        size_t row = ((size_t)z * S + y) * S;
        for (int x = 1; x <= N; x++) {
            size_t i = row + x, base = i * NF;
            double pk = 0.0, ifd = 0.0;
            for (int f = 0; f < NF; f++) {
                double p = pf->phi[base + f];
                double v = 0.5 * (1.0 + p);
                if (v > pk) pk = v;
                double q = 1.0 - p * p;
                ifd += q * q;
            }
            pf->pk[i]  = pk;
            pf->ifd[i] = 0.75 * ifd;
            vsum += pk;
        }
    }
    pf->vsum = vsum / ((double)N * N * N);
}

/* Radially symmetric pre-equilibration of the nutrient field.
 *
 * The phi field is held fixed and the steady state
 *
 *   0 = D lap(c) - gamma s(r) c + ksrc (c0 - c)
 *
 * is solved exactly (tridiagonal, spherical geometry, zero flux at both
 * ends) on a radial grid built by azimuthally averaging the interface
 * density around the box centre.  The result is interpolated back onto
 * the 3D grid.
 *
 * Why this matters: the interface moves at |v| ~ 1 while the nutrient
 * field relaxes on 1/ksrc ~ 40.  Starting from a uniform c = c0 lets the
 * vesicle run away before the depletion layer has formed, which reads as
 * a spurious "grows to fill the box".
 */
void pf_preequilibrate_c(PF *pf) {
    const int N = pf->N, S = pf->S;
    const double D = pf->D, gam = pf->gamma, ksrc = pf->ksrc, c0 = pf->c0;
    const double dx = 1.0;
    const int Nr = N / 2 + 1;
    const double cx = 0.5 * (N + 1), cy = cx, cz = cx;

    double *srad = calloc((size_t)Nr + 1, sizeof(double));
    double *cnt  = calloc((size_t)Nr + 1, sizeof(double));
    if (!srad || !cnt) { fprintf(stderr, "oom\n"); exit(1); }

    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++)
    for (int x = 1; x <= N; x++) {
        double rx = x - cx, ry = y - cy, rz = z - cz;
        double r = sqrt(rx*rx + ry*ry + rz*rz);
        int j = (int)(r / dx + 0.5);
        if (j > Nr) j = Nr;
        srad[j] += pf->ifd[idx(pf, x, y, z)];
        cnt[j]  += 1.0;
    }
    for (int j = 0; j <= Nr; j++)
        if (cnt[j] > 0.0) srad[j] /= cnt[j];

    /* tridiagonal solve for the radial profile */
    double *ra = calloc((size_t)Nr + 1, sizeof(double));
    double *rb = calloc((size_t)Nr + 1, sizeof(double));
    double *rc = calloc((size_t)Nr + 1, sizeof(double));
    double *rd = calloc((size_t)Nr + 1, sizeof(double));
    double *rx = calloc((size_t)Nr + 1, sizeof(double));
    if (!ra || !rb || !rc || !rd || !rx) { fprintf(stderr, "oom\n"); exit(1); }

    const double A = 1.0 / (dx * dx);
    for (int i = 0; i <= Nr; i++) {
        double al = D * A, aw, ae;
        if (i == 0)            { aw = 0.0;                     ae = al * 6.0; }
        else if (i == Nr)      { aw = al * pow((i - 0.5) / i, 2); ae = 0.0; }
        else                   { aw = al * pow((i - 0.5) / i, 2);
                                 ae = al * pow((i + 0.5) / i, 2); }
        ra[i] = -aw;
        rc[i] = -ae;
        rb[i] = aw + ae + gam * srad[i] + ksrc;
        rd[i] = ksrc * c0;
    }
    for (int i = 1; i <= Nr; i++) {
        double m = ra[i] / rb[i-1];
        rb[i] -= m * rc[i-1];
        rd[i] -= m * rd[i-1];
    }
    rx[Nr] = rd[Nr] / rb[Nr];
    for (int i = Nr - 1; i >= 0; i--) rx[i] = (rd[i] - rc[i] * rx[i+1]) / rb[i];

    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++)
    for (int x = 1; x <= N; x++) {
        double rx0 = x - cx, ry0 = y - cy, rz0 = z - cz;
        double r = sqrt(rx0*rx0 + ry0*ry0 + rz0*rz0) / dx;
        int j = (int)r;
        double t = r - j;
        if (j >= Nr) { j = Nr - 1; t = 1.0; }
        pf->c[idx(pf, x, y, z)] = rx[j] * (1.0 - t) + rx[j+1] * t;
    }
    pf_boundary(pf);

    free(srad); free(cnt);
    free(ra); free(rb); free(rc); free(rd); free(rx);
}

/* ------------------------------------------------------------------
 * Nutrient linear solver
 *
 * On the N^3 interior cells the discrete steady/backward-Euler operator
 * for c is the 7-point stencil
 *
 *   (A x)_i = (alpha + gam*s_i + ksrc) x_i - D * sum_{6 faces} x_nb
 *
 * Ghost faces are folded into the diagonal so that A stays symmetric:
 *   zero-flux (chemostat): ghost = x_i   -> -D on the diagonal
 *   Dirichlet (legacy)   : ghost = 2c0-x_i -> -D on the diagonal and
 *                            +2 D c0 on the right-hand side.
 * A is SPD, so Jacobi-preconditioned conjugate gradients applies.
 * ------------------------------------------------------------------ */

static void pf_c_diag_rhs(PF *pf, double alpha, const double *cold,
                          double *diag, double *b)
{
    const int N = pf->N, S = pf->S;
    const double D = pf->D, gam = pf->gamma, ksrc = pf->ksrc, c0 = pf->c0;
    const int chemo = pf->chemo;
    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++) {
        size_t row = ((size_t)z * S + y) * S;
        int gz = (z == 1 || z == N);
        int gy = (y == 1 || y == N);
        for (int x = 1; x <= N; x++) {
            size_t i = row + x;
            int nghost = ((x == 1 || x == N) ? 1 : 0) + gy + gz;
            /* Base stencil: A_ii = alpha + gam s + ksrc + 6D, A_i,nb = -D.
             * A ghost face is not an unknown, so it is folded in:
             *   zero-flux  c_ghost = c_i      -> A_ii -= D
             *   Dirichlet  c_ghost = 2c0 - c_i -> A_ii += D, rhs += 2D c0
             * The matvec only sums the (6-nghost) interior neighbours. */
            double base = alpha + gam * pf->ifd[i] + ksrc;
            double dd = base + 6.0 * D + (chemo ? -D : D) * (double)nghost;
            diag[i] = dd;
            b[i] = alpha * cold[i] + ksrc * c0
                 + (chemo ? 0.0 : 2.0 * D * c0 * (double)nghost);
        }
    }
}

static void pf_c_matvec(const PF *pf, const double *x, double *y,
                        const double *diag)
{
    const int N = pf->N, S = pf->S;
    const size_t s2 = (size_t)S * S;
    const double D = pf->D;
    #pragma omp parallel for schedule(static)
    for (int z = 1; z <= N; z++)
    for (int y0 = 1; y0 <= N; y0++) {
        size_t row = ((size_t)z * S + y0) * S;
        for (int x0 = 1; x0 <= N; x0++) {
            size_t i = row + x0;
            double sum = 0.0;
            if (x0 > 1) sum += x[i-1];
            if (x0 < N) sum += x[i+1];
            if (y0 > 1) sum += x[i-S];
            if (y0 < N) sum += x[i+S];
            if (z  > 1) sum += x[i-s2];
            if (z  < N) sum += x[i+s2];
            y[i] = diag[i] * x[i] - D * sum;
        }
    }
}

/* Jacobi-preconditioned CG.  x is the initial guess and the result. */
static int pf_c_cg(PF *pf, const double *diag, const double *b,
                   double *x, int maxit, double tol)
{
    const int N = pf->N, S = pf->S;
    const size_t s2 = (size_t)S * S;
    double *r = pf->cg_r, *pp = pf->cg_p, *ap = pf->cg_ap, *zz = pf->cg_d;
    double b2 = 0.0, r2 = 0.0, rz = 0.0;

    #pragma omp parallel for schedule(static) reduction(+:b2)
    for (int z = 1; z <= N; z++)
    for (int y0 = 1; y0 <= N; y0++) {
        size_t row = ((size_t)z * S + y0) * S;
        for (int x0 = 1; x0 <= N; x0++) {
            size_t i = row + x0;
            b2 += b[i] * b[i];
            r[i] = 0.0; pp[i] = 0.0; ap[i] = 0.0; zz[i] = 0.0;
        }
    }
    b2 = sqrt(b2);
    if (b2 <= 0.0) return 0;
    const double target = tol * b2;

    pf_c_matvec(pf, x, ap, diag);
    #pragma omp parallel for schedule(static) reduction(+:r2,rz)
    for (int z = 1; z <= N; z++)
    for (int y0 = 1; y0 <= N; y0++) {
        size_t row = ((size_t)z * S + y0) * S;
        for (int x0 = 1; x0 <= N; x0++) {
            size_t i = row + x0;
            r[i] = b[i] - ap[i];
            r2 += r[i] * r[i];
            zz[i] = r[i] / diag[i];
            pp[i] = zz[i];
            rz += r[i] * zz[i];
        }
    }
    if (sqrt(r2) < target) return 0;

    int it = 0;
    for (; it < maxit; it++) {
        pf_c_matvec(pf, pp, ap, diag);
        double pap = 0.0, rn = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:pap)
        for (int z = 1; z <= N; z++)
        for (int y0 = 1; y0 <= N; y0++) {
            size_t row = ((size_t)z * S + y0) * S;
            for (int x0 = 1; x0 <= N; x0++) {
                size_t i = row + x0;
                pap += pp[i] * ap[i];
            }
        }
        if (!(pap > 0.0)) break;
        const double a = rz / pap;
        #pragma omp parallel for schedule(static) reduction(+:rn)
        for (int z = 1; z <= N; z++)
        for (int y0 = 1; y0 <= N; y0++) {
            size_t row = ((size_t)z * S + y0) * S;
            for (int x0 = 1; x0 <= N; x0++) {
                size_t i = row + x0;
                x[i]  += a * pp[i];
                r[i]  -= a * ap[i];
                rn += r[i] * r[i];
            }
        }
        it++;
        if (sqrt(rn) < target) break;
        double rz2 = 0.0;
        #pragma omp parallel for schedule(static) reduction(+:rz2)
        for (int z = 1; z <= N; z++)
        for (int y0 = 1; y0 <= N; y0++) {
            size_t row = ((size_t)z * S + y0) * S;
            for (int x0 = 1; x0 <= N; x0++) {
                size_t i = row + x0;
                double v = r[i] / diag[i];
                zz[i] = v;
                rz2 += r[i] * v;
            }
        }
        if (!(rz > 0.0)) break;
        const double beta = rz2 / rz;
        rz = rz2;
        #pragma omp parallel for schedule(static)
        for (int z = 1; z <= N; z++)
        for (int y0 = 1; y0 <= N; y0++) {
            size_t row = ((size_t)z * S + y0) * S;
            for (int x0 = 1; x0 <= N; x0++) {
                size_t i = row + x0;
                pp[i] = zz[i] + beta * pp[i];
            }
        }
    }
    return it;
}

/* Red-black Gauss-Seidel sweeps on the same operator (fallback). */
static int pf_c_rbgs(PF *pf, const double *diag, const double *b,
                     double *x, int maxsweep, double tol)
{
    const int N = pf->N, S = pf->S;
    const size_t s2 = (size_t)S * S;
    const double D = pf->D;
    double b2 = 0.0;
    for (int z = 1; z <= N; z++)
    for (int y0 = 1; y0 <= N; y0++) {
        size_t row = ((size_t)z * S + y0) * S;
        for (int x0 = 1; x0 <= N; x0++) { size_t i = row + x0; b2 += b[i]*b[i]; }
    }
    b2 = sqrt(b2);
    if (b2 <= 0.0) return 0;
    const double target = tol * b2;
    double last = 1e30;
    int sw = 0;
    for (; sw < maxsweep; sw++) {
        double ch = 0.0;
        for (int color = 0; color < 2; color++) {
            for (int z = 1; z <= N; z++)
            for (int y0 = 1; y0 <= N; y0++) {
                size_t row = ((size_t)z * S + y0) * S;
                for (int x0 = 1; x0 <= N; x0++) {
                    if (((x0 + y0 + z) & 1) != color) continue;
                    size_t i = row + x0;
                    double sum = 0.0;
                    if (x0 > 1) sum += x[i-1];
                    if (x0 < N) sum += x[i+1];
                    if (y0 > 1) sum += x[i-S];
                    if (y0 < N) sum += x[i+S];
                    if (z  > 1) sum += x[i-s2];
                    if (z  < N) sum += x[i+s2];
                    double nv = (b[i] + D * sum) / diag[i];
                    double dv = nv - x[i];
                    ch += dv * dv;
                    x[i] = nv;
                }
            }
        }
        if (sqrt(ch) < target) { sw++; break; }
        if (fabs(sqrt(ch) - last) < 1e-14) break;
        last = sqrt(ch);
    }
    return sw;
}

/* Quasi-static nutrient field: solve
 *     0 = D lap(c) - gamma * ifd * c + ksrc (c0 - c)
 * with the current phi held fixed.  This is the assumption the 1D
 * reference model makes; it removes the nutrient lag entirely. */
void pf_solve_c(PF *pf)
{
    pf_c_diag_rhs(pf, 0.0, pf->c, pf->cg_id, pf->cg_b);
    /* warm start from the previous field: c moves slowly, so this needs
     * only a handful of CG iterations once the profile has formed */
    int it = pf_c_cg(pf, pf->cg_id, pf->cg_b, pf->c,
                     pf->csweeps, pf->ctol);
    pf->last_sweeps = it;
    pf_boundary_c(pf);
}

/* One backward-Euler step of the nutrient field:
 *     (c_new - c_old)/dt = D lap c_new - gamma ifd c_new + ksrc(c0-c_new)
 * Unconditionally stable, so no sub-cycling is needed; the field keeps
 * its physical relaxation time 1/ksrc instead of the explicit
 * sub-cycle's numerical one. */
void pf_implicit_c(PF *pf)
{
    const double alpha = 1.0 / pf->dt;
    pf_c_diag_rhs(pf, alpha, pf->c, pf->cg_id, pf->cg_b);
    double *cn = pf->cn;
    memcpy(cn, pf->c, sizeof(double) * (size_t)pf->S * pf->S * pf->S);
    int it = pf_c_cg(pf, pf->cg_id, pf->cg_b, cn, pf->csweeps, pf->ctol);
    pf->last_sweeps = it;
    double *tmp = pf->c; pf->c = cn; pf->cn = tmp;
    pf_boundary_c(pf);
}

void pf_step(PF *pf) {
    const int S = pf->S, N = pf->N, NF = pf->NF;
    const size_t s2 = (size_t)S * S;
    const double dt = pf->dt, M = pf->M, kap = pf->kappa;
    const double lam = pf->lam, cth = pf->cth;
    const double D = pf->D, gam = pf->gamma, ksrc = pf->ksrc;
    const double Km = pf->Km, c0 = pf->c0;

    double *phi = pf->phi, *lap = pf->lap;
    double *c = pf->c, *cn = pf->cn;

    pf_prepare(pf);

    /* Osmotic volume constraint: PROPORTIONAL penalty on the volume
     * error, applied as a Lagrange multiplier that acts only near the
     * interface through (1-phi^2).  The bulk phases are untouched (a
     * uniform shift of phi would walk the empty phase upward every step
     * and flood the box).  Proportional (not integral) control is used
     * on purpose: it has no lag, so it cannot enter the limit cycle that
     * an integrator shows when its gain is high enough to beat the
     * interface response time.  eta_tau is the stiffness (gain). */
    double etaf = 0.0;
    if (pf->vcon) {
        double err = pf->vsum - pf->v0;
        etaf = pf->eta_tau * err;
        if (etaf >  4.0) etaf =  4.0;
        if (etaf < -4.0) etaf = -4.0;
        pf->eta = etaf;
    }

    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++) {
        size_t row = ((size_t)z * S + y) * S;
        for (int x = 1; x <= N; x++) {
            size_t i = row + x, base = i * NF;
            size_t nb0 = base - s2 * NF, nb1 = base + s2 * NF;
            size_t nb2 = base - (size_t)S * NF, nb3 = base + (size_t)S * NF;
            size_t nb4 = base - NF, nb5 = base + NF;
            for (int f = 0; f < NF; f++) {
                double v = phi[nb0+f] + phi[nb1+f] + phi[nb2+f]
                         + phi[nb3+f] + phi[nb4+f] + phi[nb5+f];
                lap[base + f] = v - 6.0 * phi[base + f];
            }
        }
    }

    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++) {
        size_t row = ((size_t)z * S + y) * S;
        for (int x = 1; x <= N; x++) {
            size_t i = row + x, base = i * NF;
            double cc = c[i];
            double drive = lam * (cc - cth);

            for (int f = 0; f < NF; f++) {
                double p = phi[base + f];
                double q = 1.0 - p*p;
                double r = M * (kap * lap[base + f] - (p*p*p - p))
                         + drive * q - etaf * q;
                double pn = p + dt * r;
                if (pn >  1.0) pn =  1.0;
                if (pn < -1.0) pn = -1.0;
                phi[base + f] = pn;
            }

        }
    }

    /* ---- nutrient field ------------------------------------------
     * cmode 0: explicit sub-cycled diffusion (dt*6D <= 0.35).
     * cmode 1: backward-Euler implicit, one CG solve per step.
     * cmode 2: quasi-static, re-solve every cevery ticks and hold c.
     * Modes 1 and 2 are unconditionally stable and preserve the true
     * relaxation time; the explicit sub-cycle does not. */
    if (pf->cmode == 1) {
        pf_implicit_c(pf);
    } else if (pf->cmode == 2) {
        if (pf->cevery < 1) pf->cevery = 1;
        if (pf->tick % pf->cevery == 0) pf_solve_c(pf);
    } else if (pf->cmode == 3) {
        /* radial quasi-static: reuse the shipped spherical solver.  This
         * is exactly the assumption the 1D reference model makes, and it
         * costs O(N^3) per call instead of a Krylov solve. */
        if (pf->cevery < 1) pf->cevery = 1;
        if (pf->tick % pf->cevery == 0) pf_preequilibrate_c(pf);
    } else {
        int nsub = 1;
        {
            double need = dt * 6.0 * D;
            if (need > 0.35) nsub = (int)ceil(need / 0.35);
            if (nsub < 1) nsub = 1;
            if (nsub > 400) nsub = 400;
        }
        const double dtc = dt / (double)nsub;
        for (int s = 0; s < nsub; s++) {
            for (int z = 1; z <= N; z++)
            for (int y = 1; y <= N; y++) {
                size_t row = ((size_t)z * S + y) * S;
                for (int x = 1; x <= N; x++) {
                    size_t i = row + x;
                    double cc = pf->c[i];
                    double lc = pf->c[i-1] + pf->c[i+1] + pf->c[i-S] + pf->c[i+S]
                              + pf->c[i-s2] + pf->c[i+s2] - 6.0 * cc;
                    double uptake = (Km > 0.0) ? cc / (cc + Km) : cc;
                    pf->cn[i] = cc + dtc * (D * lc - gam * pf->ifd[i] * uptake
                                            + ksrc * (c0 - cc));
                }
            }
            double *tmp = pf->c; pf->c = pf->cn; pf->cn = tmp;
            pf_boundary_c(pf);
        }
    }

    pf_boundary(pf);
    pf->tick++;
}

void pf_run(PF *pf, long nticks) {
    for (long t = 0; t < nticks; t++) pf_step(pf);
}


static void jacobi_eigen(double A[3][3], double eval[3]) {
    for (int sweep = 0; sweep < 24; sweep++) {
        double off = fabs(A[0][1]) + fabs(A[0][2]) + fabs(A[1][2]);
        if (off < 1e-14) break;
        for (int p = 0; p < 2; p++)
        for (int q = p + 1; q < 3; q++) {
            if (fabs(A[p][q]) < 1e-18) continue;
            double theta = (A[q][q] - A[p][p]) / (2.0 * A[p][q]);
            double t = (theta >= 0 ? 1.0 : -1.0) /
                       (fabs(theta) + sqrt(theta*theta + 1.0));
            double cs = 1.0 / sqrt(t*t + 1.0), sn = t * cs;
            for (int k = 0; k < 3; k++) {
                double akp = A[k][p], akq = A[k][q];
                A[k][p] = cs*akp - sn*akq;
                A[k][q] = sn*akp + cs*akq;
            }
            for (int k = 0; k < 3; k++) {
                double apk = A[p][k], aqk = A[q][k];
                A[p][k] = cs*apk - sn*aqk;
                A[q][k] = sn*apk + cs*aqk;
            }
        }
    }
    for (int i = 0; i < 3; i++) eval[i] = A[i][i];
    for (int i = 0; i < 2; i++)
    for (int j = i + 1; j < 3; j++)
        if (eval[j] > eval[i]) { double t = eval[i]; eval[i] = eval[j]; eval[j] = t; }
}

void pf_stats(PF *pf, double min_cells, int max_kept, PFStats *out) {
    const int S = pf->S, N = pf->N, NF = pf->NF;
    const size_t s2 = (size_t)S * S, s3 = s2 * S;

    memset(out, 0, sizeof(*out));
    out->cmin = 1e30; out->cmax = -1e30;

    memset(pf->mask, 0, s3);
    double csum = 0.0, cif = 0.0;
    long nc = 0, nif = 0, solid = 0;
    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++)
    for (int x = 1; x <= N; x++) {
        size_t i = idx(pf, x, y, z);
        double p0 = pf->phi[i * NF];
        if (p0 > 0.0) { pf->mask[i] = 1; solid++; }
        double cc = pf->c[i];
        csum += cc; nc++;
        if (cc < out->cmin) out->cmin = cc;
        if (cc > out->cmax) out->cmax = cc;
        if (fabs(p0) < 0.6) { cif += cc; nif++; }
    }
    out->vf = nc ? (double)solid / (double)nc : 0.0;
    out->cmean = nc ? csum / (double)nc : 0.0;
    out->c_if_mean = nif ? cif / (double)nif : 0.0;
    out->interface_cells = nif;

    int cap = 64, n = 0;
    PFParticle *parts = xalloc(sizeof(PFParticle) * cap);

    static const int DX[6] = {1,-1,0,0,0,0};
    static const int DY[6] = {0,0,1,-1,0,0};
    static const int DZ[6] = {0,0,0,0,1,-1};

    for (int z = 1; z <= N; z++)
    for (int y = 1; y <= N; y++)
    for (int x = 1; x <= N; x++) {
        size_t sd = idx(pf, x, y, z);
        if (pf->mask[sd] != 1) continue;

        int32_t sp = 0;
        pf->stack[sp++] = (int32_t)sd;
        pf->mask[sd] = 2;

        double sx=0, sy=0, sz=0, sxx=0, syy=0, szz=0, sxy=0, sxz=0, syz=0;
        double cacc = 0.0, cneg = 0.0;
        long cnt = 0, surf = 0, nneg = 0;
        int lox=N+1, hix=0, loy=N+1, hiy=0, loz=N+1, hiz=0;

        while (sp > 0) {
            int32_t cur = pf->stack[--sp];
            int cx = cur % S;
            int cy = (cur / S) % S;
            int cz = cur / (int)s2;
            double px = cx, py = cy, pz = cz;

            cnt++;
            sx += px; sy += py; sz += pz;
            sxx += px*px; syy += py*py; szz += pz*pz;
            sxy += px*py; sxz += px*pz; syz += py*pz;
            cacc += pf->c[cur];
            if (fabs(pf->phi[(size_t)cur * NF]) < 0.6) { cneg += pf->c[cur]; nneg++; }
            if (cx<lox) lox=cx; if (cx>hix) hix=cx;
            if (cy<loy) loy=cy; if (cy>hiy) hiy=cy;
            if (cz<loz) loz=cz; if (cz>hiz) hiz=cz;

            for (int d = 0; d < 6; d++) {
                int nx = cx+DX[d], ny = cy+DY[d], nz = cz+DZ[d];
                if (nx<0||ny<0||nz<0||nx>=S||ny>=S||nz>=S) continue;
                size_t ni = ((size_t)nz*S + ny)*S + nx;
                unsigned char m = pf->mask[ni];
                if (m == 1) { pf->mask[ni] = 2; pf->stack[sp++] = (int32_t)ni; }
                else if (m == 0) surf++;
            }
        }

        if (n == cap) {
            cap *= 2;
            PFParticle *np = xalloc(sizeof(PFParticle) * cap);
            memcpy(np, parts, sizeof(PFParticle) * n);
            free(parts); parts = np;
        }
        PFParticle *pp = &parts[n++];
        memset(pp, 0, sizeof(*pp));
        pp->cells = cnt;
        pp->c_in  = cnt ? cacc / cnt : 0.0;
        pp->c_mem = nneg ? cneg / nneg : 0.0;
        pp->bbox[0] = hix-lox+1; pp->bbox[1] = hiy-loy+1; pp->bbox[2] = hiz-loz+1;
        pp->surface = surf;

        double mx = sx/cnt, my = sy/cnt, mz = sz/cnt;
        pp->cx = mx - (N+1)*0.5; pp->cy = my - (N+1)*0.5; pp->cz = mz - (N+1)*0.5;

        double C[3][3];
        C[0][0] = sxx/cnt - mx*mx;
        C[1][1] = syy/cnt - my*my;
        C[2][2] = szz/cnt - mz*mz;
        C[0][1] = C[1][0] = sxy/cnt - mx*my;
        C[0][2] = C[2][0] = sxz/cnt - mx*mz;
        C[1][2] = C[2][1] = syz/cnt - my*mz;
        double ev[3];
        jacobi_eigen(C, ev);
        pp->I1 = ev[0]; pp->I2 = ev[1]; pp->I3 = ev[2];
        pp->rg = sqrt(ev[0] + ev[1] + ev[2]);
    }

    out->ncomp = n;
    int *order = xalloc(sizeof(int) * (size_t)(n ? n : 1));
    int m = 0;
    for (int i = 0; i < n; i++) if ((double)parts[i].cells >= min_cells) order[m++] = i;
    for (int i = 0; i < m; i++)
    for (int j = i + 1; j < m; j++)
        if (parts[order[j]].cells > parts[order[i]].cells) {
            int t = order[i]; order[i] = order[j]; order[j] = t;
        }
    if (m > max_kept) m = max_kept;

    out->nkept = m;
    out->kept_cells = 0;
    out->parts = xalloc(sizeof(PFParticle) * (size_t)(m ? m : 1));
    for (int i = 0; i < m; i++) {
        out->parts[i] = parts[order[i]];
        out->kept_cells += out->parts[i].cells;
    }
    free(order);
    free(parts);
}

void pf_stats_free(PFStats *s) { free(s->parts); s->parts = NULL; }

int pf_save(const PF *pf, const char *path) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    fwrite(&pf->N, sizeof(int), 1, f);
    fwrite(&pf->NF, sizeof(int), 1, f);
    fwrite(&pf->tick, sizeof(long), 1, f);
    double hdr[10] = { pf->dt, pf->M, pf->kappa, pf->lam, pf->cth,
                       pf->D, pf->gamma, pf->ksrc, pf->Km, pf->c0 };
    fwrite(hdr, sizeof(double), 10, f);
    fwrite(pf->phi, sizeof(double), s3 * pf->NF, f);
    fwrite(pf->c,   sizeof(double), s3, f);
    fclose(f);
    return 0;
}

int pf_load(PF *pf, const char *path) {
    FILE *f = fopen(path, "rb");
    if (!f) return -1;
    int N, NF; long tick;
    if (fread(&N, sizeof(int), 1, f) != 1) { fclose(f); return -1; }
    if (fread(&NF, sizeof(int), 1, f) != 1) { fclose(f); return -1; }
    if (fread(&tick, sizeof(long), 1, f) != 1) { fclose(f); return -1; }
    if (N != pf->N || NF != pf->NF) { fclose(f); return -2; }
    double hdr[10];
    if (fread(hdr, sizeof(double), 10, f) != 10) { fclose(f); return -1; }
    pf->dt=hdr[0]; pf->M=hdr[1]; pf->kappa=hdr[2]; pf->lam=hdr[3]; pf->cth=hdr[4];
    pf->D=hdr[5]; pf->gamma=hdr[6]; pf->ksrc=hdr[7]; pf->Km=hdr[8]; pf->c0=hdr[9];
    pf->tick = tick;
    size_t s3 = (size_t)pf->S * pf->S * pf->S;
    if (fread(pf->phi, sizeof(double), s3 * pf->NF, f) != s3 * pf->NF) { fclose(f); return -1; }
    if (fread(pf->c,   sizeof(double), s3, f) != s3) { fclose(f); return -1; }
    fclose(f);
    return 0;
}


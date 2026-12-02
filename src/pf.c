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

/* phi: zero flux. c: Dirichlet bath at c0 (ghost = 2 c0 - interior). */
static void pf_boundary(PF *pf) {
    const int S = pf->S, N = pf->N, NF = pf->NF;
    const size_t s2 = (size_t)S * S;
    const double c0 = pf->c0;

    for (int f = 0; f < NF; f++) {
        double *p = pf->phi + (size_t)f * s2 * S;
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
    pf_defaults(pf);
    pf_reset(pf);
    return pf;
}

void pf_free(PF *pf) {
    if (!pf) return;
    free(pf->phi); free(pf->lap); free(pf->c); free(pf->cn);
    free(pf->pk); free(pf->ifd);
    free(pf->mask); free(pf->stack);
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
    pf->vcon = 0;
    pf->v0 = 0.05;
    pf->eta = 0.0;
    pf->eta_tau = 100.0;
    pf->vsum = 0.0;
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

    /* ---- nutrient field, sub-cycled ------------------------------
     * Explicit diffusion is stable only for dt * 6D <~ 0.4.  With
     * D = 40 and dt = 5e-3 that is violated by 3x, and the field blows
     * up to 1e180 (seen as garbage c_mem in the CSV).  Rather than
     * forcing the whole model onto a tiny dt -- the phi dynamics are
     * perfectly happy at 5e-3 -- the c update is sub-cycled: nsub
     * substeps of dtc = dt/nsub, chosen so dtc * 6D <= 0.35. */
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
                double cc = c[i];
                double lc = c[i-1] + c[i+1] + c[i-S] + c[i+S]
                          + c[i-s2] + c[i+s2] - 6.0 * cc;
                double uptake = (Km > 0.0) ? cc / (cc + Km) : cc;
                cn[i] = cc + dtc * (D * lc - gam * pf->ifd[i] * uptake
                                    + ksrc * (c0 - cc));
            }
        }
        double *tmp = c; c = cn; cn = tmp;
        pf->c = c; pf->cn = cn;
        pf_boundary_c(pf);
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


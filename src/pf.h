#ifndef PF_H
#define PF_H

#include <stddef.h>
#include <stdint.h>

/* ------------------------------------------------------------------
 * Stage-0 structural layer: N order parameters + one nutrient field.
 *
 *   dphi_f/dt = M [ kappa lap(phi_f) - (phi_f^3 - phi_f) ]
 *               + lam (c - cth) (1 - phi_f^2)
 *
 *   dc/dt     = D lap(c) - gamma * s(phi) * U(c) + ksrc (c0 - c)
 *
 *   s(phi)    = 0.75 * sum_f (1 - phi_f^2)^2      interface density
 *   U(c)      = c            (Km <= 0, linear)
 *             = c/(c+Km)     (Michaelis-Menten)
 *
 * Nutrient is consumed only where there is membrane, so the outside
 * steady state is c(R) = c0 / (1 + R*gamma/D) and growth stops at
 *
 *   R_max = (D/gamma) * (c0/cth - 1)
 *
 * which is the size-control mechanism: bigger vesicle => lower
 * membrane concentration => less driving force.
 *
 * c is held at c0 on the box walls (nutrient bath, Dirichlet).
 * phi uses zero-flux walls.
 * ------------------------------------------------------------------ */

typedef struct {
    int N;             /* interior cells per side                    */
    int S;             /* padded size, S = N + 2                     */
    int NF;            /* number of order-parameter fields           */
    double dt;
    long tick;

    double M;
    double kappa;      /* interface width w = sqrt(2 kappa)          */
    double lam;
    double cth;

    double D;          /* nutrient diffusivity (uniform)             */
    double gamma;      /* per-area uptake coefficient                */
    double ksrc;       /* weak volumetric relaxation to c0           */
    double Km;
    double c0;

    /* osmotic volume constraint (Lagrange multiplier) ---------------
     *   dphi/dt += -M * eta * (1 - phi^2)
     *   d(eta)/dt = (V - v0) / eta_tau
     * V is the mean occupied fraction over all fields.  This is the
     * osmotic-pressure term: it holds total cell volume at v0 while
     * lam*(c-cth) is free to drive shape change and division.
     */
    /* chemostat mode ---------------------------------------------
     * 0 = legacy: c Dirichlet bath c0 on the walls, phi zero-flux.
     * 1 = chemostat: c zero-flux walls + volumetric source ksrc(c0-c),
     *     phi walls pinned to -1 (non-wetting) so no wall nucleation.
     *     This is the configuration that has a stable finite size. */
    int    chemo;

    int    vcon;
    double v0;
    double eta;
    double eta_tau;
    double vsum;       /* scratch: measured volume fraction         */

    /* nutrient solver ------------------------------------------------
     * 0 = legacy: explicit sub-cycled diffusion (dt*6D <= 0.35).
     * 1 = implicit Euler: (I - dt L) c_new = c_old/dt + ksrc c0,
     *     unconditionally stable, keeps the true relaxation lag.
     * 2 = quasi-static: solve 0 = D lap(c) - gamma s c + ksrc(c0-c)
     *     every cevery ticks, hold c in between.  Removes the lag
     *     entirely (this is the 1D reference's assumption).          */
    int    cmode;
    int    csweeps;    /* max red-black Gauss-Seidel sweeps / solve    */
    double ctol;       /* relative residual target (fraction of c0)    */
    int    cevery;     /* quasi-static re-solve period in ticks        */
    int    last_sweeps;
    double last_resid;

    double *phi;       /* NF * S^3, padded                           */
    double *lap;       /* NF * S^3                                   */
    double *c;
    double *cn;
    double *pk;        /* S^3 packing fraction                       */
    double *ifd;       /* S^3 interface density                      */
    double *cg_r, *cg_p, *cg_ap, *cg_d, *cg_b, *cg_id;  /* CG scratch  */

    unsigned char *mask;
    int32_t *stack;
} PF;

typedef struct {
    long   cells;
    double rg;
    double cx, cy, cz;
    double I1, I2, I3;
    double bbox[3];
    long   surface;
    double c_in;
    double c_mem;
} PFParticle;

typedef struct {
    double vf;
    double cmin, cmax, cmean;
    double c_if_mean;
    long   interface_cells;
    int    ncomp;
    int    nkept;
    long   kept_cells;
    PFParticle *parts;
} PFStats;

PF  *pf_new(int N, int NF);
void pf_free(PF *pf);
void pf_defaults(PF *pf);
void pf_reset(PF *pf);

void pf_seed_spheres(PF *pf, int nseed, double radius, double jitter, uint64_t rng);
void pf_seed_noise(PF *pf, double amp, uint64_t rng);

void pf_preequilibrate_c(PF *pf);
void pf_solve_c(PF *pf);          /* quasi-static steady state        */
void pf_implicit_c(PF *pf);       /* one implicit Euler step          */

void pf_step(PF *pf);
void pf_run(PF *pf, long nticks);

void pf_stats(PF *pf, double min_cells, int max_kept, PFStats *out);
void pf_stats_free(PFStats *s);

int pf_save(const PF *pf, const char *path);
int pf_load(PF *pf, const char *path);

#endif

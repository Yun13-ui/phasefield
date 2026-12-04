#include "pf.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

static double now_s(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void usage(void) {
    fprintf(stderr,
"usage:\n"
"  pf run  [opts]\n"
"  pf scan --param <name> --values v1,v2,... [opts]\n"
"opts:\n"
"  --N <int>            interior cells per side        (default 64)\n"
"  --nf <int>           number of phi fields           (default 4)\n"
"  --ticks <long>       total ticks                    (default 2000)\n"
"  --every <long>       stats interval in ticks        (default 100)\n"
"  --nseed <int>        seed spheres                   (default 8)\n"
"  --radius <double>    seed radius in cells           (default 6)\n"
"  --jitter <double>    placement jitter in cells      (default 0.0)\n"
"  --rng <uint64>       rng seed                       (default 12345)\n"
"  --dt --M --kappa --lam --cth --D --gamma --ksrc --Km --c0 <double>\n"
"  --mincells <double>  min component size to keep     (default 20)\n"
"  --maxkept <int>      max components to report       (default 16)\n"
"  --csv <path>         stats csv output (default stdout)\n"
"  --parts <path>       per-particle csv output\n"
"  --save <path>        write restart file at the end\n"
"  --chemo <0|1>        chemostat BCs (c zero-flux + body source,\n"
"                       phi non-wetting wall)             (default 0)\n"
"  --preequil <0|1>     pre-solve the nutrient steady state after\n"
"                       seeding                           (default 0)\n"
"  --cmode <0|1|2>      nutrient update: 0 explicit sub-cycled,\n"
"                       1 backward-Euler implicit, 2 quasi-static  (default 0)\n"
"  --cevery <int>       quasi-static re-solve period in ticks  (default 40)\n"
"  --csweeps <int>      max linear-solver iterations            (default 400)\n"
"  --ctol <double>      relative residual target               (default 1e-9)\n"
"                       seeding                           (default 0)\n"
"  --quiet              suppress the tick table\n");
}

int main(int argc, char **argv) {
    int N = 64, NF = 4, nseed = 8, maxkept = 16;
    long ticks = 2000, every = 100;
    double radius = 6.0, jitter = 0.0, mincells = 20.0;
    unsigned long long rng = 12345;
    const char *csvp = NULL, *partsp = NULL, *savep = NULL;
    int quiet = 0;

    double dt=-1, M=-1, kappa=-1, lam=-1, cth=-1, D=-1;
    double gamma=-1, ksrc=-1, Km=-1, c0=-1;
    double v0=-1, eta_tau=-1;
    int vcon=-1, chemo=-1, preequil=0;
    int cmode=-1, cevery=-1, csweeps=-1;
    double ctol=-1;
    const char *param = NULL, *values = NULL;

    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        if (!strcmp(a, "run") || !strcmp(a, "scan")) continue;
        #define NEEDVAL() (i + 1 < argc ? argv[++i] : (fprintf(stderr, "missing value for %s\n", a), exit(2), ""))
        if (!strcmp(a, "--N")) N = atoi(NEEDVAL());
        else if (!strcmp(a, "--nf")) NF = atoi(NEEDVAL());
        else if (!strcmp(a, "--ticks")) ticks = atol(NEEDVAL());
        else if (!strcmp(a, "--every")) every = atol(NEEDVAL());
        else if (!strcmp(a, "--nseed")) nseed = atoi(NEEDVAL());
        else if (!strcmp(a, "--radius")) radius = atof(NEEDVAL());
        else if (!strcmp(a, "--jitter")) jitter = atof(NEEDVAL());
        else if (!strcmp(a, "--rng")) rng = strtoull(NEEDVAL(), NULL, 10);
        else if (!strcmp(a, "--mincells")) mincells = atof(NEEDVAL());
        else if (!strcmp(a, "--maxkept")) maxkept = atoi(NEEDVAL());
        else if (!strcmp(a, "--csv")) csvp = NEEDVAL();
        else if (!strcmp(a, "--parts")) partsp = NEEDVAL();
        else if (!strcmp(a, "--save")) savep = NEEDVAL();
        else if (!strcmp(a, "--param")) param = NEEDVAL();
        else if (!strcmp(a, "--values")) values = NEEDVAL();
        else if (!strcmp(a, "--quiet")) quiet = 1;
        else if (!strcmp(a, "--dt")) dt = atof(NEEDVAL());
        else if (!strcmp(a, "--M")) M = atof(NEEDVAL());
        else if (!strcmp(a, "--kappa")) kappa = atof(NEEDVAL());
        else if (!strcmp(a, "--lam")) lam = atof(NEEDVAL());
        else if (!strcmp(a, "--cth")) cth = atof(NEEDVAL());
        else if (!strcmp(a, "--D")) D = atof(NEEDVAL());
        else if (!strcmp(a, "--gamma")) gamma = atof(NEEDVAL());
        else if (!strcmp(a, "--ksrc")) ksrc = atof(NEEDVAL());
        else if (!strcmp(a, "--Km")) Km = atof(NEEDVAL());
        else if (!strcmp(a, "--c0")) c0 = atof(NEEDVAL());
        else if (!strcmp(a, "--v0")) v0 = atof(NEEDVAL());
        else if (!strcmp(a, "--etatau")) eta_tau = atof(NEEDVAL());
        else if (!strcmp(a, "--vcon")) vcon = atoi(NEEDVAL());
        else if (!strcmp(a, "--chemo")) chemo = atoi(NEEDVAL());
        else if (!strcmp(a, "--preequil")) preequil = atoi(NEEDVAL());
        else if (!strcmp(a, "--cmode")) cmode = atoi(NEEDVAL());
        else if (!strcmp(a, "--cevery")) cevery = atoi(NEEDVAL());
        else if (!strcmp(a, "--csweeps")) csweeps = atoi(NEEDVAL());
        else if (!strcmp(a, "--ctol")) ctol = atof(NEEDVAL());
        else if (!strcmp(a, "-h") || !strcmp(a, "--help")) { usage(); return 0; }
        else { fprintf(stderr, "unknown arg %s\n", a); usage(); return 2; }
    }

    double vals[64]; int nvals = 0;
    if (param && values) {
        const char *s = values;
        while (*s && nvals < 64) {
            char *end;
            double v = strtod(s, &end);
            if (end == s) break;
            vals[nvals++] = v;
            s = end;
            while (*s == ' ') s++;
            if (*s == ',') s++;
        }
    }
    if (nvals == 0) { vals[0] = 0.0; nvals = 1; }

    FILE *csv = csvp ? fopen(csvp, "w") : stdout;
    if (!csv) { perror(csvp); return 1; }
    FILE *parts = partsp ? fopen(partsp, "w") : NULL;
    if (partsp && !parts) { perror(partsp); return 1; }

    fprintf(csv, "sweep_id,param,value,tick,vf,cmean,cmin,cmax,cif,ncomp,nkept,kept_cells,mean_rg\n");
    if (parts)
        fprintf(parts, "sweep_id,param,value,tick,rank,cells,rg,cx,cy,cz,I1,I2,I3,bx,by,bz,surface,c_in,c_mem\n");

    for (int vi = 0; vi < nvals; vi++) {
        PF *pf = pf_new(N, NF);
        if (dt   >= 0) pf->dt    = dt;
        if (M    >= 0) pf->M     = M;
        if (kappa>= 0) pf->kappa = kappa;
        if (lam  >= 0) pf->lam   = lam;
        if (cth  >= 0) pf->cth   = cth;
        if (D    >= 0) pf->D     = D;
        if (gamma>= 0) pf->gamma = gamma;
        if (ksrc >= 0) pf->ksrc  = ksrc;
        if (Km   >= 0) pf->Km    = Km;
        if (c0   >= 0) pf->c0    = c0;
        if (v0   >= 0) pf->v0    = v0;
        if (eta_tau >= 0) pf->eta_tau = eta_tau;
        if (vcon >= 0) pf->vcon  = vcon;
        if (chemo >= 0) pf->chemo = chemo;
        if (cmode >= 0) pf->cmode = cmode;
        if (cevery >= 0) pf->cevery = cevery;
        if (csweeps >= 0) pf->csweeps = csweeps;
        if (ctol >= 0) pf->ctol = ctol;

        if (param) {
            double v = vals[vi];
            if      (!strcmp(param, "kappa")) pf->kappa = v;
            else if (!strcmp(param, "lam"))   pf->lam   = v;
            else if (!strcmp(param, "cth"))   pf->cth   = v;
            else if (!strcmp(param, "M"))     pf->M     = v;
            else if (!strcmp(param, "D"))     pf->D     = v;
            else if (!strcmp(param, "gamma")) pf->gamma = v;
            else if (!strcmp(param, "ksrc"))  pf->ksrc  = v;
            else if (!strcmp(param, "Km"))    pf->Km    = v;
            else if (!strcmp(param, "c0"))    pf->c0    = v;
            else if (!strcmp(param, "v0"))    pf->v0    = v;
            else if (!strcmp(param, "radius")){ radius = v; }
            else if (!strcmp(param, "nseed")) { nseed = (int)v; }
            else { fprintf(stderr, "unknown param %s\n", param); return 2; }
        }
        pf_reset(pf);
        pf_seed_spheres(pf, nseed, radius, jitter, rng + 1000ull * vi);
        if (preequil) pf_preequilibrate_c(pf);

        if (!quiet)
            fprintf(stderr, "# sweep %d/%d  %s=%g  N=%d nf=%d ticks=%ld\n",
                    vi + 1, nvals, param ? param : "-", param ? vals[vi] : 0.0, N, NF, ticks);

        double t0 = now_s();
        long done = 0;
        while (1) {
            long chunk = every;
            if (done + chunk > ticks) chunk = ticks - done;
            if (chunk > 0) pf_run(pf, chunk);
            done += chunk;

            PFStats st;
            pf_stats(pf, mincells, maxkept, &st);
            double mr = 0.0;
            for (int i = 0; i < st.nkept; i++) mr += st.parts[i].rg;
            if (st.nkept) mr /= st.nkept;

            fprintf(csv, "%d,%s,%g,%ld,%.6f,%.6f,%.6f,%.6f,%.6f,%d,%d,%ld,%.4f\n",
                    vi, param ? param : "-", param ? vals[vi] : 0.0, done,
                    st.vf, st.cmean, st.cmin, st.cmax, st.c_if_mean,
                    st.ncomp, st.nkept, st.kept_cells, mr);

            if (parts)
                for (int i = 0; i < st.nkept; i++) {
                    PFParticle *q = &st.parts[i];
                    fprintf(parts, "%d,%s,%g,%ld,%d,%ld,%.4f,%.3f,%.3f,%.3f,%.4f,%.4f,%.4f,%.1f,%.1f,%.1f,%ld,%.6f,%.6f\n",
                            vi, param ? param : "-", param ? vals[vi] : 0.0, done, i,
                            q->cells, q->rg, q->cx, q->cy, q->cz,
                            q->I1, q->I2, q->I3,
                            q->bbox[0], q->bbox[1], q->bbox[2], q->surface,
                            q->c_in, q->c_mem);
                }

            if (!quiet) {
                double el = now_s() - t0;
                fprintf(stderr, "tick %6ld  vf=%.4f  c=%.4f [%.3f,%.3f]  cif=%.4f  comp=%d kept=%d  it=%d  %6.1fs  %.1f Mcell/s\n",
                        done, st.vf, st.cmean, st.cmin, st.cmax, st.c_if_mean,
                        st.ncomp, st.nkept, pf->last_sweeps, el,
                        done > 0 ? (double)done * N * N * N * NF / el / 1e6 : 0.0);
            }
            pf_stats_free(&st);
            if (done >= ticks) break;
        }

        if (savep) pf_save(pf, savep);
        pf_free(pf);
    }

    if (csv != stdout) fclose(csv);
    if (parts) fclose(parts);
    return 0;
}

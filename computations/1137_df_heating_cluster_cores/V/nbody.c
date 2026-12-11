/* Dossier 1137, verifier V: restricted N-body.
 * Live host charge (and stripped material) as particles with spherical (monopole) self-gravity
 * computed on a fine log-radial grid each step; rigid, tidally truncated satellites (stars + charge)
 * interacting directly with every particle (momentum-conserving pairwise forces, so dynamical
 * friction arises from the particle wake); static in-situ BCG seed (Hernquist) at the origin.
 * Leapfrog KDK, global step.  Units kpc, km/s, Msun.
 * Build: gcc -O3 -ffast-math -fopenmp -o nbody nbody.c -lm
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <omp.h>

#define NG 4000
static double LG0 = -2.5, LG1 = 4.5;   /* log10 r grid of the monopole */
static double gridM[NG + 1];           /* cumulative mass at grid nodes */

typedef struct {
    double tstart, R0, vfrac, dpos[3], dvel[3];
    double *Mst, *Mch;               /* untruncated tables on RTAB */
    double x[3], v[3], a[3];
    double rt, Mbound, Mst_b, Mch_b; /* truncation radius, bound masses */
    double pend_st, pend_ch;         /* stripped mass not yet emitted */
    int active, frozen;
} Sat;

static int NR; static double *RTAB; static double lr0, dlr;

static inline double tab_interp(const double *T, double r) {
    double l = (log(r) - lr0) / dlr;
    if (l <= 0) { double f = r / RTAB[0]; return T[0] * f * f; }
    int i = (int)l; if (i >= NR - 1) return T[NR - 1];
    double w = l - i; return T[i] * (1 - w) + T[i + 1] * w;
}
static inline double sat_M(const Sat *s, double d) {
    double r = d < s->rt ? d : s->rt;
    return tab_interp(s->Mst, r) + tab_interp(s->Mch, r);
}
static double Gc, Mseed, aseed;
static inline double seed_M(double r) { double q = r / (r + aseed); return Mseed * q * q; }

static unsigned long long rng_state = 88172645463325252ULL;
static double urand(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return (rng_state >> 11) * (1.0 / 9007199254740992.0);
}
static double grand(void) { double u = urand() + 1e-300, v = urand(); return sqrt(-2 * log(u)) * cos(2 * M_PI * v); }

static void build_grid(int N, const double *x, const double *m) {
    static double bins[NG + 1];
    memset(bins, 0, sizeof(bins));
    double inv = NG / (LG1 - LG0);
    double rmin = pow(10, LG0);
    double Min = 0;
#pragma omp parallel
    {
        double loc[NG + 1]; double lin = 0;
        memset(loc, 0, sizeof(loc));
#pragma omp for
        for (int i = 0; i < N; i++) {
            if (m[i] == 0) continue;
            double r = sqrt(x[3*i]*x[3*i] + x[3*i+1]*x[3*i+1] + x[3*i+2]*x[3*i+2]);
            if (r < rmin) { lin += m[i]; continue; }   /* counted at node 0 */
            double u = (log10(r) - LG0) * inv;
            if (u >= NG) continue;                      /* escapers: ignored */
            int k = (int)u; double w = u - k;
            /* mass between node k and k+1: assign so that cumulative at node k+1 includes it */
            loc[k + 1] += m[i] * (1 - w);              /* linear share */
            if (k + 2 <= NG) loc[k + 2] += m[i] * w;
        }
#pragma omp critical
        { for (int k = 0; k <= NG; k++) bins[k] += loc[k]; Min += lin; }
    }
    gridM[0] = Min;
    for (int k = 1; k <= NG; k++) gridM[k] = gridM[k - 1] + bins[k];
}
static double RMIN_G = 0.0031622776601683794;
static inline double grid_M(double r) {
    double rmin = RMIN_G;
    if (r < rmin) { double f = r / rmin; return gridM[0] * f * f * f; }
    double u = (log10(r) - LG0) * NG / (LG1 - LG0);
    if (u >= NG) return gridM[NG];
    int k = (int)u; double w = u - k;
    return gridM[k] * (1 - w) + gridM[k + 1] * w;
}
static double host_M(double r) { return grid_M(r) + seed_M(r); }

static double jacobi(const Sat *s, double R) {
    double Mh = host_M(R);
    double h = 1e-3;
    double sl = (log(host_M(R * (1 + h))) - log(host_M(R * (1 - h)))) / (log(1 + h) - log(1 - h));
    double k = R * R * R / (Mh * (3 - sl));
    /* smallest r with r^3 > k * m(<r) */
    for (int i = 0; i < NR; i++) {
        double r = RTAB[i];
        double hh = r * r * r - k * (s->Mst[i] + s->Mch[i]);
        if (hh > 0) {
            if (i == 0) return RTAB[0];
            double r0 = RTAB[i - 1];
            double h0 = r0 * r0 * r0 - k * (s->Mst[i - 1] + s->Mch[i - 1]);
            return r0 + (r - r0) * (-h0) / (hh - h0);
        }
    }
    return RTAB[NR - 1];
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: nbody input.bin outprefix\n"); return 1; }
    FILE *fi = fopen(argv[1], "rb");
    double hd[16];
    if (fread(hd, sizeof(double), 16, fi) != 16) return 2;
    int N = (int)hd[0], Nsat = (int)hd[1]; NR = (int)hd[2]; int Ncap = (int)hd[3];
    double dt = hd[4]; int nsteps = (int)hd[5]; int satevery = (int)hd[6]; Gc = hd[7];
    Mseed = hd[8]; aseed = hd[9]; double mrel_st = hd[10], mrel_ch = hd[11];
    rng_state ^= (unsigned long long)hd[12] * 2654435761ULL; int nsnap = (int)hd[13];
    double *snap = malloc(sizeof(double) * (nsnap > 0 ? nsnap : 1));
    if (nsnap) fread(snap, sizeof(double), nsnap, fi);
    double *x = calloc(3 * (size_t)Ncap, sizeof(double)), *v = calloc(3 * (size_t)Ncap, sizeof(double));
    double *m = calloc(Ncap, sizeof(double)), *ty = calloc(Ncap, sizeof(double));
    double *ax = calloc(3 * (size_t)Ncap, sizeof(double));
    fread(x, sizeof(double), 3 * (size_t)N, fi); fread(v, sizeof(double), 3 * (size_t)N, fi);
    fread(m, sizeof(double), N, fi); fread(ty, sizeof(double), N, fi);
    RTAB = malloc(sizeof(double) * NR); fread(RTAB, sizeof(double), NR, fi);
    lr0 = log(RTAB[0]); dlr = (log(RTAB[NR - 1]) - lr0) / (NR - 1);
    Sat *S = calloc(Nsat > 0 ? Nsat : 1, sizeof(Sat));
    for (int j = 0; j < Nsat; j++) {
        double b[9]; fread(b, sizeof(double), 9, fi);
        S[j].tstart = b[0]; S[j].R0 = b[1]; S[j].vfrac = b[2];
        for (int k = 0; k < 3; k++) { S[j].dpos[k] = b[3 + k]; S[j].dvel[k] = b[6 + k]; }
        S[j].Mst = malloc(sizeof(double) * NR); S[j].Mch = malloc(sizeof(double) * NR);
        fread(S[j].Mst, sizeof(double), NR, fi); fread(S[j].Mch, sizeof(double), NR, fi);
    }
    fclose(fi);
    char fn[512];
    snprintf(fn, sizeof fn, "%s_sat.txt", argv[2]);
    FILE *fs = fopen(fn, "w");
    snprintf(fn, sizeof fn, "%s_log.txt", argv[2]);
    FILE *fl = fopen(fn, "w");

    double t = 0;
    int isnap = 0;
    /* force computation */
    #define FORCES() do { \
        build_grid(N, x, m); \
        for (int j = 0; j < Nsat; j++) S[j].a[0] = S[j].a[1] = S[j].a[2] = 0; \
        double sa[64]; memset(sa, 0, sizeof(sa)); \
        _Pragma("omp parallel") { \
            double la[64]; memset(la, 0, sizeof(la)); \
            _Pragma("omp for schedule(static)") \
            for (int i = 0; i < N; i++) { \
                double xi = x[3*i], yi = x[3*i+1], zi = x[3*i+2]; \
                double r2 = xi*xi + yi*yi + zi*zi, r = sqrt(r2) + 1e-12; \
                double gm = -Gc * (grid_M(r) + seed_M(r)) / (r2 * r + 1e-36); \
                double fx = gm * xi, fy = gm * yi, fz = gm * zi; \
                for (int j = 0; j < Nsat; j++) { if (!S[j].active) continue; \
                    double dx = S[j].x[0] - xi, dy = S[j].x[1] - yi, dz = S[j].x[2] - zi; \
                    double d2 = dx*dx + dy*dy + dz*dz, d = sqrt(d2) + 1e-12; \
                    double g = Gc * sat_M(&S[j], d) / (d2 * d); \
                    fx += g * dx; fy += g * dy; fz += g * dz; \
                    la[3*j] -= m[i] * g * dx; la[3*j+1] -= m[i] * g * dy; la[3*j+2] -= m[i] * g * dz; } \
                ax[3*i] = fx; ax[3*i+1] = fy; ax[3*i+2] = fz; } \
            _Pragma("omp critical") { for (int k = 0; k < 3 * Nsat; k++) sa[k] += la[k]; } } \
        for (int j = 0; j < Nsat; j++) { if (!S[j].active) continue; \
            double Mb = S[j].Mbound; \
            for (int k = 0; k < 3; k++) S[j].a[k] = sa[3*j+k] / Mb; \
            double R = sqrt(S[j].x[0]*S[j].x[0] + S[j].x[1]*S[j].x[1] + S[j].x[2]*S[j].x[2]) + 1e-12; \
            double gs = -Gc * seed_M(R) / (R*R*R); \
            for (int k = 0; k < 3; k++) S[j].a[k] += gs * S[j].x[k]; \
            for (int l = 0; l < Nsat; l++) { if (l == j || !S[l].active) continue; \
                double dx = S[l].x[0]-S[j].x[0], dy = S[l].x[1]-S[j].x[1], dz = S[l].x[2]-S[j].x[2]; \
                double d2 = dx*dx+dy*dy+dz*dz, d = sqrt(d2) + 1e-12; \
                double g = Gc * sat_M(&S[l], d) / (d2 * d); \
                S[j].a[0] += g*dx; S[j].a[1] += g*dy; S[j].a[2] += g*dz; } } \
    } while (0)

    FORCES();
    for (int step = 0; step <= nsteps; step++) {
        /* activation of satellites */
        int changed = 0;
        for (int j = 0; j < Nsat; j++) if (!S[j].active && t >= S[j].tstart) {
            Sat *s = &S[j];
            double R = s->R0;
            double vc = sqrt(Gc * host_M(R) / R);
            for (int k = 0; k < 3; k++) { s->x[k] = R * s->dpos[k]; s->v[k] = s->vfrac * vc * s->dvel[k]; }
            s->rt = jacobi(s, R);
            s->Mst_b = tab_interp(s->Mst, s->rt); s->Mch_b = tab_interp(s->Mch, s->rt);
            s->Mbound = s->Mst_b + s->Mch_b; s->active = 1; changed = 1;
            fprintf(fl, "activate %d t=%g R=%g vc=%g rt=%g Mst=%g Mch=%g\n", j, t, R, vc, s->rt, s->Mst_b, s->Mch_b);
            fflush(fl);
        }
        if (changed) FORCES();
        /* snapshots */
        if (isnap < nsnap && step == (int)snap[isnap]) {
            snprintf(fn, sizeof fn, "%s_snap%02d.bin", argv[2], isnap);
            FILE *fo = fopen(fn, "wb");
            double hh[2] = {(double)N, t}; fwrite(hh, sizeof(double), 2, fo);
            fwrite(x, sizeof(double), 3 * (size_t)N, fo); fwrite(v, sizeof(double), 3 * (size_t)N, fo);
            fwrite(m, sizeof(double), N, fo); fwrite(ty, sizeof(double), N, fo);
            int na = Nsat; double nn = na; fwrite(&nn, sizeof(double), 1, fo);
            for (int j = 0; j < Nsat; j++) {
                double b[8] = {S[j].active, S[j].x[0], S[j].x[1], S[j].x[2], S[j].rt, S[j].Mst_b, S[j].Mch_b, (double)j};
                fwrite(b, sizeof(double), 8, fo);
            }
            fclose(fo);
            fprintf(fl, "snap %d step %d t=%g N=%d\n", isnap, step, t, N); fflush(fl);
            isnap++;
        }
        if (step % satevery == 0) {
            fprintf(fs, "%.6f", t);
            for (int j = 0; j < Nsat; j++) {
                Sat *s = &S[j];
                double R = sqrt(s->x[0]*s->x[0] + s->x[1]*s->x[1] + s->x[2]*s->x[2]);
                fprintf(fs, " %d %.4f %.4f %.5g %.5g", s->active, s->active ? R : -1.0, s->rt, s->Mst_b, s->Mch_b);
            }
            fprintf(fs, "\n");
        }
        if (step == nsteps) break;
        /* kick-drift */
#pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++) {
            v[3*i+k] += 0.5 * dt * ax[3*i+k]; x[3*i+k] += dt * v[3*i+k]; }
        for (int j = 0; j < Nsat; j++) if (S[j].active) for (int k = 0; k < 3; k++) {
            S[j].v[k] += 0.5 * dt * S[j].a[k]; S[j].x[k] += dt * S[j].v[k]; }
        t += dt;
        build_grid(N, x, m);
        /* tidal truncation (monotone) and release of stripped material */
        for (int j = 0; j < Nsat; j++) {
            Sat *s = &S[j]; if (!s->active) continue;
            double R = sqrt(s->x[0]*s->x[0] + s->x[1]*s->x[1] + s->x[2]*s->x[2]);
            if (R <= s->rt) continue;              /* satellite engulfs the centre: merged, frozen */
            double rj = jacobi(s, R);
            if (rj >= s->rt) continue;
            double rold = s->rt;
            s->rt = rj;
            double nst = tab_interp(s->Mst, rj), nch = tab_interp(s->Mch, rj);
            s->pend_st += s->Mst_b - nst; s->pend_ch += s->Mch_b - nch;
            s->Mst_b = nst; s->Mch_b = nch; s->Mbound = nst + nch;
            double vint = sqrt(Gc * s->Mbound / rj);
            for (int typ = 0; typ < 2; typ++) {
                double *pend = typ == 0 ? &s->pend_st : &s->pend_ch;
                double mr = typ == 0 ? mrel_st : mrel_ch;
                while (*pend >= mr && N < Ncap) {
                    double u[3]; double z = 2 * urand() - 1, ph = 2 * M_PI * urand(), sq = sqrt(1 - z*z);
                    u[0] = sq * cos(ph); u[1] = sq * sin(ph); u[2] = z;
                    double rr = rj + (rold - rj) * urand();
                    for (int k = 0; k < 3; k++) {
                        x[3*N+k] = s->x[k] + rr * u[k];
                        v[3*N+k] = s->v[k] + 0.5 * vint * grand() / sqrt(3.0);
                    }
                    m[N] = mr; ty[N] = typ == 0 ? 2 : 1; N++; *pend -= mr;
                }
            }
        }
        FORCES();
        /* last kick */
#pragma omp parallel for schedule(static)
        for (int i = 0; i < N; i++) for (int k = 0; k < 3; k++) v[3*i+k] += 0.5 * dt * ax[3*i+k];
        for (int j = 0; j < Nsat; j++) if (S[j].active) for (int k = 0; k < 3; k++) S[j].v[k] += 0.5 * dt * S[j].a[k];
        if (step % 500 == 0) { fprintf(fl, "step %d t=%g N=%d\n", step, t, N); fflush(fl); }
    }
    fclose(fs); fclose(fl);
    return 0;
}

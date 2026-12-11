/* Dossier 1137 (E): restricted N-body. Live charge particles feel a binned monopole of the live charge plus static
   spherical components (static charge remainder, in-situ BCG seed, deposited stripped material) centred on the
   density centre, and the exact forces of rigid, tidally truncated satellites (stars Hernquist + charge table).
   Satellites feel the live particles pairwise (dynamical friction), the static spherical components and each other.
   Units: kpc, km/s, Msun; time unit kpc/(km/s) = 0.9778 Gyr.
   Usage: run1137 prefix T_gyr dt_myr */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define G 4.30091e-6
#define NB 3000
#define MAXS 32
static long N, NT, NS, NR;
static double *x, *v, *a, *m, *rt, *Mst, *rrs, Mseed, aseed;
static double sm[MAXS], sa[MAXS], sX[MAXS][3], sV[MAXS][3], sA[MAXS][3], *sMch[MAXS], srt[MAXS], sMst0[MAXS];
static int alive[MAXS];
static double dep_rt[NB], dep_M[NB], depS_M[NB];   /* deposited mass (all) and stellar part, on log grid */
static double lrmin = -2.0, lrmax = 4.0, cen[3] = {0, 0, 0};
static double binM[NB];
static int nodep = 1;

static double interp(const double *xs, const double *ys, long n, double xv) {
  if (xv <= xs[0]) return ys[0] * (xv / xs[0]) * (xv / xs[0]) * (xv / xs[0]);
  if (xv >= xs[n - 1]) return ys[n - 1];
  long lo = 0, hi = n - 1;
  while (hi - lo > 1) { long mid = (lo + hi) / 2; if (xs[mid] > xv) hi = mid; else lo = mid; }
  double t = (xv - xs[lo]) / (xs[hi] - xs[lo]);
  return ys[lo] + t * (ys[hi] - ys[lo]);
}
static int gbin(double r) { int b = (int)((log10(r) - lrmin) / (lrmax - lrmin) * NB); return b < 0 ? 0 : (b >= NB ? NB - 1 : b); }
static double binr(int b) { return pow(10, lrmin + (b + 1.0) * (lrmax - lrmin) / NB); }
/* satellite mass enclosed within s (stars + charge, truncated at srt) */
static double satM(int j, double s) {
  double ss = s < srt[j] ? s : srt[j];
  double st = sm[j] * ss * ss / ((ss + sa[j]) * (ss + sa[j]));
  return st + interp(rrs, sMch[j], NR, ss);
}
static double satMstar(int j, double s) { double ss = s < srt[j] ? s : srt[j]; return sm[j] * ss * ss / ((ss + sa[j]) * (ss + sa[j])); }
static double Mstatic(double r) {   /* static charge + seed + deposited */
  return interp(rt, Mst, NT, r) + Mseed * r * r / ((r + aseed) * (r + aseed)) + interp(dep_rt, dep_M, NB, r);
}
static void deposit(double dm, double dms, double ah) {  /* Hernquist of scale ah */
  for (int b = 0; b < NB; b++) { double r = dep_rt[b]; double f = r * r / ((r + ah) * (r + ah)); dep_M[b] += dm * f; depS_M[b] += dms * f; }
}
static void deposit_shell(double dm, double dms, double R) {  /* rho ~ r^-2 between 0.8R and 2R (orbit-spread) */
  double r1 = 0.8 * R, r2 = 2.0 * R;
  for (int b = 0; b < NB; b++) { double r = dep_rt[b]; double f = r <= r1 ? 0 : (r >= r2 ? 1 : (r - r1) / (r2 - r1)); dep_M[b] += dm * f; depS_M[b] += dms * f; }
}
static void monopole(void) {
  memset(binM, 0, sizeof binM);
  for (long i = 0; i < N; i++) {
    double dx = x[3*i] - cen[0], dy = x[3*i+1] - cen[1], dz = x[3*i+2] - cen[2];
    binM[gbin(sqrt(dx*dx + dy*dy + dz*dz))] += m[i];
  }
  for (int b = 1; b < NB; b++) binM[b] += binM[b - 1];
}
static double Mlive(double r) {  /* interpolate cumulative between bins */
  int b = gbin(r); double r1 = binr(b), r0 = b > 0 ? binr(b - 1) : 0;
  double M0 = b > 0 ? binM[b - 1] : 0; double t = (r - r0) / (r1 - r0); if (t < 0) t = 0; if (t > 1) t = 1;
  return M0 + t * (binM[b] - M0);
}
static void forces(void) {
  for (int j = 0; j < NS; j++) sA[j][0] = sA[j][1] = sA[j][2] = 0;
  double sacc[MAXS][3]; memset(sacc, 0, sizeof sacc);
  #pragma omp parallel
  {
    double loc[MAXS][3]; memset(loc, 0, sizeof loc);
    #pragma omp for schedule(static)
    for (long i = 0; i < N; i++) {
      double dx = x[3*i] - cen[0], dy = x[3*i+1] - cen[1], dz = x[3*i+2] - cen[2];
      double r = sqrt(dx*dx + dy*dy + dz*dz) + 1e-6;
      double Mt = Mlive(r) + Mstatic(r);
      double f = -G * Mt / (r * r * r);
      double ax = f * dx, ay = f * dy, az = f * dz;
      for (int j = 0; j < NS; j++) {
        if (!alive[j]) continue;
        double ex = x[3*i] - sX[j][0], ey = x[3*i+1] - sX[j][1], ez = x[3*i+2] - sX[j][2];
        double s = sqrt(ex*ex + ey*ey + ez*ez + 0.01);
        double g = G * satM(j, s) / (s * s * s);
        ax -= g * ex; ay -= g * ey; az -= g * ez;
        loc[j][0] += m[i] * g * ex; loc[j][1] += m[i] * g * ey; loc[j][2] += m[i] * g * ez;
      }
      a[3*i] = ax; a[3*i+1] = ay; a[3*i+2] = az;
    }
    #pragma omp critical
    for (int j = 0; j < NS; j++) for (int k = 0; k < 3; k++) sacc[j][k] += loc[j][k];
  }
  for (int j = 0; j < NS; j++) {
    if (!alive[j]) continue;
    double Mb = satM(j, 1e9);
    for (int k = 0; k < 3; k++) sA[j][k] = sacc[j][k] / Mb;
    double dx = sX[j][0] - cen[0], dy = sX[j][1] - cen[1], dz = sX[j][2] - cen[2];
    double R = sqrt(dx*dx + dy*dy + dz*dz) + 1e-6;
    double f = -G * Mstatic(R) / (R * R * R);
    sA[j][0] += f * dx; sA[j][1] += f * dy; sA[j][2] += f * dz;
    for (int k2 = 0; k2 < NS; k2++) {
      if (k2 == j || !alive[k2]) continue;
      double ex = sX[j][0] - sX[k2][0], ey = sX[j][1] - sX[k2][1], ez = sX[j][2] - sX[k2][2];
      double s = sqrt(ex*ex + ey*ey + ez*ez + 0.01);
      double g = G * satM(k2, s) / (s * s * s);
      sA[j][0] -= g * ex; sA[j][1] -= g * ey; sA[j][2] -= g * ez;
    }
  }
}
static void recentre(void) {  /* shrinking sphere on live particles */
  double c0[3] = {cen[0], cen[1], cen[2]};
  double R = 60.0;
  for (int it = 0; it < 12; it++) {
    double s[3] = {0, 0, 0}, w = 0;
    for (long i = 0; i < N; i++) {
      double dx = x[3*i] - c0[0], dy = x[3*i+1] - c0[1], dz = x[3*i+2] - c0[2];
      if (dx*dx + dy*dy + dz*dz < R * R) { s[0] += m[i] * x[3*i]; s[1] += m[i] * x[3*i+1]; s[2] += m[i] * x[3*i+2]; w += m[i]; }
    }
    if (w <= 0) break;
    for (int k = 0; k < 3; k++) c0[k] = s[k] / w;
    R *= 0.8; if (R < 8) R = 8;
  }
  for (int k = 0; k < 3; k++) cen[k] = c0[k];
}
static void tides(void) {
  for (int j = 0; j < NS; j++) {
    if (!alive[j]) continue;
    double dx = sX[j][0] - cen[0], dy = sX[j][1] - cen[1], dz = sX[j][2] - cen[2];
    double R = sqrt(dx*dx + dy*dy + dz*dz);
    if (R < 1.5) {   /* merged into the centre: becomes static deposit */
      double Mb = satM(j, 1e9), Ms = satMstar(j, 1e9);
      deposit(Mb, Ms, sa[j]); alive[j] = 0; continue;
    }
    double MR = Mlive(R) + Mstatic(R), MR2 = Mlive(R * 1.05) + Mstatic(R * 1.05);
    double slope = log(MR2 / MR) / log(1.05);
    double den = (2.0 - slope) * MR; if (den < 0.1 * MR) den = 0.1 * MR;
    double rj = srt[j];
    for (int it = 0; it < 40; it++) { double rn = R * cbrt(satM(j, rj) / den); if (fabs(rn - rj) < 1e-4 * rj) { rj = rn; break; } rj = 0.5 * (rj + rn); }
    if (rj < srt[j]) {
      double M0 = satM(j, 1e9), S0 = satMstar(j, 1e9);
      srt[j] = rj;
      double dm = M0 - satM(j, 1e9), ds = S0 - satMstar(j, 1e9);
      if (dm > 0 && !nodep) deposit_shell(dm, ds, R);
    }
  }
}
int main(int argc, char **argv) {
  int recen = argc > 4 ? atoi(argv[4]) : 1;
  char fn[512]; const char *pre = argv[1]; double T = atof(argv[2]) / 0.9778, dt = atof(argv[3]) * 1e-3 / 0.9778;
  FILE *f; sprintf(fn, "%s_part.bin", pre); f = fopen(fn, "rb");
  if (fread(&N, 8, 1, f) != 1) return 1;
  double *buf = malloc(sizeof(double) * 7 * N); if (fread(buf, 8, 7 * N, f) != (size_t)(7 * N)) return 1; fclose(f);
  x = malloc(24 * N); v = malloc(24 * N); a = malloc(24 * N); m = malloc(8 * N);
  for (long i = 0; i < N; i++) { for (int k = 0; k < 3; k++) { x[3*i+k] = buf[7*i+k]; v[3*i+k] = buf[7*i+3+k]; } m[i] = buf[7*i+6]; }
  free(buf);
  sprintf(fn, "%s_tab.bin", pre); f = fopen(fn, "rb");
  long hdr[3]; if (fread(hdr, 8, 3, f) != 3) return 1; NT = hdr[0]; NS = hdr[1]; NR = hdr[2];
  double sd[2]; if (fread(sd, 8, 2, f) != 2) return 1; Mseed = sd[0]; aseed = sd[1];
  rt = malloc(8 * NT); Mst = malloc(8 * NT); rrs = malloc(8 * NR);
  if (fread(rt, 8, NT, f) != (size_t)NT || fread(Mst, 8, NT, f) != (size_t)NT || fread(rrs, 8, NR, f) != (size_t)NR) return 1;
  for (int j = 0; j < NS; j++) {
    double p[8]; if (fread(p, 8, 8, f) != 8) return 1;
    sm[j] = p[0]; sa[j] = p[1]; for (int k = 0; k < 3; k++) { sX[j][k] = p[2+k]; sV[j][k] = p[5+k]; }
    sMch[j] = malloc(8 * NR); if (fread(sMch[j], 8, NR, f) != (size_t)NR) return 1;
    srt[j] = 1e3; alive[j] = 1;
  }
  fclose(f);
  for (int b = 0; b < NB; b++) { dep_rt[b] = binr(b); dep_M[b] = 0; depS_M[b] = 0; }
  monopole(); tides(); nodep = 0; forces();
  long nsteps = (long)(T / dt); int nout = 0;
  sprintf(fn, "%s_log.txt", pre); FILE *lg = fopen(fn, "w");
  for (long st = 0; st <= nsteps; st++) {
    if (st % (nsteps / 10) == 0 || st == nsteps) {
      fprintf(lg, "t=%.3f Gyr cen=(%.2f %.2f %.2f)", st * dt * 0.9778, cen[0], cen[1], cen[2]);
      for (int j = 0; j < NS; j++) {
        double dx = sX[j][0] - cen[0], dy = sX[j][1] - cen[1], dz = sX[j][2] - cen[2];
        fprintf(lg, " [%d R=%.1f M=%.2e rt=%.1f %s]", j, sqrt(dx*dx+dy*dy+dz*dz), alive[j] ? satM(j, 1e9) : 0.0, srt[j], alive[j] ? "a" : "m");
      }
      fprintf(lg, "\n"); fflush(lg); nout++;
    }
    if (st == nsteps) break;
    for (long i = 0; i < 3 * N; i++) v[i] += 0.5 * dt * a[i];
    for (int j = 0; j < NS; j++) for (int k = 0; k < 3; k++) sV[j][k] += 0.5 * dt * sA[j][k];
    for (long i = 0; i < 3 * N; i++) x[i] += dt * v[i];
    for (int j = 0; j < NS; j++) for (int k = 0; k < 3; k++) sX[j][k] += dt * sV[j][k];
    if (st % 20 == 0 && recen) recentre();
    monopole();
    if (st % 5 == 0) tides();
    forces();
    for (long i = 0; i < 3 * N; i++) v[i] += 0.5 * dt * a[i];
    for (int j = 0; j < NS; j++) for (int k = 0; k < 3; k++) sV[j][k] += 0.5 * dt * sA[j][k];
  }
  fclose(lg);
  /* final: particle radii/masses about centre, deposits, surviving satellites */
  sprintf(fn, "%s_final.bin", pre); f = fopen(fn, "wb");
  fwrite(&N, 8, 1, f);
  for (long i = 0; i < N; i++) {
    double dx = x[3*i] - cen[0], dy = x[3*i+1] - cen[1], dz = x[3*i+2] - cen[2];
    double rr = sqrt(dx*dx + dy*dy + dz*dz); fwrite(&rr, 8, 1, f); fwrite(&m[i], 8, 1, f);
  }
  long nb = NB; fwrite(&nb, 8, 1, f); fwrite(dep_rt, 8, NB, f); fwrite(dep_M, 8, NB, f); fwrite(depS_M, 8, NB, f);
  fwrite(&NS, 8, 1, f);
  for (int j = 0; j < NS; j++) {
    double dx = sX[j][0] - cen[0], dy = sX[j][1] - cen[1], dz = sX[j][2] - cen[2];
    double out[5] = {sqrt(dx*dx+dy*dy+dz*dz), alive[j] ? satM(j, 1e9) : 0, alive[j] ? satMstar(j, 1e9) : 0, sa[j], srt[j]};
    fwrite(out, 8, 5, f);
  }
  fclose(f);
  sprintf(fn, "%s_pos.bin", pre); f = fopen(fn, "wb");
  fwrite(x, 8, 3 * N, f); fwrite(m, 8, N, f); fclose(f);
  return 0;
}

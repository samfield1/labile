/* Minimal tblite C-API harness: GFN1/GFN2 single point, energy + gradient.
 * Usage: harness <GFN1|GFN2> <file.xyz> [repeats]
 * Reads a plain xyz (Angstrom), prints energy (Eh), gradient (Eh/bohr) and wall time per call.
 * Built natively (gcc) and for wasm32 (emcc, run under node with NODERAWFS). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "tblite.h"

static const char *SYM[] = {"", "H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar"};
static int z_of(const char *s) { for (int z = 1; z < 19; z++) if (!strcmp(SYM[z], s)) return z; return 0; }
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static void die_ctx(tblite_context ctx) { char b[512]; int n = 512; tblite_get_context_error(ctx, b, &n); fprintf(stderr, "tblite: %s\n", b); exit(2); }

int main(int argc, char **argv) {
  if (argc < 3) { fprintf(stderr, "usage: %s GFN1|GFN2 file.xyz [repeats]\n", argv[0]); return 1; }
  int reps = argc > 3 ? atoi(argv[3]) : 1;
  FILE *f = fopen(argv[2], "r");
  if (!f) { perror(argv[2]); return 1; }
  int n; char line[256];
  if (!fgets(line, sizeof line, f) || sscanf(line, "%d", &n) != 1) return 1;
  if (!fgets(line, sizeof line, f)) return 1;
  int *num = malloc(n * sizeof(int)); double *xyz = malloc(3 * n * sizeof(double)), *g = malloc(3 * n * sizeof(double));
  for (int i = 0; i < n; i++) {
    char s[8]; double x, y, z;
    if (!fgets(line, sizeof line, f) || sscanf(line, "%7s %lf %lf %lf", s, &x, &y, &z) != 4) return 1;
    num[i] = z_of(s);
    const double AA2BOHR = 1.0 / 0.52917721067;
    xyz[3*i] = x * AA2BOHR; xyz[3*i+1] = y * AA2BOHR; xyz[3*i+2] = z * AA2BOHR;
  }
  fclose(f);

  tblite_error err = tblite_new_error();
  tblite_context ctx = tblite_new_context();
  tblite_set_context_verbosity(ctx, 0);
  double charge = 0.0; int uhf = 0;
  tblite_structure mol = tblite_new_structure(err, n, num, xyz, &charge, &uhf, NULL, NULL);
  if (tblite_check_error(err)) { char b[512]; int m = 512; tblite_get_error(err, b, &m); fprintf(stderr, "%s\n", b); return 2; }
  tblite_calculator calc = !strcmp(argv[1], "GFN1") ? tblite_new_gfn1_calculator(ctx, mol, NULL) : tblite_new_gfn2_calculator(ctx, mol, NULL);
  if (tblite_check_context(ctx)) die_ctx(ctx);

  double e = 0, t0 = now();
  for (int r = 0; r < reps; r++) {
    tblite_result res = tblite_new_result();
    tblite_get_singlepoint(ctx, mol, calc, res);
    if (tblite_check_context(ctx)) die_ctx(ctx);
    tblite_get_result_energy(err, res, &e);
    tblite_get_result_gradient(err, res, g);
    tblite_delete_result(&res);
  }
  double dt = (now() - t0) / reps;
  printf("method %s natoms %d\nenergy %.12f\n", argv[1], n, e);
  for (int i = 0; i < n; i++) printf("grad %d %.12e %.12e %.12e\n", i, g[3*i], g[3*i+1], g[3*i+2]);
  printf("seconds_per_call %.6f\n", dt);
  tblite_delete_calculator(&calc); tblite_delete_structure(&mol); tblite_delete_context(&ctx); tblite_delete_error(&err);
  return 0;
}

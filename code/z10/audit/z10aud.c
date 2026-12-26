// Audit re-implementation for Theorem Z10 (z10.md), by type.
// Q = Z5^2, element (x,y) -> x+5y.  Subgroups: index 0..4: <(1,m)>, index 5: <(0,1)>.
// usage: z10aud u1 u2 u3 u4  w1 w2 w3 w4   (subgroup indices of the rows U_i and of the columns W_j)
// Cells D_ij: 5-subsets that are transversals of U_i and of W_j.
// Row 1: each cell contains 0, sum_j D^-D = 20 + 4(Q-U_1).  For each row 1: all rows 2 (cells transversals of U_2 and W_j,
// no normalisation) with sum_j D_1j^- D_2j = 4Q ("cross"); among them those with the row condition for U_2.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef uint64_t u64;
static int sub[6][5];
static int insub(int s, int g) { for (int i = 0; i < 5; i++) if (sub[s][i] == g) return 1; return 0; }
static int addq(int a, int b) { return (a % 5 + b % 5) % 5 + 5 * ((a / 5 + b / 5) % 5); }
static int negq(int a) { return (5 - a % 5) % 5 + 5 * ((5 - a / 5) % 5); }
static int diffq(int a, int b) { return addq(a, negq(b)); } // a-b
typedef struct { int e[5]; } cell;
static cell *cells[6][6]; static int ncells[6][6];
static int is_trans(const int *e, int s) { for (int i = 0; i < 5; i++) for (int j = i + 1; j < 5; j++) if (insub(s, diffq(e[i], e[j]))) return 0; return 1; }
static void gen_cells(int u, int w) {
  if (cells[u][w]) return;
  cell *L = malloc(sizeof(cell) * 3125); int n = 0; int e[5];
  for (e[0] = 0; e[0] < 25; e[0]++) for (e[1] = e[0] + 1; e[1] < 25; e[1]++) for (e[2] = e[1] + 1; e[2] < 25; e[2]++)
    for (e[3] = e[2] + 1; e[3] < 25; e[3]++) for (e[4] = e[3] + 1; e[4] < 25; e[4]++)
      if (is_trans(e, u) && is_trans(e, w)) { memcpy(L[n].e, e, sizeof e); n++; }
  cells[u][w] = L; ncells[u][w] = n;
}
static u64 rnd[25];
static u64 rng_state = 88172645463325252ULL;
static u64 rng(void) { rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17; return rng_state; }
static void corr(const cell *a, const cell *b, int *v) { // v[g] += #{(x in a, y in b): y - x = g}
  for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) v[diffq(b->e[j], a->e[i])]++;
}
static int lexmin(const cell *c) { // is c (sorted) the lexicographically least of its 25 translates?
  for (int q = 1; q < 25; q++) { int t[5]; for (int i = 0; i < 5; i++) t[i] = addq(c->e[i], q);
    for (int x = 1; x < 5; x++) { int v = t[x], y = x - 1; while (y >= 0 && t[y] > v) { t[y+1] = t[y]; y--; } t[y+1] = v; }
    for (int i = 0; i < 5; i++) { if (t[i] < c->e[i]) return 0; if (t[i] > c->e[i]) break; } }
  return 1; }
typedef struct { u64 h; int a, b; } ent;
static int cmpent(const void *x, const void *y) { u64 a = ((const ent *)x)->h, b = ((const ent *)y)->h; return a < b ? -1 : a > b; }
int main(int argc, char **argv) {
  int U[4], W[4];
  for (int i = 0; i < 4; i++) { U[i] = atoi(argv[1 + i]); W[i] = atoi(argv[5 + i]); }
  for (int m = 0; m < 5; m++) for (int k = 0; k < 5; k++) sub[m][k] = (k % 5) + 5 * ((k * m) % 5);
  for (int k = 0; k < 5; k++) sub[5][k] = 5 * k;
  for (int g = 0; g < 25; g++) rnd[g] = rng();
  for (int i = 0; i < 2; i++) for (int j = 0; j < 4; j++) gen_cells(U[i], W[j]);
  printf("rows U=(%d,%d,%d,%d) columns W=(%d,%d,%d,%d); cells of row 1:", U[0],U[1],U[2],U[3],W[0],W[1],W[2],W[3]);
  for (int j = 0; j < 4; j++) printf(" %d", ncells[U[0]][W[j]]);
  printf("; cells of row 2:"); for (int j = 0; j < 4; j++) printf(" %d", ncells[U[1]][W[j]]); printf("\n");
  // ---- rows 1: normalised cells (containing 0), brute force with pruning on coefficients
  int nn[4]; cell *nc[4];
  for (int j = 0; j < 4; j++) { cell *L = cells[U[0]][W[j]]; int n = ncells[U[0]][W[j]]; nc[j] = malloc(sizeof(cell) * n); nn[j] = 0;
    for (int i = 0; i < n; i++) if (L[i].e[0] == 0 && lexmin(&L[i])) nc[j][nn[j]++] = L[i]; }
  // meet in the middle for row 1 : auto-correlation vectors
  int target1[25]; for (int g = 0; g < 25; g++) target1[g] = g == 0 ? 20 : (insub(U[0], g) ? 0 : 4);
  long nrow1 = 0; int (*row1)[4] = malloc(sizeof(int[4]) * 4000000);
  {
    long np = (long)nn[2] * nn[3]; ent *T = malloc(sizeof(ent) * np); long t = 0;
    for (int a = 0; a < nn[2]; a++) for (int b = 0; b < nn[3]; b++) { int v[25] = {0}; corr(&nc[2][a], &nc[2][a], v); corr(&nc[3][b], &nc[3][b], v);
      u64 h = 0; for (int g = 0; g < 25; g++) h += rnd[g] * (u64)v[g]; T[t].h = h; T[t].a = a; T[t].b = b; t++; }
    qsort(T, np, sizeof(ent), cmpent);
    u64 ht = 0; for (int g = 0; g < 25; g++) ht += rnd[g] * (u64)target1[g];
    for (int a = 0; a < nn[0]; a++) for (int b = 0; b < nn[1]; b++) { int v[25] = {0}; corr(&nc[0][a], &nc[0][a], v); corr(&nc[1][b], &nc[1][b], v);
      int bad = 0; for (int g = 1; g < 25; g++) if (v[g] > target1[g]) bad = 1; if (bad) continue;
      u64 h = 0; for (int g = 0; g < 25; g++) h += rnd[g] * (u64)v[g]; u64 need = ht - h;
      long lo = 0, hi = np; while (lo < hi) { long mid = (lo + hi) / 2; if (T[mid].h < need) lo = mid + 1; else hi = mid; }
      for (; lo < np && T[lo].h == need; lo++) { int w[25]; memcpy(w, v, sizeof w); corr(&nc[2][T[lo].a], &nc[2][T[lo].a], w); corr(&nc[3][T[lo].b], &nc[3][T[lo].b], w);
        if (!memcmp(w, target1, sizeof w)) { row1[nrow1][0] = a; row1[nrow1][1] = b; row1[nrow1][2] = T[lo].a; row1[nrow1][3] = T[lo].b; nrow1++; } } }
    free(T);
  }
  printf("normalised rows 1 (each cell the least of its translates): %ld\n", nrow1); fflush(stdout);
  // ---- rows 2
  int target2[25]; for (int g = 0; g < 25; g++) target2[g] = g == 0 ? 20 : (insub(U[1], g) ? 0 : 4);
  int n2[4]; cell *c2[4]; for (int j = 0; j < 4; j++) { c2[j] = cells[U[1]][W[j]]; n2[j] = ncells[U[1]][W[j]]; }
  // split columns into two pairs so that the stored table is the smaller one
  int ord[4] = {0, 1, 2, 3};
  for (int i = 0; i < 4; i++) for (int j = i + 1; j < 4; j++) if (n2[ord[i]] < n2[ord[j]]) { int t = ord[i]; ord[i] = ord[j]; ord[j] = t; }
  int A = ord[0], B = ord[3], C = ord[1], D = ord[2]; // iterate over (A,B) and (C,D): balanced
  long npT = (long)n2[C] * n2[D]; ent *T = malloc(sizeof(ent) * npT);
  u64 ht = 0; for (int g = 0; g < 25; g++) ht += rnd[g] * 4;
  u64 *hA = malloc(8 * n2[A]), *hB = malloc(8 * n2[B]), *hC = malloc(8 * n2[C]), *hD = malloc(8 * n2[D]);
  long long cross_total = 0, full_total = 0, rows1_with_cross = 0;
  for (long r = 0; r < nrow1; r++) {
    const cell *R[4]; for (int j = 0; j < 4; j++) R[j] = &nc[j][row1[r][j]];
    int col[4] = {A, B, C, D}; u64 *hh[4] = {hA, hB, hC, hD};
    for (int q = 0; q < 4; q++) { int j = col[q]; for (int i = 0; i < n2[j]; i++) { int v[25] = {0}; corr(R[j], &c2[j][i], v); u64 h = 0; int bad = 0;
        for (int g = 0; g < 25; g++) { h += rnd[g] * (u64)v[g]; if (v[g] > 4) bad = 1; } hh[q][i] = bad ? 0xFFFFFFFFFFFFFFFFULL : h; } }
    long t = 0;
    for (int a = 0; a < n2[C]; a++) { if (hC[a] == 0xFFFFFFFFFFFFFFFFULL) continue; for (int b = 0; b < n2[D]; b++) { if (hD[b] == 0xFFFFFFFFFFFFFFFFULL) continue; T[t].h = hC[a] + hD[b]; T[t].a = a; T[t].b = b; t++; } }
    qsort(T, t, sizeof(ent), cmpent);
    long long cnt = 0;
    for (int a = 0; a < n2[A]; a++) { if (hA[a] == 0xFFFFFFFFFFFFFFFFULL) continue; for (int b = 0; b < n2[B]; b++) { if (hB[b] == 0xFFFFFFFFFFFFFFFFULL) continue;
        u64 need = ht - hA[a] - hB[b];
        long lo = 0, hi = t; while (lo < hi) { long mid = (lo + hi) / 2; if (T[mid].h < need) lo = mid + 1; else hi = mid; }
        for (; lo < t && T[lo].h == need; lo++) { int v[25] = {0}; corr(R[A], &c2[A][a], v); corr(R[B], &c2[B][b], v); corr(R[C], &c2[C][T[lo].a], v); corr(R[D], &c2[D][T[lo].b], v);
          int ok = 1; for (int g = 0; g < 25; g++) if (v[g] != 4) ok = 0; if (!ok) continue;
          cnt++;
          int w[25] = {0}; corr(&c2[A][a], &c2[A][a], w); corr(&c2[B][b], &c2[B][b], w); corr(&c2[C][T[lo].a], &c2[C][T[lo].a], w); corr(&c2[D][T[lo].b], &c2[D][T[lo].b], w);
          if (!memcmp(w, target2, sizeof w)) full_total++; } } }
    cross_total += cnt; if (cnt) rows1_with_cross++;
  }
  printf("rows 1 having a row 2 with the cross condition: %lld ; rows 2 with cross condition (total) %lld ; of these with the row condition %lld\n", rows1_with_cross, cross_total, full_total);
  return 0;
}

// Audit re-implementation (third program) of the half-array search of h100c.md.
// H = P x| <s>, |P| = 25, s of order 4.  Element (k,p) -> index k*25+p, product (k1,p1)(k2,p2) = (k1+k2, p1 + A^k1 p2).
// usage: half3 kind a b c d     kind 0: P=Z25, s acts as multiplication by a ; kind 1: P=Z5^2, s acts as matrix [[a,b],[c,d]]
// For EVERY subgroup W of order 10 containing all involutions (no reduction by Aut):
//   rows 1 = (B1..B4), sizes 7,6,4,3, each block containing 1 and the least of its left translates x^-1 B (x in B),
//   left differences x^-1 y all distinct, = H\W exactly;
//   for each row 1: search row 2 (transversal condition + cross condition only), column by column.
// The log of 2026-12-27 was made with an older label: "rows(all blocks contain 1) N = 504 * ..." there is the
// same number as "canonical rows N" (the number of rows 1 with every block least among its translates).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned __int128 u128;
#define N 100
static int mul[N][N], inv[N], ord_[N];
static int inW[N], cosetW[N], ncos;
static int sizes[4] = {7,6,4,3};
static long long rows_all, rows_canon, rows_with_row2, row2_total, nodes2;
static int blk[4][8];
static u128 ONE = 1;

static int canonical(int *b, int k) {
  int tr[8];
  for (int i = 1; i < k; i++) {
    for (int j = 0; j < k; j++) tr[j] = mul[inv[b[i]]][b[j]];
    // sort
    for (int x = 1; x < k; x++) { int v = tr[x], y = x - 1; while (y >= 0 && tr[y] > v) { tr[y+1] = tr[y]; y--; } tr[y+1] = v; }
    for (int j = 0; j < k; j++) { if (tr[j] < b[j]) return 0; if (tr[j] > b[j]) break; }
  }
  return 1;
}

// row 2: column by column; in column j choose one element from each W-coset not met by B_j; all a^-1 b (a in B_j, b in D2j) distinct overall.
static int freecos[4][10], nfree[4];
static int cosel[10][10];
static long long r2count;
static void row2(int j, int idx, u128 used) {
  nodes2++;
  if (j == 4) { r2count++; return; }
  if (idx == nfree[j]) { row2(j + 1, 0, used); return; }
  int c = freecos[j][idx];
  for (int e = 0; e < 10; e++) {
    int b = cosel[c][e];
    u128 m = 0; int ok = 1;
    for (int i = 0; i < sizes[j]; i++) {
      int d = mul[inv[blk[j][i]]][b];
      if (inW[d] || ((used | m) >> d & 1)) { ok = 0; break; }
      m |= ONE << d;
    }
    if (ok) row2(j, idx + 1, used | m);
  }
}

static u128 fullmask;
static void rec(int j, u128 mask);
static void grow(int j, int len, int from, u128 mask) {
  int k = sizes[j];
  if (len == k) { if (canonical(blk[j], k)) rec(j + 1, mask); return; }
  for (int x = from; x < N; x++) {
    u128 m = mask; int ok = 1;
    for (int i = 0; i < len; i++) {
      int d1 = mul[inv[blk[j][i]]][x], d2 = inv[d1];
      if (inW[d1] || d1 == d2 || (m >> d1 & 1) || (m >> d2 & 1)) { ok = 0; break; }
      if (len == 1) { if (d2 < x) { ok = 0; break; } } else if (d1 < blk[j][1] || d2 < blk[j][1]) { ok = 0; break; }  /* necessary for canonical form */
      m |= ONE << d1; m |= ONE << d2;
    }
    if (!ok) continue;
    blk[j][len] = x;
    grow(j, len + 1, x + 1, m);
  }
}
static void rec(int j, u128 mask) {
  if (j == 4) {
    if (mask != fullmask) { printf("BUG mask\n"); exit(1); }
    rows_all++;
    for (int i = 0; i < 4; i++) if (!canonical(blk[i], sizes[i])) return;
    rows_canon++;
    for (int c = 0; c < 4; c++) {
      int hit[10] = {0};
      for (int i = 0; i < sizes[c]; i++) hit[cosetW[blk[c][i]]] = 1;
      nfree[c] = 0;
      for (int q = 0; q < ncos; q++) if (!hit[q]) freecos[c][nfree[c]++] = q;
      if (nfree[c] != 10 - sizes[c]) { printf("BUG transversal\n"); exit(1); }
    }
    r2count = 0; row2(0, 0, 0);
    if (r2count) rows_with_row2++;
    row2_total += r2count;
    return;
  }
  blk[j][0] = 0;
  grow(j, 1, 1, mask);
}

int main(int argc, char **argv) {
  int kind = atoi(argv[1]), a = atoi(argv[2]), b = atoi(argv[3]), c = atoi(argv[4]), d = atoi(argv[5]);
  int act[4][25];
  for (int p = 0; p < 25; p++) act[0][p] = p;
  for (int k = 1; k <= 4; k++) for (int p = 0; p < 25; p++) {
    int q = act[k-1][p], r;
    if (kind == 0) r = (a * q) % 25;
    else { int x = q % 5, y = q / 5; r = (a*x + b*y) % 5 + 5 * ((c*x + d*y) % 5); }
    if (k < 4) act[k][p] = r; else if (r != p) { printf("action not of order dividing 4\n"); return 1; }
  }
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    int k1 = i / 25, p1 = i % 25, k2 = j / 25, p2 = j % 25, q = act[k1][p2], s;
    if (kind == 0) s = (p1 + q) % 25; else s = (p1 % 5 + q % 5) % 5 + 5 * ((p1 / 5 + q / 5) % 5);
    mul[i][j] = ((k1 + k2) % 4) * 25 + s;
  }
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < N; k++)
    if (mul[mul[i][j]][k] != mul[i][mul[j][k]]) { printf("not associative\n"); return 1; }
  for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) if (mul[i][j] == 0) inv[i] = j; int o = 1, y = i; while (y) { y = mul[y][i]; o++; } ord_[i] = o; }
  int ninv = 0; for (int i = 0; i < N; i++) if (ord_[i] == 2) ninv++;
  int hist[101] = {0}; for (int i = 0; i < N; i++) hist[ord_[i]]++;
  printf("element orders:"); for (int o = 1; o <= 100; o++) if (hist[o]) printf(" %d:%d", o, hist[o]); printf("\n");
  // all subgroups of order 10 containing all involutions: generated by all involutions and one element of order 5
  int seenW[64][N], nW = 0;
  for (int v = 0; v < N; v++) if (ord_[v] == 5) {
    int in[N]; memset(in, 0, sizeof in); in[0] = 1; int ch = 1, sz = 1;
    while (ch) { ch = 0; for (int x = 0; x < N; x++) if (in[x]) for (int g = 0; g < N; g++) if (g == v || ord_[g] == 2) { int y = mul[x][g]; if (!in[y]) { in[y] = 1; ch = 1; sz++; } } }
    if (sz != 10) continue;
    int dup = 0; for (int w = 0; w < nW; w++) if (!memcmp(seenW[w], in, sizeof in)) dup = 1;
    if (!dup) memcpy(seenW[nW++], in, sizeof in);
  }
  printf("involutions %d, subgroups W of order 10 containing all involutions: %d\n", ninv, nW);
  for (int w = 0; w < nW; w++) {
    memcpy(inW, seenW[w], sizeof inW);
    fullmask = 0; for (int x = 0; x < N; x++) if (!inW[x]) fullmask |= ONE << x;
    for (int x = 0; x < N; x++) cosetW[x] = -1;
    ncos = 0;
    for (int x = 0; x < N; x++) if (cosetW[x] < 0) { int e = 0; for (int y = 0; y < N; y++) if (inW[y]) { cosetW[mul[x][y]] = ncos; cosel[ncos][e++] = mul[x][y]; } ncos++; }
    rows_all = rows_canon = rows_with_row2 = row2_total = nodes2 = 0;
    rec(0, 0);
    printf("W#%d = {", w); for (int x = 0; x < N; x++) if (inW[x]) printf(" %d", x);
    printf(" }: rows 1 %lld ; with a row 2 (transversal+cross) %lld ; row2 total %lld ; nodes2 %lld\n",
           rows_canon, rows_with_row2, row2_total, nodes2);
    fflush(stdout);
  }
  return 0;
}

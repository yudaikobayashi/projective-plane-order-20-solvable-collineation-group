/* k3x.c -- K3 (= Phi(S)) level of a Z3-symmetric Heis matrix M, dedicated search (no SAT).
   Input line: "name | r0 / r1 / ... / r7", row i = 24 ints b[i][j][d] (j = 0..7, d = 0..2), b[i][j][d] = a(R_i^t, T_j^{t+d}).
   Unknown x[i][j][d] in Z[w] splitting b[i][j][d] (c0 + c1 w + c2 w^2, c >= 0, sum = b).
   X(R_i^t, T_j^u) = x[i][j][u-t] (block circulant); X X* = n I  <=>  U_s U_s* = n I (s = 0,1,2),
   U_s[i][j] = sum_d x[i][j][d] w^{s d}.  A cell value is the triple (U_0, U_1, U_2)[i][j]  (equivalent to (x_0, x_1, x_2)).
   Gauge: column phases (w^k on the whole column j of every U_s) -> every cell of the first row canonical;
          row phases -> first nonzero cell of every other row canonical.
   Rows: meet in the middle on column halves, key = (3 partial norms, partial inner products with the first row for s = 0,1,2).
   usage: k3x.exe infile start stop n maxsol nodelimit donefile logfile      (lines numbered from 0; resumable by done file)
   result: contradiction / found / undecided (node limit). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <unistd.h>
#endif
#define MAXN 8
#define KC 3
static int N, H;
typedef struct { signed char a, b; } zw;
typedef struct { zw u[KC]; } cell;
static int NT;
static int B[MAXN][MAXN][3];
static int TG[KC][MAXN][MAXN][2]; static int rowgauge;   /* targets U_s U_s* ; row gauge only if all targets are diagonal */
static cell *opt[MAXN][MAXN]; static int nopt[MAXN][MAXN];
static cell *copt[MAXN][MAXN]; static int ncopt[MAXN][MAXN];
static long long nodes, nodelimit, nsol, maxsol; static int aborted;
static cell sol[MAXN][MAXN]; static int havesol;
static FILE *logf;

static inline int nrm(zw u) { return u.a * u.a - u.a * u.b + u.b * u.b; }
static inline zw mw(zw u) { zw r; r.a = -u.b; r.b = u.a - u.b; return r; }
static inline zw zadd(zw u, zw v) { zw r; r.a = u.a + v.a; r.b = u.b + v.b; return r; }
static inline void hp(zw u, zw v, int *re, int *im) { *re += u.a * v.a + u.b * v.b - u.a * v.b; *im += u.b * v.a - u.a * v.b; }
static inline cell crot(cell c) { for (int s = 0; s < KC; s++) c.u[s] = mw(c.u[s]); return c; }
static int ccmp(const cell *x, const cell *y) { for (int s = 0; s < KC; s++) { if (x->u[s].a != y->u[s].a) return x->u[s].a - y->u[s].a; if (x->u[s].b != y->u[s].b) return x->u[s].b - y->u[s].b; } return 0; }
static inline int czero(const cell *c) { for (int s = 0; s < KC; s++) if (c->u[s].a || c->u[s].b) return 0; return 1; }
static int ciscanon(cell c) { cell r1 = crot(c), r2 = crot(r1); return ccmp(&c, &r1) <= 0 && ccmp(&c, &r2) <= 0; }

static int splits(int m, zw *out) { int k = 0; for (int c0 = 0; c0 <= m; c0++) for (int c1 = 0; c0 + c1 <= m; c1++) { int c2 = m - c0 - c1; out[k].a = (signed char)(c0 - c2); out[k].b = (signed char)(c1 - c2); k++; } return k; }

static void build_options(void) {
  zw s[3][80]; int ns[3];
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    for (int d = 0; d < 3; d++) ns[d] = splits(B[i][j][d], s[d]);
    int tot = ns[0] * ns[1] * ns[2];
    opt[i][j] = (cell *)realloc(opt[i][j], tot * sizeof(cell)); copt[i][j] = (cell *)realloc(copt[i][j], tot * sizeof(cell));
    nopt[i][j] = 0; ncopt[i][j] = 0;
    for (int p = 0; p < ns[0]; p++) for (int q = 0; q < ns[1]; q++) for (int r = 0; r < ns[2]; r++) {
      zw x0 = s[0][p], x1 = s[1][q], x2 = s[2][r]; cell c;
      for (int t = 0; t < KC; t++) {  /* U_t = x0 + w^t x1 + w^{2t} x2 */
        zw y1 = x1, y2 = x2;
        for (int e = 0; e < t; e++) y1 = mw(y1);
        for (int e = 0; e < (2 * t) % 3; e++) y2 = mw(y2);
        c.u[t] = zadd(zadd(x0, y1), y2);
      }
      int nn = 0; for (int t = 0; t < KC; t++) nn |= nrm(c.u[t]) > TG[t][i][i][0];
      if (nn) continue;   /* a cell norm above the row target can never be used */
      opt[i][j][nopt[i][j]++] = c;
      if (czero(&c) || ciscanon(c)) copt[i][j][ncopt[i][j]++] = c;
    }
  }
}

typedef struct { cell *v; long long n, cap; } rlist;
static void rl_push(rlist *L, const cell *row) {
  if (L->n == L->cap) { L->cap = L->cap ? 2 * L->cap : 64; L->v = (cell *)realloc(L->v, (size_t)L->cap * N * sizeof(cell)); if (!L->v) { fprintf(stderr, "oom\n"); exit(2); } }
  memcpy(L->v + L->n * N, row, N * sizeof(cell)); L->n++;
}

#define KL (KC + 2 * KC)
typedef struct { short k[KL]; int idx; } kent;
static int kcmp(const void *x, const void *y) { const kent *a = x, *b = y; for (int t = 0; t < KL; t++) if (a->k[t] != b->k[t]) return a->k[t] - b->k[t]; return 0; }
static cell *half2; static long long nh2, caph2; static kent *keys2;
static cell cur[MAXN];
static int g_row, g_mode, g_prow; static const cell *g_prior;

static int ord[MAXN]; static cell *fo[MAXN]; static int nfo[MAXN]; static cell fobuf[MAXN][4096];
static long long kills[MAXN];

static void enum_half(int p, int pend, int *nm, int *ip, int store, rlist *out) {
  for (int s = 0; s < KC; s++) if (nm[s] > TG[s][g_row][g_row][0]) return;
  if (p == pend) {
    if (store) {
      if (nh2 == caph2) { caph2 = caph2 ? 2 * caph2 : 4096; half2 = (cell *)realloc(half2, (size_t)caph2 * N * sizeof(cell)); keys2 = (kent *)realloc(keys2, (size_t)caph2 * sizeof(kent)); if (!half2 || !keys2) { fprintf(stderr, "oom\n"); exit(2); } }
      memcpy(half2 + nh2 * N, cur, N * sizeof(cell));
      for (int s = 0; s < KC; s++) keys2[nh2].k[s] = (short)nm[s];
      for (int t = 0; t < 2 * KC; t++) keys2[nh2].k[KC + t] = (short)ip[t];
      keys2[nh2].idx = (int)nh2; nh2++;
    } else {
      kent need; for (int s = 0; s < KC; s++) need.k[s] = (short)(TG[s][g_row][g_row][0] - nm[s]);
      for (int t = 0; t < 2 * KC; t++) need.k[KC + t] = (short)((g_prior ? TG[t / 2][g_row][g_prow][t % 2] : 0) - ip[t]);
      long long lo = 0, hi = nh2;
      while (lo < hi) { long long mid = (lo + hi) / 2; if (kcmp(&keys2[mid], &need) < 0) lo = mid + 1; else hi = mid; }
      for (long long t = lo; t < nh2 && kcmp(&keys2[t], &need) == 0; t++) {
        const cell *h2 = half2 + (long long)keys2[t].idx * N;
        for (int q = H; q < N; q++) cur[ord[q]] = h2[ord[q]];
        if (g_mode == 0 && rowgauge) { int ok = 1; for (int jj = 0; jj < N; jj++) if (!czero(&cur[jj])) { ok = ciscanon(cur[jj]); break; } if (!ok) continue; }
        rl_push(out, cur);
      }
    }
    return;
  }
  int j = ord[p]; int no = nfo[j]; cell *os = fo[j];
  for (int t = 0; t < no; t++) {
    cell c = os[t]; cur[j] = c; int nm2[KC], ip2[2 * KC];
    for (int s = 0; s < KC; s++) { nm2[s] = nm[s] + nrm(c.u[s]); ip2[2 * s] = ip[2 * s]; ip2[2 * s + 1] = ip[2 * s + 1]; if (g_prior) hp(c.u[s], g_prior[j].u[s], &ip2[2 * s], &ip2[2 * s + 1]); }
    enum_half(p + 1, pend, nm2, ip2, store, out);
  }
}

/* option lists per column (column-norm prune against the first row when the target is n I: U*U = n I too),
   then a column split into two halves of nearly equal product size */
static void gen_rows(int r, const cell *prior, int prow, int mode, rlist *out) {
  int nm[KC] = {0}, ip[2 * KC] = {0};
  g_row = r; g_prior = prior; g_prow = prow; g_mode = mode; nh2 = 0;
  double lg[MAXN];
  for (int j = 0; j < N; j++) {
    int no = mode ? ncopt[r][j] : nopt[r][j]; cell *os = mode ? copt[r][j] : opt[r][j];
    if (prior && rowgauge) {
      int k = 0;
      for (int t = 0; t < no; t++) { int ok = 1; for (int s = 0; s < KC; s++) if (nrm(os[t].u[s]) + nrm(prior[j].u[s]) > NT) ok = 0; if (ok) { if (k >= 4096) { fprintf(stderr, "fobuf\n"); exit(2); } fobuf[j][k++] = os[t]; } }
      fo[j] = fobuf[j]; nfo[j] = k;
    } else { fo[j] = os; nfo[j] = no; }
    if (nfo[j] == 0) return;
    lg[j] = __builtin_log((double)nfo[j]);
  }
  /* balanced split: subset of size H with log-size closest to half */
  double tot = 0; for (int j = 0; j < N; j++) tot += lg[j];
  int bestm = 0; double bestd = 1e18;
  for (int m = 0; m < (1 << N); m++) {
    if (__builtin_popcount(m) != H) continue;
    double a = 0; for (int j = 0; j < N; j++) if (m >> j & 1) a += lg[j];
    double d = a - tot / 2; if (d < 0) d = -d;
    if (d < bestd) { bestd = d; bestm = m; }
  }
  int k = 0; for (int j = 0; j < N; j++) if (bestm >> j & 1) ord[k++] = j;
  for (int j = 0; j < N; j++) if (!(bestm >> j & 1)) ord[k++] = j;
  enum_half(H, N, nm, ip, 1, NULL);
  qsort(keys2, (size_t)nh2, sizeof(kent), kcmp);
  enum_half(0, H, nm, ip, 0, out);
}

static inline int orth(const cell *u, int ru, const cell *v, int rv) {
  for (int s = 0; s < KC; s++) { int re = 0, im = 0; for (int j = 0; j < N; j++) hp(u[j].u[s], v[j].u[s], &re, &im); if (re != TG[s][ru][rv][0] || im != TG[s][ru][rv][1]) return 0; }
  return 1;
}

static cell chosen[MAXN][MAXN]; static int chosen_row[MAXN];
static void record(int depth) {
  nsol++;
  if (!havesol) { havesol = 1; for (int d = 0; d < depth; d++) memcpy(sol[chosen_row[d]], chosen[d], N * sizeof(cell)); }
}

static void dfs(int depth, rlist *L, int *rem, int nrem) {
  if (aborted || nsol >= maxsol) return;
  if (++nodes > nodelimit) { aborted = 1; return; }
  if (nrem == 0) { record(depth); return; }
  int bi = 0; for (int t = 1; t < nrem; t++) if (L[t].n < L[bi].n) bi = t;
  if (L[bi].n == 0) return;
  int r = rem[bi];
  rlist *NL = (rlist *)calloc(nrem, sizeof(rlist)); int nr2[MAXN], k = 0;
  for (int t = 0; t < nrem; t++) if (t != bi) nr2[k++] = rem[t];
  for (long long c = 0; c < L[bi].n && !aborted && nsol < maxsol; c++) {
    const cell *v = L[bi].v + c * N; int ok = 1, kk = 0;
    for (int t = 0; t < nrem; t++) {
      if (t == bi) continue;
      NL[kk].n = 0;
      for (long long e = 0; e < L[t].n; e++) if (orth(L[t].v + e * N, rem[t], v, r)) rl_push(&NL[kk], L[t].v + e * N);
      if (NL[kk].n == 0) { ok = 0; break; }
      kk++;
    }
    if (!ok) continue;
    memcpy(chosen[depth], v, N * sizeof(cell)); chosen_row[depth] = r;
    dfs(depth + 1, NL, nr2, nrem - 1);
  }
  for (int t = 0; t < nrem; t++) free(NL[t].v);
  free(NL);
}

static int check_solution(void) {   /* full 24 x 24 check of X X* = n I from the x values */
  zw x[MAXN][MAXN][3];
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) {
    /* x_d = (U0 + w^{-d} U1 + w^{-2d} U2) / 3 ; recover by search over options */
    int found = 0; zw s[3][80]; int ns[3];
    for (int d = 0; d < 3; d++) ns[d] = splits(B[i][j][d], s[d]);
    for (int p = 0; p < ns[0] && !found; p++) for (int q = 0; q < ns[1] && !found; q++) for (int r = 0; r < ns[2] && !found; r++) {
      int ok = 1;
      for (int t = 0; t < KC; t++) { zw y1 = s[1][q], y2 = s[2][r]; for (int e = 0; e < t; e++) y1 = mw(y1); for (int e = 0; e < (2 * t) % 3; e++) y2 = mw(y2); zw u = zadd(zadd(s[0][p], y1), y2); if (u.a != sol[i][j].u[t].a || u.b != sol[i][j].u[t].b) ok = 0; }
      if (ok) { found = 1; x[i][j][0] = s[0][p]; x[i][j][1] = s[1][q]; x[i][j][2] = s[2][r]; }
    }
    if (!found) return 0;
  }
  for (int t = 0; t < 3; t++) for (int i = 0; i < N; i++) for (int t2 = 0; t2 < 3; t2++) for (int i2 = 0; i2 < N; i2++) {
    int re = 0, im = 0;
    for (int u = 0; u < 3; u++) for (int j = 0; j < N; j++) hp(x[i][j][(u - t + 3) % 3], x[i2][j][(u - t2 + 3) % 3], &re, &im);
    if (rowgauge && (re != ((t == t2 && i == i2) ? NT : 0) || im)) return 0;
  }
  for (int t = 0; t < KC; t++) for (int i = 0; i < N; i++) for (int i2 = 0; i2 < N; i2++) {
    int re = 0, im = 0; for (int j = 0; j < N; j++) hp(sol[i][j].u[t], sol[i2][j].u[t], &re, &im);
    if (re != TG[t][i][i2][0] || im != TG[t][i][i2][1]) return 0;
  }
  return 1;
}

/* global symmetries for D = n I (b unchanged): x_d -> w^d x_d  (U_s -> U_{s+1}) and x -> conj x (U_s -> conj U_{-s}).
   The first row is kept only if it is lexicographically minimal (after column canonicalization) among its 6 images. */
static inline zw zconj(zw u) { zw r; r.a = u.a - u.b; r.b = -u.b; return r; }
static cell ccanon(cell c) { cell r1 = crot(c), r2 = crot(r1), m = c; if (ccmp(&r1, &m) < 0) m = r1; if (ccmp(&r2, &m) < 0) m = r2; return m; }
static int row_min6(const cell *v) {
  for (int g = 1; g < 6; g++) {
    int sh = g % 3, cj = g / 3, cmp = 0;
    for (int j = 0; j < N && !cmp; j++) {
      cell c = v[j], t;
      for (int s = 0; s < KC; s++) { int src = cj ? (3 - s) % 3 : s; src = (src + sh) % 3; t.u[s] = cj ? zconj(c.u[src]) : c.u[src]; }
      if (czero(&t)) { if (!czero(&v[j])) cmp = -1; else cmp = 0; continue; }
      t = ccanon(t); cmp = ccmp(&t, &v[j]);
    }
    if (cmp < 0) return 0;
  }
  return 1;
}

/* ---------- fast path (target n I): per-row half lists computed once per M, joined by hashing for each first row ---------- */
typedef struct { int ord[MAXN]; long long n[2]; unsigned short *ix[2]; unsigned char *nm[2]; long long cap[2]; } halves;
static halves HV[MAXN];
static int hv_row, hv_side, hv_cnt; static unsigned short hv_cur[MAXN];
static void hv_rec(int p, int pend, int *nm) {
  for (int s = 0; s < KC; s++) if (nm[s] > NT) return;
  if (p == pend) {
    halves *h = &HV[hv_row]; int sd = hv_side;
    if (h->n[sd] == h->cap[sd]) { h->cap[sd] = h->cap[sd] ? 2 * h->cap[sd] : 4096; h->ix[sd] = realloc(h->ix[sd], h->cap[sd] * H * sizeof(unsigned short)); h->nm[sd] = realloc(h->nm[sd], h->cap[sd] * KC); if (!h->ix[sd] || !h->nm[sd]) { fprintf(stderr, "oom\n"); exit(2); } }
    for (int q = 0; q < H; q++) h->ix[sd][h->n[sd] * H + q] = hv_cur[q];
    for (int s = 0; s < KC; s++) h->nm[sd][h->n[sd] * KC + s] = (unsigned char)nm[s];
    h->n[sd]++; return;
  }
  int j = HV[hv_row].ord[p];
  for (int t = 0; t < nopt[hv_row][j]; t++) {
    cell c = opt[hv_row][j][t]; int nm2[KC]; for (int s = 0; s < KC; s++) nm2[s] = nm[s] + nrm(c.u[s]);
    hv_cur[p - (hv_side ? H : 0)] = (unsigned short)t; hv_rec(p + 1, pend, nm2);
  }
}
static void build_halves(int r) {
  halves *h = &HV[r]; h->n[0] = h->n[1] = 0;
  double lg[MAXN], tot = 0; for (int j = 0; j < N; j++) { lg[j] = __builtin_log((double)(nopt[r][j] ? nopt[r][j] : 1)); tot += lg[j]; }
  int bestm = 0; double bestd = 1e18;
  for (int m = 0; m < (1 << N); m++) { if (__builtin_popcount(m) != H || N - H != H) { if (__builtin_popcount(m) != H) continue; } double a = 0; for (int j = 0; j < N; j++) if (m >> j & 1) a += lg[j]; double d = a - tot / 2; if (d < 0) d = -d; if (d < bestd) { bestd = d; bestm = m; } }
  int k = 0; for (int j = 0; j < N; j++) if (bestm >> j & 1) h->ord[k++] = j;
  for (int j = 0; j < N; j++) if (!(bestm >> j & 1)) h->ord[k++] = j;
  int nm[KC] = {0};
  hv_row = r; hv_side = 0; hv_rec(0, H, nm);
  hv_side = 1; hv_rec(H, N, nm);
}
static int TAB[MAXN][4096][2 * KC];
static int *hhead, *hnext, *hstamp; static long long hcap; static int hgen;
static short *hkey;
static inline unsigned long long hk(const short *k) { unsigned long long h = 1469598103934665603ULL; for (int t = 0; t < KL; t++) { h ^= (unsigned short)k[t]; h *= 1099511628211ULL; } return h; }
static void fast_rows(int r, const cell *v, rlist *out) {
  halves *h = &HV[r];
  for (int j = 0; j < N; j++) {
    if (nopt[r][j] > 4096) { fprintf(stderr, "tab\n"); exit(2); }
    for (int t = 0; t < nopt[r][j]; t++) for (int s = 0; s < KC; s++) { int re = 0, im = 0; hp(opt[r][j][t].u[s], v[j].u[s], &re, &im); TAB[j][t][2 * s] = re; TAB[j][t][2 * s + 1] = im; }
  }
  long long n2 = h->n[1];
  long long need = 1; while (need < 2 * n2 + 2) need <<= 1;
  if (need > hcap) { hcap = need; hhead = realloc(hhead, hcap * sizeof(int)); hstamp = realloc(hstamp, hcap * sizeof(int)); memset(hstamp, 0, hcap * sizeof(int)); hgen = 0; }
  static long long ncap = 0; if (n2 > ncap) { ncap = n2; hnext = realloc(hnext, ncap * sizeof(int)); hkey = realloc(hkey, ncap * KL * sizeof(short)); }
  hgen++; if (hgen == 0x7fffffff) { memset(hstamp, 0, hcap * sizeof(int)); hgen = 1; }
  unsigned long long mask = (unsigned long long)need - 1;
  for (long long e = 0; e < n2; e++) {
    short *k = hkey + e * KL; const unsigned short *ix = h->ix[1] + e * H; const unsigned char *nm = h->nm[1] + e * KC;
    for (int s = 0; s < KC; s++) k[s] = nm[s];
    int acc[2 * KC] = {0};
    for (int q = 0; q < H; q++) { const int *tb = TAB[h->ord[H + q]][ix[q]]; for (int t = 0; t < 2 * KC; t++) acc[t] += tb[t]; }
    for (int t = 0; t < 2 * KC; t++) k[KC + t] = (short)acc[t];
    unsigned long long b = hk(k) & mask;
    if (hstamp[b] != hgen) { hstamp[b] = hgen; hhead[b] = -1; }
    hnext[e] = hhead[b]; hhead[b] = (int)e;
  }
  long long n1 = h->n[0]; short nk[KL]; cell row[MAXN];
  for (long long e = 0; e < n1; e++) {
    const unsigned short *ix = h->ix[0] + e * H; const unsigned char *nm = h->nm[0] + e * KC;
    for (int s = 0; s < KC; s++) nk[s] = (short)(NT - nm[s]);
    int acc[2 * KC] = {0};
    for (int q = 0; q < H; q++) { const int *tb = TAB[h->ord[q]][ix[q]]; for (int t = 0; t < 2 * KC; t++) acc[t] += tb[t]; }
    for (int t = 0; t < 2 * KC; t++) nk[KC + t] = (short)(-acc[t]);
    unsigned long long b = hk(nk) & mask;
    if (hstamp[b] != hgen) continue;
    for (int f = hhead[b]; f >= 0; f = hnext[f]) {
      if (memcmp(hkey + (long long)f * KL, nk, sizeof(nk))) continue;
      const unsigned short *ix2 = h->ix[1] + (long long)f * H;
      for (int q = 0; q < H; q++) row[h->ord[q]] = opt[r][h->ord[q]][ix[q]];
      for (int q = 0; q < H; q++) row[h->ord[H + q]] = opt[r][h->ord[H + q]][ix2[q]];
      int ok = 1; for (int jj = 0; jj < N; jj++) if (!czero(&row[jj])) { ok = ciscanon(row[jj]); break; }
      if (ok) rl_push(out, row);
    }
  }
}

static int solve(long long *n0out) {
  build_options();
  nodes = 0; nsol = 0; aborted = 0; havesol = 0; memset(kills, 0, sizeof(kills));
  rlist R0[MAXN]; memset(R0, 0, sizeof(R0)); int best = -1;
  for (int r = 0; r < N; r++) { gen_rows(r, NULL, -1, 1, &R0[r]); if (R0[r].n == 0) { best = r; break; } if (best < 0 || R0[r].n < R0[best].n) best = r; }
  if (rowgauge && R0[best].n) {   /* symmetry reduction of the first row */
    long long k = 0; for (long long c = 0; c < R0[best].n; c++) if (row_min6(R0[best].v + c * N)) { if (k != c) memcpy(R0[best].v + k * N, R0[best].v + c * N, N * sizeof(cell)); k++; }
    R0[best].n = k;
  }
  *n0out = R0[best].n;
  if (rowgauge && N % 2 == 0) for (int r = 0; r < N; r++) if (r != best) build_halves(r);
  if (getenv("K3X_SELFTEST") && rowgauge && N % 2 == 0) {   /* fast path == slow path (after the column-norm prune) */
    long long tested = 0, bad = 0, tot = 0;
    for (long long c = 0; c < R0[best].n && c < atoll(getenv("K3X_SELFTEST")); c++) for (int r = 0; r < N; r++) if (r != best) {
      rlist A1 = {0}, A2 = {0}; const cell *v = R0[best].v + c * N;
      fast_rows(r, v, &A1); gen_rows(r, v, best, 0, &A2);
      long long k = 0;
      for (long long e = 0; e < A1.n; e++) { int ok = 1; for (int j = 0; j < N; j++) for (int s = 0; s < KC; s++) if (nrm(A1.v[e * N + j].u[s]) + nrm(v[j].u[s]) > NT) ok = 0; if (ok) { int found = 0; for (long long f = 0; f < A2.n && !found; f++) found = !memcmp(A1.v + e * N, A2.v + f * N, N * sizeof(cell)); if (!found) bad++; k++; } }
      if (k != A2.n) bad++;
      tested++; tot += A2.n; free(A1.v); free(A2.v);
    }
    fprintf(logf, "selftest: %lld (row0, row) pairs, %lld rows in slow lists, mismatches %lld\n", tested, tot, bad); fflush(logf);
  }
  int res;
  if (R0[best].n == 0) res = 0;
  else {
    int rem[MAXN], nr = 0; for (int r = 0; r < N; r++) if (r != best) rem[nr++] = r;
    /* order the other rows by their number of rows without constraint (cheap proxy): smallest first, so that empty lists stop early */
    long long sz[MAXN]; for (int r = 0; r < N; r++) sz[r] = R0[r].n;
    for (int a = 0; a < nr; a++) for (int b = a + 1; b < nr; b++) if (sz[rem[b]] < sz[rem[a]]) { int t = rem[a]; rem[a] = rem[b]; rem[b] = t; }
    for (int r = 0; r < N; r++) if (r != best) { free(R0[r].v); R0[r].v = NULL; R0[r].n = R0[r].cap = 0; }
    rlist *L = (rlist *)calloc(nr, sizeof(rlist));
    for (long long c = 0; c < R0[best].n && !aborted && nsol < maxsol; c++) {
      const cell *v = R0[best].v + c * N; int ok = 1;
      nodes++;
      /* rows that killed most often first (fail fast) */
      for (int a = 1; a < nr; a++) for (int b2 = a; b2 > 0 && kills[rem[b2]] > kills[rem[b2 - 1]]; b2--) { int t = rem[b2]; rem[b2] = rem[b2 - 1]; rem[b2 - 1] = t; }
      for (int t = 0; t < nr && ok; t++) {
        L[t].n = 0; if (rowgauge && N % 2 == 0) fast_rows(rem[t], v, &L[t]); else gen_rows(rem[t], v, best, 0, &L[t]);
        if (L[t].n == 0) { ok = 0; kills[rem[t]]++; break; }
        /* arc consistency among the lists generated so far: drop rows with no orthogonal partner in another list */
        int changed = 1;
        while (changed && ok) {
          changed = 0;
          for (int a = 0; a <= t && ok; a++) for (int b2 = 0; b2 <= t && ok; b2++) {
            if (a == b2) continue;
            long long k = 0;
            for (long long e = 0; e < L[a].n; e++) {
              const cell *w = L[a].v + e * N; int has = 0;
              for (long long f = 0; f < L[b2].n && !has; f++) has = orth(w, rem[a], L[b2].v + f * N, rem[b2]);
              if (has) { if (k != e) memcpy(L[a].v + k * N, w, N * sizeof(cell)); k++; }
            }
            if (k != L[a].n) { changed = 1; L[a].n = k; }
            if (k == 0) { ok = 0; kills[rem[t]]++; }
          }
        }
      }
      if (!ok) continue;
      memcpy(chosen[0], v, N * sizeof(cell)); chosen_row[0] = best;
      dfs(1, L, rem, nr);
    }
    for (int t = 0; t < nr; t++) free(L[t].v);
    free(L);
    res = nsol > 0 ? 1 : (aborted ? 2 : 0);
  }
  for (int r = 0; r < N; r++) free(R0[r].v);
  return res;
}

int main(int argc, char **argv) {
  if (argc < 9) { fprintf(stderr, "usage: k3x infile start stop n maxsol nodelimit donefile logfile\n"); return 1; }
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
  unsigned pc = (unsigned)GetPriorityClass(GetCurrentProcess()); unsigned long pid = (unsigned long)GetCurrentProcessId();
#else
  if (nice(19) == -1) {} unsigned pc = 0; unsigned long pid = (unsigned long)getpid();
#endif
  const char *inf = argv[1]; long long start = atoll(argv[2]), stop = atoll(argv[3]); NT = atoi(argv[4]);
  maxsol = atoll(argv[5]); nodelimit = atoll(argv[6]); const char *donef = argv[7], *logn = argv[8];
  long long ndone = 0, cap = 1 << 20; char *done = (char *)calloc(cap, 1);
  FILE *df = fopen(donef, "r");
  if (df) { long long k; char buf[4096]; while (fgets(buf, sizeof buf, df)) if (sscanf(buf, "%lld", &k) == 1 && k >= 0 && k < cap) { done[k] = 1; ndone++; } fclose(df); }
  logf = fopen(logn, "a");
  fprintf(logf, "priority class = 0x%x (pid %lu), n = %d, already done %lld\n", pc, pid, NT, ndone); fflush(logf);
  printf("priority class = 0x%x\n", pc); fflush(stdout);
  FILE *in = fopen(inf, "r"); if (!in) { fprintf(stderr, "no input\n"); return 1; }
  static char line[1 << 16]; long long lineno = -1;
  while (fgets(line, sizeof line, in)) {
    lineno++;
    if (lineno < start || lineno >= stop || (lineno < cap && done[lineno])) continue;
    char *p = strchr(line, '|'); if (!p) continue;
    char name[256]; int nl = (int)(p - line); if (nl > 255) nl = 255; memcpy(name, line, nl); name[nl] = 0; while (nl > 0 && name[nl - 1] == ' ') name[--nl] = 0;
    char *p2 = strchr(p + 1, '|'); if (p2) *p2 = 0;
    N = 1; for (char *q = p + 1; *q; q++) if (*q == '/') N++;
    if (N > MAXN) { fprintf(stderr, "too large\n"); continue; }
    H = N / 2;
    int vals[MAXN * MAXN * 3], nv = 0; char *s = p + 1;
    while (*s && nv < N * N * 3) { while (*s == ' ' || *s == '/' || *s == '\t') s++; if (*s == '\n' || *s == '\r' || !*s) break; vals[nv++] = (int)strtol(s, &s, 10); }
    if (nv != N * N * 3) { fprintf(stderr, "bad line %lld\n", lineno); continue; }
    rowgauge = 1;
    for (int t = 0; t < KC; t++) for (int i = 0; i < N; i++) for (int i2 = 0; i2 < N; i2++) { TG[t][i][i2][0] = i == i2 ? NT : 0; TG[t][i][i2][1] = 0; }
    if (p2) {   /* explicit targets: for s, i, i2: re im   (control only; then no row gauge) */
      char *q = p2 + 1; rowgauge = 0;
      for (int t = 0; t < KC; t++) for (int i = 0; i < N; i++) for (int i2 = 0; i2 < N; i2++) for (int c = 0; c < 2; c++) TG[t][i][i2][c] = (int)strtol(q, &q, 10);
    }
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int d = 0; d < 3; d++) B[i][j][d] = vals[i * N * 3 + j * 3 + d];
    clock_t t0 = clock(); long long n0;
    int res = solve(&n0);
    double sec = (double)(clock() - t0) / CLOCKS_PER_SEC;
    const char *rs = res == 0 ? "contradiction" : res == 1 ? "found" : "undecided";
    int chk = res == 1 ? check_solution() : -1;
    fprintf(logf, "%lld %s: %s nsol %lld nodes %lld firstrows %lld check %d %.2fs kills", lineno, name, rs, nsol, nodes, n0, chk, sec);
    for (int r = 0; r < N; r++) fprintf(logf, " %lld", kills[r]); fprintf(logf, "\n");
    if (res == 1) { fprintf(logf, "  U"); for (int i = 0; i < N; i++) { fprintf(logf, i ? " /" : ""); for (int j = 0; j < N; j++) fprintf(logf, " %d,%d;%d,%d;%d,%d", sol[i][j].u[0].a, sol[i][j].u[0].b, sol[i][j].u[1].a, sol[i][j].u[1].b, sol[i][j].u[2].a, sol[i][j].u[2].b); } fprintf(logf, "\n"); }
    fflush(logf);
    printf("%lld %s: %s nsol %lld nodes %lld first %lld %.2fs\n", lineno, name, rs, nsol, nodes, n0, sec); fflush(stdout);
    FILE *dw = fopen(donef, "a"); fprintf(dw, "%lld %s %s nsol %lld nodes %lld %.2fs\n", lineno, name, rs, nsol, nodes, sec); fclose(dw);
  }
  fclose(in); fclose(logf);
  return 0;
}

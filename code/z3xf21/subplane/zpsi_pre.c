// zpsi: plane of order n = N-1 with Z_N semiregular off an antiflag (P0, L0) and an element psi of order 3
// normalising Z_N, acting on Z_N as x -> m x (m of order 3 mod N), normalised so that psi fixes the P0-line m_0.
// (n = 20: the group Z3 x F21 of order 63, m = 4.  LOG.md section 3.)
// Array: rows i = point orbits, labels j = line orbits (base line through X = (0,inf)), phi_i(x) = j <=> x in D_ij.
// psi: D_{pi(i), sigma(j)} = m D_ij, i.e. phi_{pi(i)}(m x) = sigma(phi_i(x)).
// pi, sigma: f fixed points (0..f-1), then 3-cycles (f+3t, f+3t+1, f+3t+2).
// Conditions: (P) phi_.(x) distinct; (S) for all rows i, k and e != 0 exactly one x with phi_i(x) = phi_k(x - e);
// (C) digrams (phi_i(x), phi_i(x-e)) distinct for each e (pruning only).
// Extra (n = 20, f = 1): {7, 14} subset of D_00 (the Fano subplane of psi); passed as option FANO=1.
// Symmetry (only when f = 1): row 0 has canonical labels (block orbits numbered by least element) and is
// minimal under multipliers; in each row triple the rep row has the least phi(1); triples sorted by it.
// Usage: zpsi N m f [nodelimit]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 32
static int N, R, Mm, M2, F;
static int pi_[MAXN], sg[MAXN], sginv[MAXN];
static int phi[MAXN][MAXN];
static int blk[MAXN][MAXN][MAXN], bsz[MAXN][MAXN];
static unsigned colmask[MAXN], rp[MAXN][MAXN], dig[MAXN][MAXN], ban[MAXN][MAXN];
static int nas[MAXN];
static long long nodes, sols, nodelimit, stagecnt[MAXN], dhist[MAXN*4], reqb, cellb, why[8];
static int zcol = 0, freemode = 0;
static int splitk = -1, splitK = 1, splitD = 0, s1depth = 0; static long long splitcnt = 0;  // SPLIT=k/K/D (LOG.md section 6)
static void search1(int stage);
static int knuth = 0, lookahead = 0, selfbr = 0, vsym = 0; static long long vpruned; static long long laprune; static double kweight, kest;
static int stop_, sym = 1, fano = 0, only0 = 0, only1 = 0, task_lo = -1, task_hi = -1; static long long row0idx = 0;
static unsigned FULL;
typedef struct { unsigned *p; unsigned v; } TU;
typedef struct { int *p; int v; } TI;
static TU tu[1 << 21]; static int ntu;
static TI ti[1 << 21]; static int nti;
static inline void setu(unsigned *p, unsigned v) { tu[ntu].p = p; tu[ntu].v = *p; ntu++; *p = v; }
static inline void seti(int *p, int v) { ti[nti].p = p; ti[nti].v = *p; nti++; *p = v; }
static inline void undo(int mu, int mi) {
  while (ntu > mu) { ntu--; *tu[ntu].p = tu[ntu].v; }
  while (nti > mi) { nti--; *ti[nti].p = ti[nti].v; }
}
static inline int md(int a) { a %= N; return a < 0 ? a + N : a; }

static int assign1(int i, int x, int j) {
  int cur = phi[i][x];
  if (cur >= 0) return cur == j;
  if (colmask[x] >> j & 1) return 0;
  if (ban[i][x] >> j & 1) return 0;
  for (int k = 0; k < R; k++) {
    if (k == i || bsz[k][j] == 0) continue;
    unsigned a = rp[i][k], b = rp[k][i];
    for (int t = 0; t < bsz[k][j]; t++) {
      int e = md(x - blk[k][j][t]);
      if (a >> e & 1) return 0;
      a |= 1u << e; b |= 1u << md(-e);
    }
    setu(&rp[i][k], a); setu(&rp[k][i], b);
  }
  unsigned ms = rp[i][i];
  for (int y = 1; y < N; y++) {
    int l = phi[i][y];
    if (l < 0) continue;
    int e = md(x - y), f = md(y - x);
    if (dig[e][j] >> l & 1) return 0;
    setu(&dig[e][j], dig[e][j] | 1u << l);
    setu(&dig[f][l], dig[f][l] | 1u << j);
    if (l == j) {
      if ((ms >> e & 1) || (ms >> f & 1)) return 0;
      ms |= (1u << e) | (1u << f);
    }
  }
  if (ms != rp[i][i]) setu(&rp[i][i], ms);
  setu(&colmask[x], colmask[x] | 1u << j);
  seti(&phi[i][x], j);
  seti(&blk[i][j][bsz[i][j]], x);
  seti(&bsz[i][j], bsz[i][j] + 1);
  seti(&nas[i], nas[i] + 1);
  return 1;
}
// assign the psi-orbit of cell (i, x) with value j at (i, x)
static int assign_orbit(int i, int x, int j) {
  for (int s = 0; s < 3; s++) {
    if (!assign1(i, x, j)) return 0;
    i = pi_[i]; x = md(Mm * x); j = sg[j];
  }
  return 1;
}

static unsigned forb[3][MAXN];
static int stage_rows[3], nst;
static void compute_forb(void) {
  for (int s = 0; s < nst; s++) {
    int i = stage_rows[s];
    for (int j = 0; j < R; j++) {
      unsigned f = 0;
      for (int k = 0; k < R; k++) {
        if (k == i) continue;
        unsigned m = rp[i][k];
        if (!m) continue;
        for (int t = 0; t < bsz[k][j]; t++) {
          int y = blk[k][j][t];
          f |= ((m << y) | (m >> (N - y))) & FULL;
        }
      }
      forb[s][j] = f;
    }
  }
}
static unsigned dom1(int s, int x) {  // cell (stage_rows[s], x)
  int i = stage_rows[s];
  if (phi[i][x] >= 0) return 1u << phi[i][x];
  unsigned d = ((1u << R) - 1) & ~colmask[x] & ~ban[i][x];
  for (unsigned q = d; q; q &= q - 1) { int j = __builtin_ctz(q); if (forb[s][j] >> x & 1) d &= ~(1u << j); }
  for (int y = 1; y < N && d; y++) {
    int l = phi[i][y];
    if (l < 0) continue;
    int e = md(x - y), f = md(y - x);
    for (unsigned q = d; q; q &= q - 1) {
      int j = __builtin_ctz(q);
      if (dig[e][j] >> l & 1) { d &= ~(1u << j); continue; }
      if (j == l && ((rp[i][i] >> e & 1) || (rp[i][i] >> f & 1))) d &= ~(1u << j);
    }
  }
  return d;
}
static int sidx(int i) { for (int s = 0; s < nst; s++) if (stage_rows[s] == i) return s; return -1; }
static unsigned sgmask(unsigned d, int pw) {  // labels j such that sigma^pw(j) in d
  unsigned r = 0;
  for (int j = 0; j < R; j++) { int t = j; for (int q = 0; q < pw; q++) t = sg[t]; if (d >> t & 1) r |= 1u << j; }
  return r;
}
static unsigned orbit_dom(unsigned celld[3][MAXN], int i, int x) {  // labels for cell (i, x) consistent with its orbit
  unsigned d = celld[sidx(i)][x];
  int i2 = pi_[i], x2 = md(Mm * x), i3 = pi_[i2], x3 = md(Mm * x2);
  d &= sgmask(celld[sidx(i2)][x2], 1);
  d &= sgmask(celld[sidx(i3)][x3], 2);
  if (i2 == i && x2 == x) { unsigned fx = 0; for (int j = 0; j < R; j++) if (sg[j] == j) fx |= 1u << j; d &= fx; }
  return d;
}

static int is_rep_ok(void);
static void search(int stage);
static int nstages, stage_list[MAXN][3], stage_n[MAXN];
static int stage_done(int stage) {
  for (int s = 0; s < stage_n[stage]; s++) {
    int i = stage_list[stage][s];
    if (rp[i][i] != (FULL & ~1u)) return 0;
    for (int k = 0; k < R; k++) if (k != i && nas[k] == N - 1 && rp[i][k] != (FULL & ~1u)) return 0;
  }
  return 1;
}
static int canon_row0(void);
static int triple_order_ok(int stage) {
  if (!sym || stage == 0) return 1;
  if (vsym) return 1;
  int r = stage_list[stage][0];
  int a = phi[r][1], b = phi[pi_[r]][1], c = phi[pi_[pi_[r]]][1];
  if (!(a < b && a < c)) return 0;
  if (stage >= 2) { int rp0 = stage_list[stage - 1][0]; if (phi[rp0][1] > a) return 0; }
  return 1;
}
static void out_solution(void) {
  sols++;
  printf("SOL");
  for (int i = 0; i < R; i++) { printf(" |"); for (int x = 1; x < N; x++) printf(" %d", phi[i][x]); }
  printf("\n"); fflush(stdout);
}
typedef struct { int best, bi, bx; unsigned bd; int bk, be, brow, bopt, wopt, wi, wi2, we; } BR;
static int evaluate(unsigned celld[3][MAXN], BR *B) {
  compute_forb();
  for (int s = 0; s < nst; s++) for (int x = 1; x < N; x++) {
    celld[s][x] = dom1(s, x);
    if (!celld[s][x]) { why[0]++; return 0; }
  }
  // orbit domains via cells of stage row 0 (rep): every orbit meets the rep row (triples) or is inside it (fixed row)
  int best = 99, bi = -1, bx = -1; unsigned bd = 0;
  for (int s = 0; s < nst; s++) {
    int i = stage_rows[s];
    for (int x = 1; x < N; x++) {
      if (phi[i][x] >= 0) continue;
      unsigned d = orbit_dom(celld, i, x);
      int c = __builtin_popcount(d);
      if (c == 0) { why[1]++; return 0; }
      if (c < best) { best = c; bi = i; bx = x; bd = d; }
    }
  }
  // requirements: stage row i vs complete row k
  int bk = -1, be = -1, brow = -1, bopt = 99;
  int wopt = 99, wi = -1, wi2 = -1, we = -1;
  for (int s = 0; s < nst; s++) {
    int i = stage_rows[s];
    for (int k = 0; k < R; k++) {
      if (k == i || nas[k] < N - 1) continue;
      unsigned miss = FULL & ~1u & ~rp[i][k];
      int need = __builtin_popcount(miss), lo = 0, hi = 0;
      for (int x = 1; x < N; x++) {
        if (phi[i][x] >= 0) continue;
        int mn = 99, mx = 0;
        for (unsigned q = celld[s][x]; q; q &= q - 1) { int z = bsz[k][__builtin_ctz(q)]; if (z < mn) mn = z; if (z > mx) mx = z; }
        lo += mn; hi += mx;
      }
      if (lo > need || hi < need) { why[2]++; return 0; }
      for (unsigned q = miss; q; q &= q - 1) {
        int e = __builtin_ctz(q), cnt = 0;
        for (int x = 1; x < N; x++) {
          if (phi[i][x] >= 0 || x == e) continue;
          int j = phi[k][md(x - e)];
          if (celld[s][x] >> j & 1) cnt++;
        }
        if (cnt == 0) { why[3]++; return 0; }
        if (cnt < bopt) { bopt = cnt; bk = k; be = e; brow = i; }
      }
    }
    // pairs inside the stage (prune): rows i < i2 both in the stage
    for (int s2 = s + 1; s2 < nst; s2++) {
      int i2 = stage_rows[s2];
      unsigned miss2 = FULL & ~1u & ~rp[i][i2];
      for (unsigned q = miss2; q; q &= q - 1) {
        int e = __builtin_ctz(q), cnt = 0;   // need x in row i, y = x - e in row i2 with phi_i(x) = phi_i2(y)
        for (int x = 1; x < N; x++) {
          int y = md(x - e); if (y == 0) continue;
          int a = phi[i][x], b = phi[i2][y];
          if (a >= 0 && b >= 0) continue;
          if (a >= 0) { if (celld[s2][y] >> a & 1) cnt++; }
          else if (b >= 0) { if (celld[s][x] >> b & 1) cnt++; }
          else if (celld[s][x] & celld[s2][y]) cnt += __builtin_popcount(celld[s][x] & celld[s2][y]);
        }
        if (cnt == 0) { why[4]++; return 0; }
        if (cnt < wopt) { wopt = cnt; wi = i; wi2 = i2; we = e; }
      }
    }
    // self requirement (prune)
    unsigned miss = FULL & ~1u & ~rp[i][i];
    for (unsigned q = miss; q; q &= q - 1) {
      int e = __builtin_ctz(q);
      if (e > N - e) continue;
      int cnt = 0;
      for (int x = 1; x < N; x++) {
        int y = md(x - e); if (y == 0) continue;
        int a = phi[i][x], b = phi[i][y];
        if (a >= 0 && b >= 0) continue;
        if (a >= 0) { if (celld[s][y] >> a & 1) cnt++; }
        else if (b >= 0) { if (celld[s][x] >> b & 1) cnt++; }
        else cnt += __builtin_popcount(celld[s][x] & celld[s][y]);
      }
      if (cnt == 0) { why[5]++; return 0; }
      if (selfbr && cnt < wopt) { wopt = cnt; wi = i; wi2 = i; we = e; }
    }
  }
  B->best = best; B->bi = bi; B->bx = bx; B->bd = bd; B->bk = bk; B->be = be; B->brow = brow; B->bopt = bopt;
  B->wopt = wopt; B->wi = wi; B->wi2 = wi2; B->we = we;
  return 1;
}
static void search(int stage) {
  if (stop_) return;
  nodes++;
  if (nodelimit && nodes > nodelimit) { stop_ = 1; return; }
  if ((nodes & ((1LL << 26) - 1)) == 0) { fprintf(stderr, "progress nodes %lld stages:", nodes); for (int t = 0; t < nstages; t++) fprintf(stderr, " %lld", stagecnt[t]); fprintf(stderr, "\n"); fflush(stderr); }
  nst = stage_n[stage];
  for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage][s];
  if (freemode && stage == 1) {  // free triple: each sigma-orbit of labels with |D_0j| = 1 occurs exactly 4 times in the rep row
    int r = stage_list[1][0], cnt[MAXN] = {0}, un = 0, need = 0;
    for (int x = 1; x < N; x++) { int j = phi[r][x]; if (j < 0) un++; else cnt[j < F ? j : F + (j - F) / 3 * 3]++; }
    for (int a = F; a < R; a += 3) if (bsz[0][a] == 1) { if (cnt[a] > 4) return; need += 4 - cnt[a]; }
    if (need > un) return;
  }
  int complete = 1;
  for (int s = 0; s < nst; s++) if (nas[stage_rows[s]] < N - 1) complete = 0;
  if (complete) {
    if (!stage_done(stage)) { why[6]++; return; }
    if (stage == 0 && sym && !canon_row0()) return;
    if (!triple_order_ok(stage)) return;
    stagecnt[stage]++;
    if (stage == 0) {
      long long id = row0idx++;
      if (only0) { printf("ROW0 %lld", id); for (int x = 1; x < N; x++) printf(" %d", phi[0][x]); printf("\n"); return; }
      if (task_lo >= 0 && (id < task_lo || id > task_hi)) return;
      if (only1) { printf("ROW0 %lld", id); for (int x = 1; x < N; x++) printf(" %d", phi[0][x]); printf("\n"); }
      long long n0 = nodes, s0 = sols; clock_t c0 = clock();
      if (knuth) {
        double tot = 0; int P = knuth;
        for (int pr = 0; pr < P; pr++) { kweight = 1; kest = 1; search1(stage + 1); tot += kest; }
        printf("knuth task %lld estimate %.3g nodes (stage 1 only=%d) probes %d\n", id, tot / P, only1, P); fflush(stdout);
        nst = stage_n[stage]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage][s];
        return;
      }
      search1(stage + 1);
      printf("task %lld nodes %lld sols %lld %.1fs\n", id, nodes - n0, sols - s0, (double)(clock() - c0) / CLOCKS_PER_SEC); fflush(stdout);
      nst = stage_n[stage]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage][s];
      return;
    }
    if (only1 && stage == 1) {
      int r = stage_list[1][0];
      printf("CAND"); for (int x = 1; x < N; x++) printf(" %d", phi[r][x]); printf("\n"); fflush(stdout);
      return;
    }
    if (stage + 1 == nstages) { out_solution(); return; }
    search(stage + 1);
    nst = stage_n[stage];
    for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage][s];
    return;
  }
  unsigned celld[3][MAXN];
  if (splitk >= 0 && stage == 1 && s1depth == splitD) { long long c = splitcnt++; if (c % splitK != splitk) return; }
  if (stage == 1) dhist[nas[stage_rows[0]]]++;
  BR B;
  int mu = ntu, mi = nti;
  if (!evaluate(celld, &B)) return;
  // singleton lookahead
  if (lookahead && stage >= 1) {
    int unas = 0; for (int x = 1; x < N; x++) if (phi[stage_rows[0]][x] < 0) unas++;
    if (unas <= lookahead) {
      int changed = 0;
      int r0 = stage_rows[0];
      for (int x = 1; x < N; x++) {
        if (phi[r0][x] >= 0) continue;
        if (nst == 1) { int y = x, mn = x; for (int t = 0; t < 2; t++) { y = md(Mm * y); if (y < mn) mn = y; } if (mn != x) continue; }
        unsigned d = orbit_dom(celld, r0, x);
        for (unsigned q = d; q; q &= q - 1) {
          int j = __builtin_ctz(q);
          int m2u = ntu, m2i = nti; unsigned cd2[3][MAXN]; BR B2;
          int ok = assign_orbit(r0, x, j) && evaluate(cd2, &B2);
          undo(m2u, m2i);
          if (!ok) { int ii = r0, xx = x, jj = j; for (int t = 0; t < 3; t++) { setu(&ban[ii][xx], ban[ii][xx] | 1u << jj); ii = pi_[ii]; xx = md(Mm * xx); jj = sg[jj]; } changed = 1; laprune++; }
        }
      }
      if (changed && !evaluate(celld, &B)) { undo(mu, mi); return; }
    }
  }
  int best = B.best, bi = B.bi, bx = B.bx; unsigned bd = B.bd;
  int bk = B.bk, be = B.be, brow = B.brow, bopt = B.bopt, wopt = B.wopt, wi = B.wi, wi2 = B.wi2, we = B.we;
  // collect options: (i, x, j, i2, y)  (i2 < 0: single orbit)
  int oi[400], ox[400], oj[400], oi2[400], oy[400], no = 0, kind;
  if (wopt < bopt && wopt < best) {
    kind = 2;
    int i = wi, i2 = wi2, e = we, s1 = sidx(wi), s2 = sidx(wi2);
    for (int x = 1; x < N; x++) {
      int y = md(x - e); if (y == 0) continue;
      int a = phi[i][x], b = phi[i2][y];
      if (a >= 0 && b >= 0) continue;
      unsigned opts = a >= 0 ? (celld[s2][y] & (1u << a)) : b >= 0 ? (celld[s1][x] & (1u << b)) : (celld[s1][x] & celld[s2][y]);
      for (unsigned q = opts; q; q &= q - 1) { oi[no] = i; ox[no] = x; oj[no] = __builtin_ctz(q); oi2[no] = i2; oy[no] = y; no++; }
    }
  } else if (bopt < best) {
    kind = 1; reqb++;
    int i = brow, k = bk, e = be;
    for (int x = 1; x < N; x++) {
      if (phi[i][x] >= 0 || x == e) continue;
      int j = phi[k][md(x - e)];
      if (!(celld[sidx(i)][x] >> j & 1)) continue;
      oi[no] = i; ox[no] = x; oj[no] = j; oi2[no] = -1; no++;
    }
  } else {
    kind = 0; cellb++;
    for (unsigned q = bd; q; q &= q - 1) { oi[no] = bi; ox[no] = bx; oj[no] = __builtin_ctz(q); oi2[no] = -1; no++; }
  }
  if (vsym && stage >= 1 && no > 0) {
    // interchangeable labels: triples unused by row 0 and by every assigned cell of rows >= 1 (LOG.md section 6)
    unsigned usedl = 0;
    for (int i = 1; i < R; i++) for (int x = 1; x < N; x++) if (phi[i][x] >= 0) usedl |= 1u << phi[i][x];
    unsigned unop = 0; int canon = -1;
    for (int a = F; a < R; a += 3) {
      unsigned tm = 7u << a;
      int inrow0 = bsz[0][a] || bsz[0][a + 1] || bsz[0][a + 2];
      if (!inrow0 && !(usedl & tm)) { unop |= tm; if (canon < 0) canon = a; }
    }
    if (unop) {
      int w = 0;
      for (int t = 0; t < no; t++) {
        if ((unop >> oj[t] & 1) && oj[t] != canon) { vpruned++; continue; }
        oi[w] = oi[t]; ox[w] = ox[t]; oj[w] = oj[t]; oi2[w] = oi2[t]; oy[w] = oy[t]; w++;
      }
      no = w;
    }
  }
  if (knuth && stage >= 1) {
    if (no == 0) return;
    int t = rand() % no;
    kweight *= no; kest += kweight;
    if (assign_orbit(oi[t], ox[t], oj[t]) && (oi2[t] < 0 || assign_orbit(oi2[t], oy[t], oj[t]))) search(stage);
    undo(mu, mi);
    return;
  }
  for (int t = 0; t < no; t++) {
    int m2u = ntu, m2i = nti;
    if (stage == 1) s1depth++;
    if (assign_orbit(oi[t], ox[t], oj[t]) && (oi2[t] < 0 || assign_orbit(oi2[t], oy[t], oj[t]))) search(stage);
    if (stage == 1) s1depth--;
    undo(m2u, m2i);
    nst = stage_n[stage]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage][s];
    if (kind == 1) { int ii = oi[t], xx = ox[t], jj = oj[t]; for (int q = 0; q < 3; q++) { setu(&ban[ii][xx], ban[ii][xx] | 1u << jj); ii = pi_[ii]; xx = md(Mm * xx); jj = sg[jj]; } }
    if (stop_) break;
  }
  undo(mu, mi);
}

// canonical labelling of row 0 (f = 1): label 0 = sigma-fixed block; block orbits by least element get triples 1,4,7..
// rep block = block containing the least element gets label 1+3t, m*B gets sigma(.), m^2*B gets sigma^2(.).
// row 0 must equal its canonical labelling, and the canonical sequence must be minimal over multipliers.
static int canon_seq(const int *lab, int a, int *out) {  // partition x -> lab[a^{-1} x]; returns 0 if invalid
  int ainv = 1; while ((ainv * a) % N != 1) ainv++;
  int img[MAXN]; for (int x = 1; x < N; x++) img[x] = lab[(ainv * x) % N];
  int map[MAXN]; for (int j = 0; j < MAXN; j++) map[j] = -1;
  // fixed block: the block containing a fixed element of x -> m x? use: block B with m B = B
  int nt = 0;
  for (int x = 1; x < N; x++) {
    int L = img[x];
    if (map[L] >= 0) continue;
    int y = md(Mm * x), L2 = img[y];
    if (L2 == L) { map[L] = 0; continue; }       // invariant block -> label 0
    int y2 = md(Mm * y), L3 = img[y2];
    if (map[L2] >= 0 || map[L3] >= 0) return 0;
    int base = F + 3 * nt; nt++;
    map[L] = base; map[L2] = sg[base]; map[L3] = sg[sg[base]];
  }
  for (int x = 1; x < N; x++) out[x] = map[img[x]];
  return 1;
}
static int canon_row0(void) {
  int lab[MAXN]; for (int x = 1; x < N; x++) lab[x] = phi[0][x];
  int c1[MAXN];
  if (!canon_seq(lab, 1, c1)) return 0;
  for (int x = 1; x < N; x++) if (c1[x] != lab[x]) return 0;
  for (int a = 2; a < N; a++) {
    int g = a, b = N; while (b) { int t = g % b; g = b; b = t; } if (g != 1) continue;
    int c[MAXN]; if (!canon_seq(lab, a, c)) continue;
    for (int x = 1; x < N; x++) if (c[x] != c1[x]) { if (c[x] < c1[x]) return 0; break; }
  }
  return 1;
}

// ZCOL (LOG.md section 6): label 0 of column 1 lies in a triple (1 not in D_00); rotate that triple to stage 1 and
// its row with label 0 at x = 1 to the rep row.  Valid with VSYM (triple order / rep normalization are off).
static void search1(int stage) {
  if (getenv("PRE")) {  // fable_t28: preassign the rep row of the stage-1 triple: value t at x means label phi[0][t]
    FILE *f = fopen(getenv("PRE"), "r"); int mu = ntu, mi = nti, ok = 1, r = stage_list[stage][0];
    for (int x = 1; x < N && ok; x++) { int t; if (fscanf(f, "%d", &t) != 1) { ok = 0; break; } if (!assign_orbit(r, x, phi[0][t])) ok = 0; }
    fclose(f);
    printf("PRE ok=%d row0:", ok); for (int x = 1; x < N; x++) printf(" %d", phi[0][x]); printf("\n"); fflush(stdout);
    if (ok) search(stage);
    undo(mu, mi);
    nst = stage_n[stage - 1]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage - 1][s];
    return;
  }
  if (!zcol) { search(stage); return; }
  if (getenv("FREE") && bsz[0][0] == 5) {
    // |D_00| = 5: O_0 is a subplane of order 4, Bruck extremal case n = m^2 + m (LOG.md section 7). Exactly one triple has
    // D_i0 empty (free points); its rows use only labels j with |D_0j| = 1.  Put it at stage 1.
    unsigned bad = 0; for (int j = 0; j < R; j++) if (bsz[0][j] != 1) bad |= 1u << j;
    int mu = ntu, mi = nti;
    for (int s = 0; s < stage_n[stage]; s++) { int i = stage_list[stage][s]; for (int x = 1; x < N; x++) setu(&ban[i][x], ban[i][x] | bad); }
    freemode = 1; search(stage); freemode = 0;
    undo(mu, mi);
    nst = stage_n[stage - 1]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage - 1][s];
    return;
  }
  int zx = getenv("ZX") ? atoi(getenv("ZX")) : 1, zl = getenv("ZL") ? atoi(getenv("ZL")) : 0;
  if (phi[0][zx] == zl) { search(stage); return; }
  int mu = ntu, mi = nti;
  if (getenv("COV") && bsz[0][0] == 5 && zl == 0) {
    // |D_00| = 5 (LOG.md section 7): a point outside the subplane O_0 lies on at most one line of label 0, so |D_i0| <= 1.
    int i = stage_list[stage][0], xx = zx;
    for (int t = 0; t < 3; t++) { for (int x = 1; x < N; x++) if (x != xx) setu(&ban[i][x], ban[i][x] | 1u); i = pi_[i]; xx = md(Mm * xx); }
  }
  if (assign_orbit(stage_list[stage][0], zx, zl)) search(stage);
  undo(mu, mi);
  nst = stage_n[stage - 1]; for (int s = 0; s < nst; s++) stage_rows[s] = stage_list[stage - 1][s];
}
int main(int argc, char **argv) {
  if (argc < 4) { fprintf(stderr, "usage: zpsi N m f [nodelimit]\n"); return 1; }
  N = atoi(argv[1]); Mm = atoi(argv[2]); F = atoi(argv[3]); nodelimit = argc > 4 ? atoll(argv[4]) : 0;
  if (getenv("NOSYM")) sym = 0;
  if (getenv("FANO")) fano = 1;
  if (getenv("ONLY0")) only0 = 1;
  if (getenv("ONLY1")) only1 = 1;
  if (getenv("SELFBR")) selfbr = 1;
  if (getenv("VSYM")) vsym = 1;
  if (getenv("ZCOL")) zcol = 1;
  if (getenv("SPLIT")) { if (sscanf(getenv("SPLIT"), "%d/%d/%d", &splitk, &splitK, &splitD) != 3) return 1; }
  if (zcol && !vsym) { fprintf(stderr, "ZCOL needs VSYM\n"); return 1; }
  if (getenv("LA")) lookahead = atoi(getenv("LA"));
  if (getenv("KNUTH")) { knuth = atoi(getenv("KNUTH")); srand(12345); }
  if (getenv("TASKS")) sscanf(getenv("TASKS"), "%d:%d", &task_lo, &task_hi);
  R = N - 2; FULL = (1u << N) - 1; M2 = (Mm * Mm) % N;
  if ((M2 * Mm) % N != 1 || Mm == 1) { printf("m must have order 3 mod N\n"); return 1; }
  if ((R - F) % 3) { printf("R - f must be divisible by 3\n"); return 1; }
  if (F != 1) sym = 0;
  for (int i = 0; i < F; i++) pi_[i] = i;
  for (int t = 0; F + 3 * t < R; t++) { int a = F + 3 * t; pi_[a] = a + 1; pi_[a + 1] = a + 2; pi_[a + 2] = a; }
  for (int j = 0; j < R; j++) sg[j] = pi_[j];
  memset(phi, -1, sizeof phi);
  // stages: fixed rows one each, then triples
  nstages = 0;
  for (int i = 0; i < F; i++) { stage_list[nstages][0] = i; stage_n[nstages++] = 1; }
  for (int a = F; a < R; a += 3) { stage_list[nstages][0] = a; stage_list[nstages][1] = a + 1; stage_list[nstages][2] = a + 2; stage_n[nstages++] = 3; }
  int ok = 1;
  if (fano) {  // {7,14} in D_00 for N = 21 (cells (0,x) with m x = x get label 0)
    for (int x = 1; x < N; x++) if (md(Mm * x) == x) ok &= assign_orbit(0, x, 0);
  }
  clock_t t0 = clock();
  if (ok) search(0);
  printf("done N=%d m=%d f=%d sym=%d fano=%d nodes=%lld sols=%lld%s %.1fs stages:", N, Mm, F, sym, fano, nodes, sols, stop_ ? " LIMIT" : "",
         (double)(clock() - t0) / CLOCKS_PER_SEC);
  for (int s = 0; s < nstages; s++) printf(" %lld", stagecnt[s]);
  printf("\n");
  if (getenv("HIST")) { printf("reqb %lld cellb %lld why %lld %lld %lld %lld %lld %lld %lld\nhist:", reqb, cellb, why[0], why[1], why[2], why[3], why[4], why[5], why[6]); for (int t = 0; t <= N; t++) printf(" %lld", dhist[t]); printf("\n"); }
  return 0;
}

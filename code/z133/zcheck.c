/* zcheck.c -- independent re-implementation (not derived from zsearch.c).
 * Search for phi[i][j][d] in Z_N (i,j < B, d < T), hole at (i,i,0), such that
 * W[(i,t)][(j,s)] = phi[i][j][s-t] is a BGW(n+1,n,n-1) over Z_N, N=n-1, B*T=n+1:
 * for distinct rows r1,r2 the N differences over columns defined in both are all distinct.
 * Method: DFS, dynamic MRV cell choice with forward checking on per-row-pair
 * difference bitmasks.  Normalisation: phi[0][j][0]=0 (j>=1), phi[0][0][1]=0 (T>=2)
 * or phi[1][2][0]=0 (T=1), phi[i][0][0]=0 (i>=1); first remaining free cell restricted
 * to {0} U {proper divisors of N} (unit-multiple symmetry).
 * usage: zcheck N B T [maxsol]   (maxsol=0: count all)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXC 1024
#define MAXP 1024
#define MAXI 64

static int N, B, T, NC;
static unsigned FULL;
static int val[MAXC];          /* -1 = unassigned, -2 = hole */
static int ninc[MAXC];
static int incp[MAXC][MAXI], inco[MAXC][MAXI], incs[MAXC][MAXI];
static unsigned mask[MAXP], nmask[MAXP];
static long long nodes = 0, nsol = 0, maxsol = 0;
static int starcell = -1;
static FILE *solf;

static int cell(int i, int j, int d) { return (i * B + j) * T + ((d % T) + T) % T; }
static unsigned rot(unsigned m, int o) { o %= N; if (!o) return m; return ((m << o) | (m >> (N - o))) & FULL; }

static unsigned domain(int c) {
    unsigned forb = 0;
    for (int e = 0; e < ninc[c]; e++) {
        int o = inco[c][e];
        if (val[o] < 0) continue;
        int p = incp[c][e];
        if (incs[c][e] > 0) forb |= rot(mask[p], val[o]);   /* v - o in M */
        else forb |= rot(nmask[p], val[o]);                 /* o - v in M  <=> v in o + (-M) */
    }
    return FULL & ~forb;
}

/* assign; returns number of diffs pushed in stk, or -1 on conflict (already undone) */
static int stkp[MAXC * MAXI], stkd[MAXC * MAXI], sp = 0;
static int assign(int c, int v) {
    int base = sp;
    val[c] = v;
    for (int e = 0; e < ninc[c]; e++) {
        int o = inco[c][e];
        if (val[o] < 0) continue;
        int p = incp[c][e];
        int d = incs[c][e] > 0 ? v - val[o] : val[o] - v;
        d = ((d % N) + N) % N;
        if (mask[p] >> d & 1) {
            while (sp > base) { sp--; mask[stkp[sp]] &= ~(1u << stkd[sp]); nmask[stkp[sp]] &= ~(1u << ((N - stkd[sp]) % N)); }
            val[c] = -1;
            return -1;
        }
        mask[p] |= 1u << d; nmask[p] |= 1u << ((N - d) % N);
        stkp[sp] = p; stkd[sp] = d; sp++;
    }
    return sp - base;
}
static void unassign(int c, int k) {
    while (k--) { sp--; mask[stkp[sp]] &= ~(1u << stkd[sp]); nmask[stkp[sp]] &= ~(1u << ((N - stkd[sp]) % N)); }
    val[c] = -1;
}

static void print_sol(FILE *f) {
    fprintf(f, "SOL");
    for (int c = 0; c < NC; c++) fprintf(f, " %d", val[c]);
    fprintf(f, "\n"); fflush(f);
}

static int done = 0;
static time_t t0;
static double frac_done = 0.0;
static void dfs_w(double w);
static void dfs(void) { dfs_w(1.0); }
static void dfs_w(double w) {
    if (done) return;
    nodes++;
    if ((nodes & ((1LL << 26) - 1)) == 0) {
        fprintf(stderr, "nodes=%lld sol=%lld t=%lds done~%.6f%%\n", nodes, nsol, (long)(time(NULL) - t0), 100.0 * frac_done);
    }
    int best = -1, bc = 99; unsigned bd = 0;
    for (int c = 0; c < NC; c++) {
        if (val[c] != -1) continue;
        unsigned d = domain(c);
        if (c == starcell) {
            unsigned r = 1u; /* 0 */
            for (int x = 1; x < N; x++) if (N % x == 0) r |= 1u << x;
            d &= r;
        }
        int k = __builtin_popcount(d);
        if (k == 0) { frac_done += w; return; }
        if (k < bc) { bc = k; best = c; bd = d; }
    }
    if (best < 0) {
        nsol++; frac_done += w;
        print_sol(solf);
        if (maxsol && nsol >= maxsol) done = 1;
        return;
    }
    for (int v = 0; v < N && !done; v++) {
        if (!(bd >> v & 1)) continue;
        int k = assign(best, v);
        if (k < 0) { frac_done += w / bc; continue; }
        dfs_w(w / bc);
        unassign(best, k);
    }
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: zcheck N B T [maxsol] [solfile]\n"); return 1; }
    N = atoi(argv[1]); B = atoi(argv[2]); T = atoi(argv[3]);
    if (argc > 4) maxsol = atoll(argv[4]);
    solf = argc > 5 ? fopen(argv[5], "w") : stdout;
    if (N > 31 || B * B * T > MAXC) { fprintf(stderr, "too big\n"); return 1; }
    FULL = (N == 32) ? 0xffffffffu : ((1u << N) - 1);
    NC = B * B * T;
    for (int c = 0; c < NC; c++) val[c] = -1;
    for (int i = 0; i < B; i++) val[cell(i, i, 0)] = -2;
    /* row pairs (i,0) vs (k,u), (k,u) != (i,0) */
    int np = 0;
    for (int i = 0; i < B; i++) for (int k = 0; k < B; k++) for (int u = 0; u < T; u++) {
        if (i == k && u == 0) continue;
        int p = np++;
        int cnt = 0;
        for (int j = 0; j < B; j++) for (int s = 0; s < T; s++) {
            if (j == i && s == 0) continue;
            if (j == k && s == u) continue;
            int a = cell(i, j, s), b = cell(k, j, s - u);
            if (val[a] == -2 || val[b] == -2 || a == b) { fprintf(stderr, "bug\n"); return 2; }
            incp[a][ninc[a]] = p; inco[a][ninc[a]] = b; incs[a][ninc[a]] = +1; ninc[a]++;
            incp[b][ninc[b]] = p; inco[b][ninc[b]] = a; incs[b][ninc[b]] = -1; ninc[b]++;
            if (ninc[a] >= MAXI || ninc[b] >= MAXI) { fprintf(stderr, "MAXI\n"); return 2; }
            cnt++;
        }
        if (cnt != N) { fprintf(stderr, "column count %d != N\n", cnt); return 2; }
    }
    /* normalisation */
    int normlev = argc > 6 ? atoi(argv[6]) : 0; /* 0 full, 1 no unit restriction, 2 none */
    int fixed[MAXC], nf = 0;
    for (int j = 1; j < B; j++) fixed[nf++] = cell(0, j, 0);
    if (T >= 2) fixed[nf++] = cell(0, 0, 1);
    else if (B >= 3) fixed[nf++] = cell(1, 2, 0);
    for (int i = 1; i < B; i++) fixed[nf++] = cell(i, 0, 0);
    if (normlev >= 2) nf = 0;
    for (int f = 0; f < nf; f++) if (assign(fixed[f], 0) < 0) { printf("RESULT N=%d B=%d T=%d sol=0 (normalisation conflict)\n", N, B, T); return 0; }
    if (normlev == 0) for (int c = 0; c < NC; c++) if (val[c] == -1) { starcell = c; break; }
    t0 = time(NULL);
    dfs();
    printf("RESULT N=%d B=%d T=%d pairs=%d sol=%lld nodes=%lld time=%lds%s\n", N, B, T, np, nsol, nodes,
           (long)(time(NULL) - t0), done ? " (stopped at maxsol)" : " (complete)");
    return 0;
}

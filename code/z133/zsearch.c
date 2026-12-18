/* zsearch.c -- planes of order n with a homology group Z_N of order N = n-1 (centre P, axis L) and a commuting
   cyclic group of order T, semiregular on L (B*T = n+1). See notes/homology19.md and code/z133/README.md.
   BGW(n+1, n, n-1) over Z_N whose B x B blocks are Z_T-circulant: W[(i,t)][(j,s)] = phi[i][j][(s-t) mod T], hole at phi[i][i][0].
   Condition: for distinct rows (i,0), (i',t), the differences phi[i][j][s] - phi[i'][j][s-t] over the columns (j,s) defined in both are distinct (N of them, each element of Z_N once).
   Normalisation: phi[0][0][1 mod T]=0 (if T=1 and B>1: phi[0][1][0]), phi[0][j][0]=0 (j>=1), phi[i][0][0]=0 (i>=1).
   Usage: zsearch N B T [maxsol [donefile]]   Symmetry: unit multiples of Z_N restrict the first free cell to 0 or a divisor of N. With donefile, progress is recorded per value of the first 3 free cells, and a rerun resumes.
   (Comments translated from the original; the code is unchanged except for #ifdef _WIN32.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
#define MB 21
#define MT 33
#define MN 32
static int N, B, T; static long long nodes, sols, maxsol = 1000000, blk[MB];
static int phi[MB][MB][MT]; static char used[MB][MB][MT][MN];
static int fk[3]; static char *donefile; static char done[MN][MN][MN];
static int ci[MB*MB*MT], cj[MB*MB*MT], cu[MB*MB*MT], ncell; static char fixed0[MB*MB*MT];
static int md(int x, int m){ x %= m; return x < 0 ? x + m : x; }
/* cell (i,j,u)=v against an already placed (i2,j,u2)=w: row (i,0) at column (j,s=u), row (i2,t) at column (j,s) is phi[i2][j][s-t], so u2 = u - t, t = u - u2.
   Record v-w in Diff[i][i2][t] and, symmetrically, w-v in Diff[i2][i][-t]. Here i2<i or (i2==i, u2 placed earlier). */
static int place(int k, int v){
    int i = ci[k], j = cj[k], u = cu[k]; int stk[MB*MT][4], ns = 0, ok = 1;
    for (int k2 = 0; k2 < k && ok; k2++){ if (cj[k2] != j) continue; int i2 = ci[k2], u2 = cu[k2], w = phi[i2][j][u2];
        int t = md(u - u2, T), d = md(v - w, N);
        if (i2 == i && t == 0) continue;
        if (used[i][i2][t][d]) { ok = 0; break; }
        used[i][i2][t][d] = 1; stk[ns][0] = i; stk[ns][1] = i2; stk[ns][2] = t; stk[ns][3] = d; ns++;
        int t2 = md(-t, T), d2 = md(-d, N);
        if (!(i2 == i && t2 == t && d2 == d)) {
            if (used[i2][i][t2][d2]) { ok = 0; break; }
            used[i2][i][t2][d2] = 1; stk[ns][0] = i2; stk[ns][1] = i; stk[ns][2] = t2; stk[ns][3] = d2; ns++; }
    }
    if (!ok){ for (int a = 0; a < ns; a++) used[stk[a][0]][stk[a][1]][stk[a][2]][stk[a][3]] = 0; return 0; }
    phi[i][j][u] = v; return 1;
}
static void unplace(int k){
    int i = ci[k], j = cj[k], u = cu[k], v = phi[i][j][u];
    for (int k2 = 0; k2 < k; k2++){ if (cj[k2] != j) continue; int i2 = ci[k2], u2 = cu[k2], w = phi[i2][j][u2];
        int t = md(u - u2, T), d = md(v - w, N); if (i2 == i && t == 0) continue;
        used[i][i2][t][d] = 0; used[i2][i][md(-t, T)][md(-d, N)] = 0; }
}
static void go(int k){
    nodes++;
    if (k == ncell){ sols++; if (sols <= 3){ printf("SOL"); for (int a = 0; a < ncell; a++) printf(" %d", phi[ci[a]][cj[a]][cu[a]]); printf("\n"); fflush(stdout);} if (sols >= maxsol){ printf("maxsol reached nodes=%lld\n", nodes); exit(0);} return; }
    if (k > 0 && ci[k] != ci[k-1]) { blk[ci[k-1]]++; }
    if (fixed0[k]){ if (place(k, 0)){ go(k+1); unplace(k); } return; }
    if (k == fk[0]){ for (int v = 0; v < N; v++) if ((v == 0 || N % v == 0) && place(k, v)){ go(k+1); unplace(k); } return; }
    if (k == fk[2] && donefile){
        for (int v = 0; v < N; v++){ int a = phi[ci[fk[0]]][cj[fk[0]]][cu[fk[0]]], b = phi[ci[fk[1]]][cj[fk[1]]][cu[fk[1]]];
            if (done[a][b][v]) continue;
            long long n0 = nodes, s0 = sols;
            if (place(k, v)){ go(k+1); unplace(k); }
            FILE *f = fopen(donefile, "a"); fprintf(f, "%d %d %d %lld %lld\n", a, b, v, nodes - n0, sols - s0); fclose(f); }
        return; }
    for (int v = 0; v < N; v++) if (place(k, v)){ go(k+1); unplace(k); }
}
static unsigned long long rs = 88172645463325252ULL;
static unsigned rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 11); }
/* Knuth's estimate: descend one random path and sum the products of the numbers of children at each depth */
static double knuth(int *depth){
    double est = 1, w = 1; int k = 0, placed[MB*MB*MT]; int np = 0;
    while (k < ncell){
        int cand[MN], nc = 0;
        if (fixed0[k]){ if (place(k, 0)){ unplace(k); cand[nc++] = 0; } }
        else for (int v = 0; v < N; v++){ if (k == fk[0] && !(v == 0 || N % v == 0)) continue; if (place(k, v)){ unplace(k); cand[nc++] = v; } }
        if (!nc) break;
        w *= nc; est += w; int v = cand[rnd() % nc]; place(k, v); placed[np++] = k; k++;
    }
    *depth = k;
    for (int a = np - 1; a >= 0; a--) unplace(placed[a]);
    return est;
}
int main(int argc, char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
#endif
    N = atoi(argv[1]); B = atoi(argv[2]); T = atoi(argv[3]); if (argc > 4) maxsol = atoll(argv[4]);
    if (B*T != N+2){ printf("need B*T = N+2\n"); return 1; }
    for (int i = 0; i < B; i++) for (int j = 0; j < B; j++) for (int u = 0; u < T; u++){ if (i == j && u == 0) continue;
        ci[ncell] = i; cj[ncell] = j; cu[ncell] = u;
        if (i == 0 && j == 0 && u == 1) fixed0[ncell] = 1;
        if (i == 0 && j >= 1 && u == 0) fixed0[ncell] = 1;
        if (i >= 1 && j == 0 && u == 0) fixed0[ncell] = 1;
        ncell++; }
    { int c = 0; fk[0] = fk[1] = fk[2] = -1; for (int k = 0; k < ncell && c < 3; k++) if (!fixed0[k]) fk[c++] = k; }
    if (argc > 5){ donefile = argv[5]; FILE *f = fopen(donefile, "r"); if (f){ int a, b, v; long long x, y; while (fscanf(f, "%d %d %d %lld %lld", &a, &b, &v, &x, &y) == 5){ done[a][b][v] = 1; nodes += x; sols += y; } fclose(f); } }
    if (getenv("ZS_KNUTH")){ int ns = atoi(getenv("ZS_KNUTH")), dmax = 0, d; double sum = 0, mx = 0; if (getenv("ZS_SEED")) rs ^= atoll(getenv("ZS_SEED")) * 2654435761ULL;
        for (int a = 0; a < ns; a++){ double e = knuth(&d); sum += e; if (e > mx) mx = e; if (d > dmax) dmax = d; }
        printf("knuth N=%d B=%d T=%d: samples=%d mean=%.3e max=%.3e maxdepth=%d/%d\n", N, B, T, ns, sum/ns, mx, dmax, ncell); return 0; }
    go(0);
    printf("zsearch N=%d B=%d T=%d: nodes=%lld sols=%lld blocks:", N, B, T, nodes, sols); for (int i = 0; i < B; i++) printf(" %lld", blk[i]); printf("\n");
    return 0;
}

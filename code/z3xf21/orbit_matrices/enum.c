/* Independent enumeration of orbit matrices (a0,c,w,A) of a group S of order 3(n+1)
   with point orbits {P}, L, Omega (n+1 each), R=(n-2)/3 regular orbits, as in main.tex Sec.5.1.
   Equations (derived independently, see REVIEW.md):
     3 sum c = n-a0, 3 sum c^2 = 2n-a0^2 (same for w)
     row i: sum_j A_ij = n-c_i, sum_j A_ij^2 = 4n-3c_i^2, sum_j A_ij w_j = n-a0 c_i,
            sum_j A_ij A_kj = 3n-3c_i c_k (i!=k);  columns dually with w.
   Method: row-by-row DFS with DOUBLE-LEX symmetry breaking on the augmented matrix
   (column 0 = c, row 0 = w), then canonical form = max over column permutations
   (keeping w nonincreasing) of the row-sorted augmented matrix.
   usage: enum enum n      -> canonical lines on stdout
          enum canon n     -> read lines "idx a0 | C | W | r / r ..." on stdin, verify, print canonical */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

#define MR 8
int n, R, a0;
int C[MR], W[MR];
int A[MR][MR];
typedef struct { signed char v[MR]; } Row;
Row *cand[64]; int ncand[64], capc[64];
int *lst[MR + 1][64]; int nlst[MR + 1][64];
long long leaves = 0, nodes = 0; int nosym = 0, onlyc = -1, onlyw = -1;
int colsum[MR], colsq[MR], coldot[MR][MR], colc[MR];
int tied[MR + 1][MR];

static void addcand(int cv, int *v) {
    if (ncand[cv] == capc[cv]) { capc[cv] = capc[cv] ? 2 * capc[cv] : 1024; cand[cv] = realloc(cand[cv], capc[cv] * sizeof(Row)); }
    for (int j = 0; j < R; j++) cand[cv][ncand[cv]].v[j] = (signed char)v[j];
    ncand[cv]++;
}
static int gv[MR];
static void genrows(int cv, int j, int s, int q, int d) {
    if (j == R) { if (s == 0 && q == 0 && d == 0) addcand(cv, gv); return; }
    for (int x = 0; x <= s && x * x <= q; x++) {
        if (x * W[j] > d) break;
        if (x > n - W[j] || x * x > 4 * n - 3 * W[j] * W[j]) break;
        gv[j] = x; genrows(cv, j + 1, s - x, q - x * x, d - x * W[j]);
    }
}

/* ---------- canonical form ---------- */
int best[MR][MR + 1], cur[MR][MR + 1], bestW[MR], haveBest;
int perm[MR], used[MR];
static int rowcmp(const int *a, const int *b) { for (int j = 0; j <= R; j++) if (a[j] != b[j]) return a[j] > b[j] ? 1 : -1; return 0; }
static void evalperm(int (*M)[MR], int *c, int *w) {
    for (int i = 0; i < R; i++) { cur[i][0] = c[i]; for (int j = 0; j < R; j++) cur[i][j + 1] = M[i][perm[j]]; }
    /* insertion sort rows descending */
    for (int i = 1; i < R; i++) { int t[MR + 1]; memcpy(t, cur[i], sizeof t); int k = i - 1;
        while (k >= 0 && rowcmp(cur[k], t) < 0) { memcpy(cur[k + 1], cur[k], sizeof t); k--; } memcpy(cur[k + 1], t, sizeof t); }
    int better = !haveBest;
    if (!better) for (int i = 0; i < R; i++) { int r = rowcmp(cur[i], best[i]); if (r) { better = r > 0; break; } }
    if (better) { haveBest = 1; memcpy(best, cur, sizeof cur); }
}
static void permrec(int j, int (*M)[MR], int *c, int *w, int *ws) {
    if (j == R) { evalperm(M, c, w); return; }
    for (int k = 0; k < R; k++) if (!used[k] && w[k] == ws[j]) { used[k] = 1; perm[j] = k; permrec(j + 1, M, c, w, ws); used[k] = 0; }
}
static void canon_print(int a, int (*M)[MR], int *c, int *w) {
    int ws[MR]; memcpy(ws, w, sizeof ws);
    for (int i = 0; i < R; i++) for (int k = i + 1; k < R; k++) if (ws[k] > ws[i]) { int t = ws[i]; ws[i] = ws[k]; ws[k] = t; }
    haveBest = 0; memset(used, 0, sizeof used);
    permrec(0, M, c, w, ws);
    printf("%d |", a); for (int j = 0; j < R; j++) printf(" %d", ws[j]); printf(" |");
    for (int i = 0; i < R; i++) { printf(" %d:", best[i][0]); for (int j = 1; j <= R; j++) printf(" %d", best[i][j]); }
    printf("\n");
}

/* full check of all equations */
static int fullcheck(int a, int (*M)[MR], int *c, int *w) {
    int sc = 0, sq = 0, sw = 0, swq = 0;
    for (int i = 0; i < R; i++) { sc += c[i]; sq += c[i] * c[i]; sw += w[i]; swq += w[i] * w[i]; }
    if (3 * sc != n - a || 3 * sq != 2 * n - a * a || 3 * sw != n - a || 3 * swq != 2 * n - a * a) return 0;
    for (int i = 0; i < R; i++) for (int j = 0; j < R; j++) if (M[i][j] < 0) return 0;
    for (int i = 0; i < R; i++) {
        int s = 0, d = 0; for (int j = 0; j < R; j++) { s += M[i][j]; d += M[i][j] * w[j]; }
        if (s != n - c[i] || d != n - a * c[i]) return 0;
        for (int k = 0; k < R; k++) { int t = 0; for (int j = 0; j < R; j++) t += M[i][j] * M[k][j];
            if (t != 3 * n + (i == k) * n - 3 * c[i] * c[k]) return 0; }
    }
    for (int j = 0; j < R; j++) {
        int s = 0, d = 0; for (int i = 0; i < R; i++) { s += M[i][j]; d += M[i][j] * c[i]; }
        if (s != n - w[j] || d != n - a * w[j]) return 0;
        for (int k = 0; k < R; k++) { int t = 0; for (int i = 0; i < R; i++) t += M[i][j] * M[i][k];
            if (t != 3 * n + (j == k) * n - 3 * w[j] * w[k]) return 0; }
    }
    return 1;
}

static void dfs(int i) {
    nodes++;
    if (i == R) {
        for (int j = 0; j < R; j++) { if (colsum[j] != n - W[j] || colc[j] != n - a0 * W[j]) return;
            for (int k = j; k < R; k++) if (coldot[j][k] != 3 * n + (j == k) * n - 3 * W[j] * W[k]) return; }
        if (!fullcheck(a0, A, C, W)) { fprintf(stderr, "internal error\n"); exit(1); }
        leaves++; canon_print(a0, A, C, W); return;
    }
    int cv = C[i];
    for (int t = 0; t < nlst[i][cv]; t++) {
        signed char *r = cand[cv][lst[i][cv][t]].v;
        if (!nosym && i > 0 && C[i - 1] == cv) { int cmp = 0; for (int j = 0; j < R; j++) if (r[j] != A[i - 1][j]) { cmp = r[j] > A[i - 1][j] ? 1 : -1; break; } if (cmp > 0) continue; }
        int ok = 1;
        for (int j = 0; j < R && ok; j++) {
            if (colsum[j] + r[j] > n - W[j]) ok = 0;
            else if (colsq[j] + r[j] * r[j] > 4 * n - 3 * W[j] * W[j]) ok = 0;
            else if (colc[j] + r[j] * cv > n - a0 * W[j]) ok = 0;
            else if (!nosym && j + 1 < R && tied[i][j] && r[j] < r[j + 1]) ok = 0;
        }
        for (int j = 0; j < R && ok; j++) for (int k = j + 1; k < R; k++) if (coldot[j][k] + r[j] * r[k] > 3 * n - 3 * W[j] * W[k]) { ok = 0; break; }
        if (!ok) continue;
        for (int j = 0; j < R; j++) { A[i][j] = r[j]; colsum[j] += r[j]; colsq[j] += r[j] * r[j]; colc[j] += r[j] * cv;
            for (int k = j; k < R; k++) coldot[j][k] += r[j] * r[k]; }
        for (int j = 0; j + 1 < R; j++) tied[i + 1][j] = tied[i][j] && r[j] == r[j + 1];
        /* filter candidate lists for later rows */
        int doneval[64] = {0};
        for (int k = i + 1; k < R; k++) { int cw = C[k]; if (doneval[cw]) continue; doneval[cw] = 1;
            int m = 0, tgt = 3 * n - 3 * cv * cw;
            for (int u = 0; u < nlst[i][cw]; u++) { signed char *v = cand[cw][lst[i][cw][u]].v; int d = 0;
                for (int j = 0; j < R; j++) d += v[j] * r[j];
                if (d == tgt) lst[i + 1][cw][m++] = lst[i][cw][u]; }
            nlst[i + 1][cw] = m; }
        dfs(i + 1);
        for (int j = 0; j < R; j++) { colsum[j] -= r[j]; colsq[j] -= r[j] * r[j]; colc[j] -= r[j] * cv;
            for (int k = j; k < R; k++) coldot[j][k] -= r[j] * r[k]; }
    }
}

/* nonincreasing vectors of length R, sum s, sumsq q */
int vecs[100000][MR], nvecs; int vv[MR];
static void genvec(int j, int mx, int s, int q) {
    if (j == R) { if (!s && !q) { memcpy(vecs[nvecs++], vv, sizeof vv); } return; }
    for (int x = mx; x >= 0; x--) { if (x > s || x * x > q) continue; vv[j] = x; genvec(j + 1, x, s - x, q - x * x); }
}

int main(int argc, char **argv) {
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    if (argc < 3) return 1;
    n = atoi(argv[2]); R = (n - 2) / 3;
    if (getenv("NOSYM")) nosym = 1;
    if (argc >= 5) { onlyc = atoi(argv[3]); onlyw = atoi(argv[4]); }
    if (!strcmp(argv[1], "canon")) {
        char line[4096]; long cnt = 0, bad = 0;
        while (fgets(line, sizeof line, stdin)) {
            int vals[200], nv = 0; char *p = line;
            while (*p) { if ((*p >= '0' && *p <= '9') || *p == '-') { vals[nv++] = (int)strtol(p, &p, 10); } else p++; }
            if (nv != 2 + 2 * R + R * R) { fprintf(stderr, "parse error\n"); return 1; }
            int a = vals[1], c[MR], w[MR], M[MR][MR];
            for (int i = 0; i < R; i++) { c[i] = vals[2 + i]; w[i] = vals[2 + R + i]; }
            for (int i = 0; i < R; i++) for (int j = 0; j < R; j++) M[i][j] = vals[2 + 2 * R + i * R + j];
            cnt++;
            if (!fullcheck(a, M, c, w)) { bad++; fprintf(stderr, "FAILS equations: %s", line); }
            canon_print(a, M, c, w);
        }
        fprintf(stderr, "read %ld, failing %ld\n", cnt, bad);
        return 0;
    }
    for (a0 = 2; a0 <= n; a0 += 3) {
        int s = n - a0, q = 2 * n - a0 * a0;
        if (q < 0 || s % 3 || q % 3) continue;
        nvecs = 0; genvec(0, 64, s / 3, q / 3);
        fprintf(stderr, "a0=%d: %d c-vectors\n", a0, nvecs);
        for (int ci = 0; ci < nvecs; ci++) for (int wi = 0; wi < nvecs; wi++) {
            if ((getenv("ONLYA0") && atoi(getenv("ONLYA0")) != a0) || (onlyc >= 0 && ci != onlyc) || (onlyw >= 0 && wi != onlyw)) continue;
            fprintf(stderr, "pair a0=%d c#%d w#%d\n", a0, ci, wi);
            memcpy(C, vecs[ci], sizeof C); memcpy(W, vecs[wi], sizeof W);
            for (int v = 0; v < 64; v++) ncand[v] = 0;
            int seen[64] = {0};
            for (int i = 0; i < R; i++) if (!seen[C[i]]) { seen[C[i]] = 1;
                if (4 * n - 3 * C[i] * C[i] < 0) continue;
                genrows(C[i], 0, n - C[i], 4 * n - 3 * C[i] * C[i], n - a0 * C[i]); }
            for (int v = 0; v < 64; v++) if (seen[v]) { for (int l = 0; l <= R; l++) { lst[l][v] = realloc(lst[l][v], (ncand[v] + 1) * sizeof(int)); }
                for (int u = 0; u < ncand[v]; u++) lst[0][v][u] = u; nlst[0][v] = ncand[v]; }
            memset(colsum, 0, sizeof colsum); memset(colsq, 0, sizeof colsq); memset(coldot, 0, sizeof coldot); memset(colc, 0, sizeof colc);
            for (int j = 0; j + 1 < R; j++) tied[0][j] = (W[j] == W[j + 1]);
            dfs(0);
            fflush(stdout);
        }
    }
    fprintf(stderr, "leaves %lld nodes %lld\n", leaves, nodes);
    return 0;
}

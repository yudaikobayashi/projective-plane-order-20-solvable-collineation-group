/* colcheck.c : read all4_c*.log (lines "=== CLASS n : t1 t2 t3 t4" and
 * "FOUR ROWS: k=(0,a,b,c) rows ... | ... | ..."), rebuild each 4x4 array and
 * test (1) row/cross conditions again and (2) the column (dual) conditions:
 *   sum_i #{(d,d') in D_ij x D_ij' : d'-d = r} = 4 for all r   (j != j')
 *   j = j': 20 at r = 0, 0 on W_j \ 0, 4 elsewhere, W_j a subgroup of order 5,
 * and (3) multiset {W_j} = {U_i}.  Written independently of arr25.c. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int E(int a, int b) { return ((a % 5 + 5) % 5) * 5 + ((b % 5 + 5) % 5); }
static int SUBT(int x, int y) { return E(x / 5 - y / 5, x % 5 - y % 5); }
static int inS[6][25];
static void tr(int k, int t, int *o) {
    for (int L = 0; L < 5; L++) { int d = t % 5; t /= 5;
        o[L] = (k == 0) ? E(L, d) : E(d, L + (k - 1) * d); }
}
static void cnt(const int *A, const int *B, int *c) {
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) c[SUBT(B[j], A[i])]++;
}
int main(int argc, char **argv) {
    for (int k = 0; k < 6; k++) for (int t = 0; t < 5; t++) inS[k][k == 0 ? E(0, t) : E(t, (k - 1) * t)] = 1;
    static char line[4096];
    for (int f = 1; f < argc; f++) {
        FILE *fp = fopen(argv[f], "r"); if (!fp) { perror(argv[f]); return 1; }
        int r1[4] = {0}; long n = 0, rowok = 0, colok = 0, wok = 0;
        long colfail_diag = 0, colfail_off = 0;
        while (fgets(line, sizeof line, fp)) {
            if (!strncmp(line, "=== CLASS", 9)) { char *p = strchr(line, ':'); sscanf(p + 1, "%d %d %d %d", &r1[0], &r1[1], &r1[2], &r1[3]); continue; }
            if (strncmp(line, "FOUR ROWS", 9)) continue;
            int ks[4] = {0}, R[4][4];
            if (sscanf(line, "FOUR ROWS: k=(0,%d,%d,%d) rows %d %d %d %d | %d %d %d %d | %d %d %d %d",
                       &ks[1], &ks[2], &ks[3], &R[1][0], &R[1][1], &R[1][2], &R[1][3], &R[2][0], &R[2][1], &R[2][2], &R[2][3],
                       &R[3][0], &R[3][1], &R[3][2], &R[3][3]) != 15) { fprintf(stderr, "parse error\n"); return 2; }
            for (int j = 0; j < 4; j++) R[0][j] = r1[j];
            int D[4][4][5];
            for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) tr(ks[i], R[i][j], D[i][j]);
            n++;
            int ok = 1;
            for (int i = 0; i < 4 && ok; i++) for (int i2 = 0; i2 < 4 && ok; i2++) {
                int c[25] = {0}; for (int j = 0; j < 4; j++) cnt(D[i][j], D[i2][j], c);
                for (int e = 0; e < 25; e++) {
                    int w = (i == i2) ? (e == 0 ? 20 : (inS[ks[i]][e] ? 0 : 4)) : 4;
                    if (c[e] != w) { ok = 0; break; } }
            }
            if (!ok) continue;
            rowok++;
            int cok = 1, W[4];
            for (int j = 0; j < 4; j++) for (int j2 = 0; j2 < 4; j2++) {
                int c[25] = {0}; for (int i = 0; i < 4; i++) cnt(D[i][j], D[i][j2], c);
                if (j != j2) { for (int e = 0; e < 25; e++) if (c[e] != 4) { cok = 0; colfail_off++; break; } }
                else {
                    int good = (c[0] == 20); W[j] = -1;
                    for (int k = 0; k < 6 && good; k++) {
                        int m = 1; for (int e = 1; e < 25; e++) { int w = inS[k][e] ? 0 : 4; if (c[e] != w) { m = 0; break; } }
                        if (m) W[j] = k; }
                    if (W[j] < 0) { cok = 0; colfail_diag++; }
                }
            }
            if (!cok) continue;
            colok++;
            int a[6] = {0}, b[6] = {0};
            for (int i = 0; i < 4; i++) { a[ks[i]]++; b[W[i]]++; }
            if (!memcmp(a, b, sizeof a)) wok++;
            printf("PASS %s : %s", argv[f], line);
        }
        printf("%s: arrays %ld, row/cross ok %ld, column ok %ld, {W}={U} %ld  (diag fails %ld, off-diag fails %ld)\n",
               argv[f], n, rowok, colok, wok, colfail_diag, colfail_off);
        fclose(fp);
    }
    return 0;
}

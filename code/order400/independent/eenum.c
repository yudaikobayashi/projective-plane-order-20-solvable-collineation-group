/* Independent recomputation: all E on S (order 16; non-negative integers, sum 20) with
   E^(-1)E = 20 + 25 S - 5 W (W a subgroup of order 4, not assumed normal).
   No assumption on coset sums: all vectors with sum 20 and sum of squares 40 are listed and the autocorrelation is checked directly. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int M[16][16], inv[16], e0, E[16];
long long nvec = 0, nsol = 0; int wcount[1 << 16]; int wlist[1000], nw = 0;
FILE *out;
static int check(void) {
    int A[16]; unsigned Wm = 1u << e0;
    for (int h = 0; h < 16; h++) {
        if (h == e0) continue;
        int s = 0; for (int x = 0; x < 16; x++) s += E[x] * E[M[x][h]];
        if (s == 20) Wm |= 1u << h; else if (s != 25) return 0;
        A[h] = s;
    }
    if (__builtin_popcount(Wm) != 4) return 0;
    for (int a = 0; a < 16; a++) if (Wm >> a & 1) for (int b = 0; b < 16; b++) if (Wm >> b & 1) if (!(Wm >> M[a][b] & 1)) return 0;
    if (!wcount[Wm]++) wlist[nw++] = Wm;
    nsol++; if (out) { for (int x = 0; x < 16; x++) fprintf(out, "%d ", E[x]); fprintf(out, "W %u\n", Wm); }
    return 1;
}
static void rec(int i, int sum, int sq) {
    if (i == 16) { if (sum == 20 && sq == 40) { nvec++; check(); } return; }
    int rs = 20 - sum, rq = 40 - sq;
    if (rq < rs) return;             /* remaining sum of squares >= remaining sum */
    for (int v = 0; v * v <= rq && v <= rs; v++) { E[i] = v; rec(i + 1, sum + v, sq + v * v); }
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); int n; fscanf(f, "%d", &n);
    for (int i = 0; i < 16; i++) for (int j = 0; j < 16; j++) fscanf(f, "%d", &M[i][j]);
    for (int i = 0; i < 16; i++) { int ok = 1; for (int j = 0; j < 16; j++) if (M[i][j] != j) ok = 0; if (ok) e0 = i; }
    out = argc > 2 ? fopen(argv[2], "w") : NULL;
    rec(0, 0, 0);
    printf("%s: vectors(sum20,sq40)=%lld  solutions=%lld\n", argv[1], nvec, nsol);
    for (int k = 0; k < nw; k++) { printf("  W mask %5u {", wlist[k]); for (int x = 0; x < 16; x++) if (wlist[k] >> x & 1) printf(" %d", x); printf(" } : %d\n", wcount[wlist[k]]); }
    return 0;
}

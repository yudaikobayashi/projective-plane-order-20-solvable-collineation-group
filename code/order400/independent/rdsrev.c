/* Independent recomputation: count D in G with |D| = |G:N| and D^{-1}D = |D| + G - N.
   A different search tree from rdsdfs.cpp: the image E in a quotient Q = G/K gives quotas; in each K-coset (element of Q)
   the elements are chosen in increasing index order (no repetition within a coset). One element from each left coset of N.
   The differences d^{-1}d' are kept as a 400-bit set. Normalisation: a fixed lift r0 of some q0 with E(q0) > 0 is put in D
   (left multiplication by elements of K does not change E and is transitive on the elements over q0).
   Input: g / multiplication table g x g / nN and the elements of N / k and qmap[g] / E[k] / r0  (sum of E = |G:N|).
   Output: solutions, nodes. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define MAXG 512
#define W 8
int g, *mul, inv[MAXG], cosid[MAXG], qmap[MAXG], k, E[MAXG], cnt[MAXG], last[MAXG], ncos;
int Dl[64], nd = 0; uint64_t used[W]; int cosUsed[MAXG];
long long sols = 0, nodes = 0, limit = 0;
int *byq[MAXG], nbyq[MAXG];
#define M(a,b) mul[(a)*g+(b)]
static inline int tst(int x) { return used[x >> 6] >> (x & 63) & 1; }
static inline void setb(int x) { used[x >> 6] |= 1ULL << (x & 63); }
static inline void clrb(int x) { used[x >> 6] &= ~(1ULL << (x & 63)); }
int target;
static int ok(int x) {
    if (cosUsed[cosid[x]]) return 0;
    int xi = inv[x]; int tmp[128], nt = 0;
    for (int i = 0; i < nd; i++) {
        int a = M(inv[Dl[i]], x), b = M(xi, Dl[i]);
        if (tst(a) || tst(b) || a == b) return 0;
        for (int j = 0; j < nt; j++) if (tmp[j] == a || tmp[j] == b) return 0;
        tmp[nt++] = a; tmp[nt++] = b;
    }
    return 1;
}
static void add(int x) { int xi = inv[x]; for (int i = 0; i < nd; i++) { setb(M(inv[Dl[i]], x)); setb(M(xi, Dl[i])); } Dl[nd++] = x; cosUsed[cosid[x]] = 1; cnt[qmap[x]]++; }
static void rem(void) { int x = Dl[--nd]; int xi = inv[x]; cosUsed[cosid[x]] = 0; cnt[qmap[x]]--; for (int i = 0; i < nd; i++) { clrb(M(inv[Dl[i]], x)); clrb(M(xi, Dl[i])); } }
static void dfs(void) {
    nodes++;
    if (nd == target) { sols++; if (sols == 1 || getenv("ALLSOL")) { printf("sol:"); for (int i = 0; i < nd; i++) printf(" %d", Dl[i]); printf("\n"); } return; }
    /* among the cosets q with quota left, take one with (candidates - needed) minimal */
    int bestq = -1, bestc = 1 << 30; int cand[MAXG], nc = 0, bcand[MAXG], bnc = 0;
    for (int q = 0; q < k; q++) if (cnt[q] < E[q]) {
        nc = 0;
        for (int i = 0; i < nbyq[q]; i++) { int x = byq[q][i]; if (x > last[q] && ok(x)) cand[nc++] = x; }
        int need = E[q] - cnt[q];
        if (nc < need) return;           /* not enough */
        if (nc - need < bestc) { bestc = nc - need; bestq = q; memcpy(bcand, cand, nc * sizeof(int)); bnc = nc; }
    }
    int q = bestq, need = E[q] - cnt[q], sv = last[q];
    for (int i = 0; i + need <= bnc; i++) {   /* increasing order: leave need-1 after */
        int x = bcand[i];
        if (!ok(x)) continue;
        last[q] = x; add(x); dfs(); rem();
        if (limit && sols >= limit) break;
    }
    last[q] = sv;
}
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "r"); limit = argc > 2 ? atoll(argv[2]) : 0;
    fscanf(f, "%d", &g); mul = malloc(sizeof(int) * g * g);
    for (int i = 0; i < g * g; i++) fscanf(f, "%d", &mul[i]);
    int e = -1; for (int i = 0; i < g; i++) { int t = 1; for (int j = 0; j < g; j++) if (M(i, j) != j) { t = 0; break; } if (t) e = i; }
    for (int i = 0; i < g; i++) for (int j = 0; j < g; j++) if (M(i, j) == e) inv[i] = j;
    int nN; fscanf(f, "%d", &nN); int Nl[MAXG]; for (int i = 0; i < nN; i++) fscanf(f, "%d", &Nl[i]);
    /* check that N is a subgroup */
    { char inN[MAXG] = {0}; for (int i = 0; i < nN; i++) inN[Nl[i]] = 1; for (int i = 0; i < nN; i++) for (int j = 0; j < nN; j++) if (!inN[M(Nl[i], Nl[j])]) { printf("N not subgroup\n"); return 1; } }
    for (int i = 0; i < g; i++) cosid[i] = -1; ncos = 0;
    for (int x = 0; x < g; x++) if (cosid[x] < 0) { for (int i = 0; i < nN; i++) cosid[M(x, Nl[i])] = ncos; ncos++; }
    fscanf(f, "%d", &k); for (int i = 0; i < g; i++) fscanf(f, "%d", &qmap[i]);
    int sE = 0; for (int q = 0; q < k; q++) { fscanf(f, "%d", &E[q]); sE += E[q]; }
    int r0; fscanf(f, "%d", &r0);
    if (sE != ncos) { printf("sum E %d != %d\n", sE, ncos); return 1; }
    for (int q = 0; q < k; q++) { byq[q] = malloc(sizeof(int) * g); nbyq[q] = 0; last[q] = -1; cnt[q] = 0; }
    for (int x = 0; x < g; x++) byq[qmap[x]][nbyq[qmap[x]]++] = x;
    target = ncos;
    if (E[qmap[r0]] < 1) { printf("bad r0\n"); return 1; }
    /* put r0 in D. In the coset of r0, elements smaller than r0 may still be chosen, so last is not moved; r0 counts as already chosen */
    add(r0);
    /* increasing order and r0: in coset q0 the elements other than r0 are chosen in increasing order (r0 is in D, so ok() does not choose it again) */
    dfs();
    printf("solutions %lld%s nodes %lld\n", sols, (limit && sols >= limit) ? "+" : "", nodes);
    return 0;
}

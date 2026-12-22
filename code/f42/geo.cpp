// geo.cpp — geometric re-check of the F42 search (LOG §5). Different check path from f42.cpp / f42g.cpp:
// lines through c_0 are 20-subsets of the 399 points (X,i,y), X in {A,B,C}, i in Z7, y in 0..18;
// tau: i -> i+1; t: (A,i,y) -> (A,-i,y), (B,i,y) <-> (C,-i,y); psi: (X,i,y) -> (X,2i,psi y).
// A line through c_0 is t-invariant, with one point on each A_i (i != 0), B_i, C_i.
// Conditions (bitsets, popcount): two lines of the pencil are disjoint; |l ∩ tau^k l'| = 1 for k != 0 (also l = l').
// No value symmetry, no derived pruning. Input: states with f_0 and the line orbits 1, 2 complete (from f42g enum 2).
// Usage: geo file from to   (prints one line per state)
#include <cstdio>
#include <cstdlib>
#include <cstring>
typedef unsigned long long u64;
const int NP = 399, W = 7, NL = 19;
struct Bits { u64 w[W]; };
static inline int pc_and(const Bits &a, const Bits &b) { int s = 0; for (int i = 0; i < W; i++) s += __builtin_popcountll(a.w[i] & b.w[i]); return s; }
static inline void setb(Bits &a, int p) { a.w[p >> 6] |= 1ULL << (p & 63); }
static inline void clrb(Bits &a, int p) { a.w[p >> 6] &= ~(1ULL << (p & 63)); }
int pid(int cls, int i, int y) { return cls * 133 + (((i % 7) + 7) % 7) * 19 + y; }
int psiy(int x) { if (x == 0) return 0; int o = (x - 1) / 3, s = (x - 1) % 3; return 1 + 3 * o + (s + 1) % 3; }
int tauP[7][NP], tP[NP], psiP[NP];
Bits L[NL][7];      // L[l][k] = tau^k (line l)
int npts[NL];
int cells[NL][10];
u64 nodes = 0, sols = 0, lev[8];
void addPoint(int l, int p) { for (int k = 0; k < 7; k++) setb(L[l][k], tauP[k][p]); npts[l]++; }
void delPoint(int l, int p) { for (int k = 0; k < 7; k++) clrb(L[l][k], tauP[k][p]); npts[l]--; }
bool okLine(int l) {
    for (int k = 1; k < 7; k++) { int c = pc_and(L[l][0], L[l][k]); if (c > 1 || (npts[l] == 20 && c != 1)) return false; }
    for (int m = 0; m < NL; m++) if (m != l) {
        if (pc_and(L[l][0], L[m][0])) return false;
        bool full = npts[l] == 20 && npts[m] == 20;
        for (int k = 1; k < 7; k++) { int c = pc_and(L[l][0], L[m][k]); if (c > 1 || (full && c != 1)) return false; }
    }
    return true;
}
// the 10 "cells" of a line as points: cell c<3: (A, c+1, v); cell 3+i: (B, i, v)
int cellPoint(int c, int v) { return c < 3 ? pid(0, c + 1, v) : pid(1, c - 3, v); }
void search(int o, int c);
void place(int o, int c, int v) {
    int r = 1 + 3 * (o - 1);
    int p = cellPoint(c, v);
    int pts[6], ls[3]; int l = r, q = p;
    for (int s = 0; s < 3; s++) { ls[s] = l; pts[2 * s] = q; pts[2 * s + 1] = tP[q]; l = psiy(l); q = psiP[q]; }
    for (int s = 0; s < 3; s++) { addPoint(ls[s], pts[2 * s]); addPoint(ls[s], pts[2 * s + 1]); }
    nodes++;
    bool ok = true;
    for (int s = 0; s < 3 && ok; s++) ok = okLine(ls[s]);
    if (ok) search(o, c + 1);
    for (int s = 0; s < 3; s++) { delPoint(ls[s], pts[2 * s]); delPoint(ls[s], pts[2 * s + 1]); }
}
void search(int o, int c) {
    if (c == 3) c = 4;            // cell 3 = B_0 is the label, placed at the start of the line orbit
    if (c == 10) {
        lev[o]++;
        if (o == 6) { sols++; return; }
        // start next orbit: place its label point
        int r = 1 + 3 * o;         // rep of orbit o+1
        place(o + 1, 3, r); return;
    }
    for (int v = 0; v < 19; v++) place(o, c, v);
}
// after placing label (cell 3) we must continue at cell 0: handle by making place(...,3,...) call search(o,4)?
// -> order of cells within a line orbit: 3 (label), then 4..9 (B_1..B_6), then 0,1,2 (A). Implemented below via remap.
int order[10] = {3, 4, 5, 6, 7, 8, 9, 0, 1, 2};
void search2(int o, int idx);
void place2(int o, int idx, int v) {
    int c = order[idx];
    int r = 1 + 3 * (o - 1);
    int p = cellPoint(c, v);
    int pts[6], ls[3]; int l = r, q = p;
    for (int s = 0; s < 3; s++) { ls[s] = l; pts[2 * s] = q; pts[2 * s + 1] = tP[q]; l = psiy(l); q = psiP[q]; }
    for (int s = 0; s < 3; s++) { addPoint(ls[s], pts[2 * s]); addPoint(ls[s], pts[2 * s + 1]); }
    nodes++;
    bool ok = true;
    for (int s = 0; s < 3 && ok; s++) ok = okLine(ls[s]);
    if (ok) search2(o, idx + 1);
    for (int s = 0; s < 3; s++) { delPoint(ls[s], pts[2 * s]); delPoint(ls[s], pts[2 * s + 1]); }
}
void search2(int o, int idx) {
    if (idx == 10) {
        lev[o]++;
        if (o == 6) { sols++; return; }
        place2(o + 1, 0, 1 + 3 * o); return;
    }
    for (int v = 0; v < 19; v++) place2(o, idx, v);
}
int main(int argc, char **argv) {
    for (int p = 0; p < NP; p++) {
        int cls = p / 133, i = (p % 133) / 19, y = p % 19;
        for (int k = 0; k < 7; k++) tauP[k][p] = pid(cls, i + k, y);
        tP[p] = cls == 0 ? pid(0, -i, y) : pid(3 - cls, -i, y);
        psiP[p] = pid(cls, 2 * i, psiy(y));
    }
    FILE *f = fopen(argv[1], "r"); int from = atoi(argv[2]), to = atoi(argv[3]);
    static char buf[1 << 14]; int ln = 0;
    while (fgets(buf, sizeof buf, f)) {
        if (ln < from || ln >= to) { ln++; continue; }
        char *q = buf;
        memset(L, 0, sizeof L); memset(npts, 0, sizeof npts); nodes = 0; sols = 0; memset(lev, 0, sizeof lev);
        for (int l = 0; l < NL; l++) for (int c = 0; c < 10; c++) cells[l][c] = strtol(q, &q, 10);
        bool ok = true;
        for (int l = 0; l < 7; l++) for (int c = 0; c < 10; c++) {
            int v = cells[l][c]; if (v < 0) { ok = false; continue; }
            int p = cellPoint(c, v); addPoint(l, p); addPoint(l, tP[p]);
        }
        for (int l = 0; l < 7 && ok; l++) { if (npts[l] != 20 || !okLine(l)) ok = false; }
        // psi-invariance of the given part
        for (int l = 0; l < 7 && ok; l++) { Bits im; memset(&im, 0, sizeof im); for (int p = 0; p < NP; p++) if (L[l][0].w[p >> 6] >> (p & 63) & 1) setb(im, psiP[p]);
            if (memcmp(&im, &L[psiy(l)][0], sizeof im)) ok = false; }
        if (!ok) { printf("state %d INVALID\n", ln); ln++; continue; }
        place2(3, 0, 7);
        printf("state %d nodes %llu sols %llu lev3 %llu lev4 %llu lev5 %llu\n", ln, nodes, sols, lev[3], lev[4], lev[5]);
        fflush(stdout);
        ln++;
    }
    return 0;
}

// z10.h -- common utilities for the independent recheck of Theorem Z10.
// Q = Z5^2, element e = 5a+b <-> (a,b). Six subgroups of order 5:
//   K0 = <(0,1)>, K1 = <(1,0)>, K2..K5 = <(1,t)>, t=1..4.
// phi_K : Q -> Z5 linear with kernel K: phi(a,b) = a*y - b*x for K=<(x,y)>.
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <string>
#include <windows.h>

static inline void set_idle() {
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
}

static int GX[6] = {0, 1, 1, 1, 1, 1};
static int GY[6] = {1, 0, 1, 2, 3, 4};
static inline int ea(int e) { return e / 5; }
static inline int eb(int e) { return e % 5; }
static inline int mk(int a, int b) { return ((a % 5 + 5) % 5) * 5 + ((b % 5 + 5) % 5); }
static inline int addq(int x, int y) { return mk(ea(x) + ea(y), eb(x) + eb(y)); }
static inline int subq(int x, int y) { return mk(ea(x) - ea(y), eb(x) - eb(y)); }
static int PHI[6][25];       // phi_K(e)
static int INSUB[6][25];     // e in K
static void init_group() {
    for (int K = 0; K < 6; K++)
        for (int e = 0; e < 25; e++) {
            PHI[K][e] = ((ea(e) * GY[K] - eb(e) * GX[K]) % 5 + 5) % 5;
            INSUB[K][e] = (PHI[K][e] == 0);
        }
    for (int K = 0; K < 6; K++) { // sanity: kernel has 5 elements and contains generator
        int c = 0; for (int e = 0; e < 25; e++) c += INSUB[K][e];
        if (c != 5 || !INSUB[K][mk(GX[K], GY[K])]) { fprintf(stderr, "bad subgroup\n"); exit(1); }
    }
}
typedef uint32_t Cell; // 25-bit mask
static inline Cell translate(Cell c, int t) {
    Cell r = 0;
    for (int e = 0; e < 25; e++) if (c >> e & 1) r |= 1u << addq(e, t);
    return r;
}
static inline bool is_transversal(Cell c, int K) {
    int seen = 0, n = 0;
    for (int e = 0; e < 25; e++) if (c >> e & 1) { n++; int r = PHI[K][e]; if (seen >> r & 1) return false; seen |= 1 << r; }
    return n == 5;
}
// all transversals of K (3125)
static std::vector<Cell> transversals(int K) {
    std::vector<int> fib[5];
    for (int e = 0; e < 25; e++) fib[PHI[K][e]].push_back(e);
    std::vector<Cell> out;
    for (int x = 0; x < 3125; x++) {
        int y = x; Cell c = 0;
        for (int r = 0; r < 5; r++) { c |= 1u << fib[r][y % 5]; y /= 5; }
        out.push_back(c);
    }
    std::sort(out.begin(), out.end());
    return out;
}
// projection counts of a cell to Q/K
static inline void proj(Cell c, int K, int cnt[5]) {
    for (int r = 0; r < 5; r++) cnt[r] = 0;
    for (int e = 0; e < 25; e++) if (c >> e & 1) cnt[PHI[K][e]]++;
}
// conv[r] = #{(x,y) in A x B : phi(x - y) = r}
static inline void conv(const int a[5], const int b[5], int out[5]) {
    for (int r = 0; r < 5; r++) { int s = 0; for (int t = 0; t < 5; t++) s += a[(t + r) % 5] * b[t]; out[r] = s; }
}
// direct difference counts: d[q] = #{(x,y) in A x B : x - y = q}
static inline void diffcount(Cell A, Cell B, int d[25]) {
    for (int q = 0; q < 25; q++) d[q] = 0;
    for (int x = 0; x < 25; x++) if (A >> x & 1) for (int y = 0; y < 25; y++) if (B >> y & 1) d[subq(x, y)]++;
}
// ---- direct (25-coordinate) checks, used as an independent assertion ----
// row condition for one row with subgroup U: sum_j D_j D_j^{-1} = 20 + 4(Q - U)
static bool direct_self(const Cell* D, int U) {
    int s[25] = {0}, d[25];
    for (int j = 0; j < 4; j++) { diffcount(D[j], D[j], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
    for (int q = 0; q < 25; q++) {
        int want = (q == 0) ? 20 : (INSUB[U][q] ? 0 : 4);
        if (s[q] != want) return false;
    }
    return true;
}
// cross condition: sum_j A_j B_j^{-1} = 4Q
static bool direct_cross(const Cell* A, const Cell* B) {
    int s[25] = {0}, d[25];
    for (int j = 0; j < 4; j++) { diffcount(A[j], B[j], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
    for (int q = 0; q < 25; q++) if (s[q] != 4) return false;
    return true;
}
static uint64_t RNDK[64];
static void init_hash() {
    uint64_t x = 0x9E3779B97F4A7C15ull;
    for (int i = 0; i < 64; i++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; RNDK[i] = x | 1; }
}
static void write_log(const char* path, const std::string& s) {
    FILE* f = fopen(path, "a"); if (!f) return; fputs(s.c_str(), f); fclose(f);
}

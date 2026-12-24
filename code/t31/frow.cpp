// frow.cpp — complete a fat row (the 5 lines through c of one P-orbit, stabiliser U) from its S-block.
// Points of n_0: p = r*5 + x (class r in 0..3, x in U = Z5).  Walk of a line L: G_L(s) = n_0 ∩ v^s L  (s in Z5 = P/U).
// Conditions on the 16 walks (4 blocks of 4):
//  (PO) for t = 1,2 the pairs (G(s), G(s-t)) hit every U-orbit (r, r', x-x') exactly once   (2 x 80 items);
//  (S)  S-block: at each s the 4 walks are in 4 different classes;
//  (M)  M-block with twist c (stabiliser of R_b is <v u^c>): the 20 points H_j(s) = u^{cs} G_j(s) are distinct;
//  (I)  two different lines meet at most once: for walks G, G' and every a: the values x(G(s)) - x(G'(s+a)) over the s
//       with equal classes are distinct  (implied for complete fat rows; used for pruning).
// Input lines:  c1 c2 c3 | 20 points (S-block: walk 0 s=0..4, walk 1, ...) [more numbers ignored]
// usage: frow seeds.txt prefix [start end]       log: prefix.log (one line per seed, resumable), solutions: prefix.sol
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <windows.h>
using namespace std;
typedef unsigned long long u64;
struct M160 { u64 a, b, c; };
static inline bool inter(const M160 &x, const M160 &y) { return (x.a & y.a) | (x.b & y.b) | (x.c & y.c); }
static inline void orin(M160 &x, const M160 &y) { x.a |= y.a; x.b |= y.b; x.c |= y.c; }
static inline void clr(M160 &x, const M160 &y) { x.a &= ~y.a; x.b &= ~y.b; x.c &= ~y.c; }
static inline bool setbit(M160 &x, int i) { u64 *w = i < 64 ? &x.a : i < 128 ? &x.b : &x.c; u64 m = 1ULL << (i & 63); if (*w & m) return false; *w |= m; return true; }
struct Walk { signed char g[5]; signed char h[5]; unsigned hmask; M160 po; int id; };
static bool poOf(const signed char *g, M160 &m) { m = {0, 0, 0};
    for (int t = 1; t <= 2; t++) for (int s = 0; s < 5; s++) { int a = g[s], b = g[(s + 5 - t) % 5]; int id = (t - 1) * 80 + (a / 5) * 20 + (b / 5) * 5 + ((a - b) % 5 + 5) % 5; if (!setbit(m, id)) return false; }
    return true; }
// (I) between two walks, all shifts a in [a0,4]
static inline bool Iok(const signed char *g, const signed char *e, int a0) {
    for (int a = a0; a < 5; a++) { int mask = 0; for (int s = 0; s < 5; s++) { int p = g[s], q = e[(s + a) % 5]; if (p / 5 == q / 5) { int d = ((p - q) % 5 + 5) % 5; if (mask >> d & 1) return false; mask |= 1 << d; } } }
    return true; }
int tw[3]; bool verbose = false;
vector<Walk> seedW;                 // 4 seed walks
vector<vector<Walk>> candBy[5];     // candBy[c][p]: candidates with twist c whose minimal twisted point is p
bool haveC[5];
vector<Walk> chosen; vector<int> chosenBlock;
long long cntB[4]; long long nodes;
FILE *fsol; long long seedNo;
int firstIdx[3];
static void gen(int c) {
    candBy[c].assign(20, {});
    M160 used = {0, 0, 0}; for (auto &w : seedW) orin(used, w.po);
    int H[5];
    for (H[0] = 0; H[0] < 20; H[0]++) for (H[1] = H[0] + 1; H[1] < 20; H[1]++) for (H[2] = H[0] + 1; H[2] < 20; H[2]++) { if (H[2] == H[1]) continue;
        for (H[3] = H[0] + 1; H[3] < 20; H[3]++) { if (H[3] == H[1] || H[3] == H[2]) continue;
            for (H[4] = H[0] + 1; H[4] < 20; H[4]++) { if (H[4] == H[1] || H[4] == H[2] || H[4] == H[3]) continue;
                Walk w; w.hmask = 0; for (int s = 0; s < 5; s++) w.h[s] = H[s]; for (int s = 0; s < 5; s++) { int r = H[s] / 5, x = ((H[s] % 5 - c * s) % 5 + 5) % 5; w.g[s] = r * 5 + x; w.hmask |= 1u << H[s]; }
                if (!poOf(w.g, w.po)) continue; if (inter(w.po, used)) continue;
                if (!Iok(w.g, w.g, 1)) continue;
                bool ok = true; for (auto &e : seedW) if (!Iok(w.g, e.g, 0)) { ok = false; break; }
                if (ok) { w.id = (int)candBy[c][H[0]].size(); candBy[c][H[0]].push_back(w); } } } }
}
// translation of a block by u^b: the block is kept only if its walk through the point 0 is lexicographically minimal among
// the 5 pointed walks through the points (class 0, x) (each translated by -x and rotated to start there).
static inline bool pointedLess(const Walk &w, const signed char *F) {
    for (int s = 0; s < 5; s++) if (w.h[s] < 5) { int x = w.h[s]; if (x == 0 && s == 0) continue;
        for (int k = 0; k < 5; k++) { int p = w.h[(s + k) % 5]; int q = (p / 5) * 5 + ((p % 5 - x) % 5 + 5) % 5; if (q < F[k]) return true; if (q > F[k]) break; } }
    return false; }
signed char Ffirst[3][5]; bool noCanon = false;
vector<vector<Walk>> filt[5];      // candidates compatible with the first walk of block 0
long long lvl[16];
static void dfs(int b, unsigned covered, M160 &used) {
    nodes++; lvl[chosen.size()]++;
    if (verbose && (nodes & 0xFFFFFF) == 0) { fprintf(stderr, "   lvl:"); for (int i = 0; i < 13; i++) fprintf(stderr, " %lld", lvl[i]); fprintf(stderr, "\n"); }
    if (covered == 0xFFFFF) { cntB[b + 1]++;
        if (b == 2) { fprintf(fsol, "%lld |", seedNo); for (auto &w : seedW) for (int s = 0; s < 5; s++) fprintf(fsol, " %d", w.g[s]); for (auto &w : chosen) for (int s = 0; s < 5; s++) fprintf(fsol, " %d", w.g[s]); fprintf(fsol, "\n"); fflush(fsol); return; }
        dfs(b + 1, 0, used); return; }
    int p = __builtin_ctz(~covered); int c = tw[b];
    bool top = (b == 0 && covered == 0);
    const vector<Walk> &L = top ? candBy[c][p] : filt[c][p];
    for (int i = 0; i < (int)L.size(); i++) { const Walk &w = L[i];
        if (w.hmask & covered) continue; if (inter(w.po, used)) continue;
        if (covered == 0 && b > 0 && tw[b] == tw[b - 1] && w.id <= firstIdx[b - 1]) continue;
        bool ok = true; for (auto &e : chosen) if (!Iok(w.g, e.g, 0)) { ok = false; break; }
        if (!ok) continue;
        if (!noCanon) { if (covered == 0) { if (pointedLess(w, w.h)) continue; } else if (pointedLess(w, Ffirst[b])) continue; }
        if (covered == 0) { firstIdx[b] = w.id; memcpy(Ffirst[b], w.h, 5); }
        if (top && verbose && (i % 100 == 0)) { fprintf(stderr, "  top %d/%d b1 %lld b12 %lld full %lld nodes %lld\n", i, (int)L.size(), cntB[1], cntB[2], cntB[3], nodes); }
        if (top) { for (int cc = 0; cc < 5; cc++) if (haveC[cc]) { filt[cc].assign(20, {}); for (int q = 0; q < 20; q++) for (auto &x : candBy[cc][q]) if (!inter(x.po, w.po) && Iok(x.g, w.g, 0)) filt[cc][q].push_back(x); } }
        chosen.push_back(w); orin(used, w.po); dfs(b, covered | w.hmask, used); clr(used, w.po); chosen.pop_back(); }
}
int main(int argc, char **argv) { SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    if (argc < 3) { printf("usage\n"); return 1; }
    FILE *in = fopen(argv[1], "r"); string prefix = argv[2]; long long start = 0, end = 1LL << 60; if (argc >= 5) { start = atoll(argv[3]); end = atoll(argv[4]); } if (argc >= 6) noCanon = atoi(argv[5]) != 0; if (argc >= 7) verbose = true;
    long long done = start; { FILE *lg = fopen((prefix + ".log").c_str(), "r"); if (lg) { char buf[512]; while (fgets(buf, sizeof buf, lg)) { long long i; if (sscanf(buf, "seed %lld", &i) == 1) done = max(done, i + 1); } fclose(lg); } }
    FILE *lg = fopen((prefix + ".log").c_str(), "a"); fsol = fopen((prefix + ".sol").c_str(), "a");
    char line[4096]; long long no = -1; long long tot[4] = {0, 0, 0, 0};
    while (fgets(line, sizeof line, in)) { no++; if (no < done) continue; if (no >= end) break; seedNo = no;
        int p[20]; char *bar = strchr(line, '|'); if (!bar) continue; if (sscanf(line, "%d %d %d", &tw[0], &tw[1], &tw[2]) != 3) continue;
        { char *q = bar + 1; for (int i = 0; i < 20; i++) p[i] = strtol(q, &q, 10); }
        seedW.clear(); bool bad = false; M160 used = {0, 0, 0};
        for (int j = 0; j < 4; j++) { Walk w; for (int s = 0; s < 5; s++) w.g[s] = p[j * 5 + s]; w.hmask = 0; if (!poOf(w.g, w.po) || inter(w.po, used)) bad = true; orin(used, w.po); seedW.push_back(w); }
        for (int s = 0; s < 5 && !bad; s++) { int m = 0; for (int j = 0; j < 4; j++) m |= 1 << (seedW[j].g[s] / 5); if (m != 15) bad = true; }
        for (int j = 0; j < 4 && !bad; j++) { if (!Iok(seedW[j].g, seedW[j].g, 1)) bad = true; for (int k = 0; k < j; k++) if (!Iok(seedW[j].g, seedW[k].g, 0)) bad = true; }
        if (bad) { fprintf(lg, "seed %lld BADSEED\n", no); fflush(lg); continue; }
        memset(haveC, 0, sizeof haveC); long long nc[3] = {0, 0, 0};
        for (int b = 0; b < 3; b++) { int c = tw[b]; if (!haveC[c]) { gen(c); haveC[c] = true; } for (int q = 0; q < 20; q++) nc[b] += candBy[c][q].size(); }
        if (verbose) fprintf(stderr, "seed %lld cand %lld %lld %lld; by point:", no, nc[0], nc[1], nc[2]); if (verbose) { for (int q = 0; q < 20; q++) fprintf(stderr, " %d", (int)candBy[tw[0]][q].size()); fprintf(stderr, "\n"); }
        cntB[0] = cntB[1] = cntB[2] = cntB[3] = 0; nodes = 0; chosen.clear();
        dfs(0, 0, used);
        fprintf(lg, "seed %lld cand %lld %lld %lld blocks1 %lld blocks12 %lld full %lld nodes %lld\n", no, nc[0], nc[1], nc[2], cntB[1], cntB[2], cntB[3], nodes); fflush(lg);
        for (int i = 1; i < 4; i++) tot[i] += cntB[i]; }
    fprintf(lg, "RANGE %lld..%lld done: blocks1 %lld blocks12 %lld full %lld\n", start, end, tot[1], tot[2], tot[3]); fclose(lg); fclose(fsol);
    printf("blocks1 %lld blocks12 %lld full %lld\n", tot[1], tot[2], tot[3]); return 0; }

// frow2.cpp — complete a fat row from its S-block; second implementation (exact cover on the PO items, translation classes).
// Points of n_0: p = r*5 + x.  Walk G(s), s in Z5.  See frow.cpp for the conditions (PO), (S), (M), (I).
// Facts used: (PO) items and (I) are invariant under translating a single walk by u (x -> x+1).
// Stage A: choose 12 translation classes of walks (normalised x(G(0)) = 0), pairwise (I)-compatible, PO masks disjoint from the
//          seed and from each other, covering the 120 remaining PO items exactly.  Branch on the item with fewest live candidates.
// Stage B: split the 12 walks into 3 blocks (twists c_b) and choose translations so that in each block the 20 twisted points
//          H_j(s) = u^{c s} G_j(s) are distinct.  Block translation is gauge (first walk of a block keeps translation 0).
// Input lines:  c1 c2 c3 | 20 points (S-block) [more ignored]
// usage: frow4 seeds.txt prefix [start end [prune(1/0) [M R]]]   root split: branches with index = R mod M (frow4 = frow3 + root split, no verbose)
// old: frow3 seeds.txt prefix [start end [prune(1/0) [v]]]   (frow3 = frow2 + pruning by the profile multisets)     log: prefix.log (one line per seed, resumable), solutions: prefix.sol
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
static inline bool inter(const M160 &x, const M160 &y) { return ((x.a & y.a) | (x.b & y.b) | (x.c & y.c)) != 0; }
static inline void orin(M160 &x, const M160 &y) { x.a |= y.a; x.b |= y.b; x.c |= y.c; }
static inline bool setbit(M160 &x, int i) { u64 *w = i < 64 ? &x.a : i < 128 ? &x.b : &x.c; u64 m = 1ULL << (i & 63); if (*w & m) return false; *w |= m; return true; }
static inline bool getbit(const M160 &x, int i) { const u64 *w = i < 64 ? &x.a : i < 128 ? &x.b : &x.c; return (*w >> (i & 63)) & 1; }
struct Walk { signed char g[5]; M160 po; int prof[4]; int items[10]; };
static bool poOf(Walk &w) { w.po = {0, 0, 0}; int n = 0;
    for (int t = 1; t <= 2; t++) for (int s = 0; s < 5; s++) { int a = w.g[s], b = w.g[(s + 5 - t) % 5]; int id = (t - 1) * 80 + (a / 5) * 20 + (b / 5) * 5 + ((a - b) % 5 + 5) % 5; if (!setbit(w.po, id)) return false; w.items[n++] = id; }
    return true; }
static inline bool Iok(const signed char *g, const signed char *e, int a0) {
    for (int a = a0; a < 5; a++) { int mask = 0; for (int s = 0; s < 5; s++) { int p = g[s], q = e[(s + a) % 5]; if (p / 5 == q / 5) { int d = ((p - q) % 5 + 5) % 5; if (mask >> d & 1) return false; mask |= 1 << d; } } }
    return true; }
int tw[3]; bool verbose = false;
vector<Walk> seedW, cand; int N, NW;
vector<u64> compat;            // N x NW
vector<u64> itemC;             // 160 x NW
M160 seedPO;
long long nodes, solA, solB; int splitM = 1, splitR = 0; long long rootCnt = 0;
 FILE *fsol; long long seedNo;
int chosen[12]; long long lvl[13];
// ---------- stage B ----------
static bool distinctTw(const signed char *g, int c) { int m = 0; for (int s = 0; s < 5; s++) { int p = g[s]; int h = (p / 5) * 5 + ((p % 5 + c * s) % 5); if (m >> h & 1) return false; m |= 1 << h; } return true; }
static unsigned hmaskOf(const signed char *g, int c, int tr) { unsigned m = 0; for (int s = 0; s < 5; s++) { int p = g[s]; int h = (p / 5) * 5 + ((p % 5 + c * s + tr) % 5); m |= 1u << h; } return m; }
int blk[12], trn[12];
static long long placeBlock(int b, unsigned usedW);
static long long fillBlock(int b, unsigned usedW, unsigned cov, int k, int last) {
    if (k == 4) { if (cov != 0xFFFFF) return 0; return placeBlock(b + 1, usedW); }
    long long n = 0; int c = tw[b];
    for (int i = last + 1; i < 12; i++) { if (usedW >> i & 1) continue; const Walk &w = cand[chosen[i]];
        for (int tr = 0; tr < 5; tr++) { unsigned m = hmaskOf(w.g, c, tr); if (__builtin_popcount(m) != 5 || (m & cov)) continue; blk[i] = b; trn[i] = tr; n += fillBlock(b, usedW | 1u << i, cov | m, k + 1, i); } }
    return n; }
static long long placeBlock(int b, unsigned usedW) {
    if (b == 3) { solB++; fprintf(fsol, "%lld |", seedNo); for (auto &w : seedW) for (int s = 0; s < 5; s++) fprintf(fsol, " %d", w.g[s]);
        for (int bb = 0; bb < 3; bb++) for (int i = 0; i < 12; i++) if (blk[i] == bb) for (int s = 0; s < 5; s++) { int p = cand[chosen[i]].g[s]; fprintf(fsol, " %d", (p / 5) * 5 + (p % 5 + trn[i]) % 5); }
        fprintf(fsol, "\n"); fflush(fsol); return 1; }
    long long n = 0; int c = tw[b];
    // first walk of the block: translation 0 (gauge).  If an earlier block has the same twist, its first walk index must be smaller.
    int lo = -1; for (int bb = 0; bb < b; bb++) if (tw[bb] == c) { for (int i = 0; i < 12; i++) if (blk[i] == bb) { lo = max(lo, i); break; } }
    for (int i = 0; i < 12; i++) { if (usedW >> i & 1) continue;
        if (i > lo) { const Walk &w = cand[chosen[i]]; unsigned m = hmaskOf(w.g, c, 0); if (__builtin_popcount(m) == 5) { blk[i] = b; trn[i] = 0; n += fillBlock(b, usedW | 1u << i, m, 1, i); blk[i] = -1; } }
        break; }      // the first walk of the block is the lowest unused index if twists are all equal; otherwise handled below
    return n; }
static long long stageB() {
    // general twists: try every assignment; to keep it simple and correct, brute force over the first-walk choice when twists differ
    bool allEq = tw[0] == tw[1] && tw[1] == tw[2];
    memset(blk, -1, sizeof blk);
    if (allEq) return placeBlock(0, 0);
    // twists differ: enumerate ordered partitions directly
    long long n = 0; int idx[12];
    for (int m0 = 0; m0 < 4096; m0++) { if (__builtin_popcount(m0) != 4) continue;
        for (int m1 = 0; m1 < 4096; m1++) { if ((m1 & m0) || __builtin_popcount(m1) != 4) continue; int m2 = 4095 & ~(m0 | m1);
            if (tw[0] == tw[1] && m0 > m1) continue; if (tw[1] == tw[2] && m1 > m2) continue; if (tw[0] == tw[2] && m0 > m2) continue;
            int ms[3] = {m0, m1, m2}; long long ways = 1; int tsel[12];
            for (int b = 0; b < 3 && ways; b++) { int k = 0; for (int i = 0; i < 12; i++) if (ms[b] >> i & 1) idx[k++] = i;
                long long wb = 0; int c = tw[b]; unsigned h0 = hmaskOf(cand[chosen[idx[0]]].g, c, 0); if (__builtin_popcount(h0) != 5) { ways = 0; break; }
                for (int t = 0; t < 125; t++) { int t1 = t % 5, t2 = t / 5 % 5, t3 = t / 25; unsigned a = hmaskOf(cand[chosen[idx[1]]].g, c, t1), bq = hmaskOf(cand[chosen[idx[2]]].g, c, t2), d = hmaskOf(cand[chosen[idx[3]]].g, c, t3);
                    if ((h0 | a | bq | d) == 0xFFFFF) { wb++; tsel[idx[0]] = 0; tsel[idx[1]] = t1; tsel[idx[2]] = t2; tsel[idx[3]] = t3; } }
                ways *= wb; }
            if (ways) { n += ways; solB += ways; fprintf(fsol, "%lld |", seedNo); for (auto &w : seedW) for (int s = 0; s < 5; s++) fprintf(fsol, " %d", w.g[s]);
                for (int b = 0; b < 3; b++) for (int i = 0; i < 12; i++) if (ms[b] >> i & 1) for (int s = 0; s < 5; s++) { int p = cand[chosen[i]].g[s]; fprintf(fsol, " %d", (p / 5) * 5 + (p % 5 + tsel[i]) % 5); }
                fprintf(fsol, " | ways %lld\n", ways); fflush(fsol); } } }
    return n; }
// ---------- profile multisets (orbit-size equation of the fat row) ----------
// column profile of a walk = number of its points in each class.  For the 12 M-walks:  sum c c^T = 20I + 20J - A00 A00^T,
// and the 12 profiles split into 3 blocks of 4 with class sums (5,5,5,5).
#include <map>
#include <array>
int comps[56][4], nComp = 0; int compIdx[5][5][5][5];
typedef array<unsigned char, 56> MS;
vector<MS> msList; bool usePrune = true;
map<array<int, 16>, vector<MS>> msCache;
static int msRem[16], msRs[4]; static int msChosen[12];
static bool msPartition() { int *c = msChosen;
    for (int a = 1; a < 12; a++) for (int b = a + 1; b < 12; b++) for (int d = b + 1; d < 12; d++) {
        bool ok = true; for (int r = 0; r < 4; r++) if (comps[c[0]][r] + comps[c[a]][r] + comps[c[b]][r] + comps[c[d]][r] != 5) { ok = false; break; } if (!ok) continue;
        int rest[8], k = 0; for (int i = 1; i < 12; i++) if (i != a && i != b && i != d) rest[k++] = i;
        for (int e = 1; e < 8; e++) for (int f = e + 1; f < 8; f++) for (int g = f + 1; g < 8; g++) {
            bool ok2 = true; for (int r = 0; r < 4; r++) if (comps[c[rest[0]]][r] + comps[c[rest[e]]][r] + comps[c[rest[f]]][r] + comps[c[rest[g]]][r] != 5) { ok2 = false; break; }
            if (ok2) return true; } }
    return false; }
static void msDfs(int i0, int k, vector<MS> &out) {
    if (k == 0) { for (int j = 0; j < 16; j++) if (msRem[j]) return; if (!msPartition()) return; MS m; m.fill(0); for (int j = 0; j < 12; j++) m[msChosen[j]]++; out.push_back(m); return; }
    for (int r = 0; r < 4; r++) { int q = msRem[5 * r], sm = msRs[r]; if (sm * sm > q * k || q > 4 * sm) return;
        for (int t = r + 1; t < 4; t++) { int o = msRem[4 * r + t]; if (o * o > q * msRem[5 * t]) return; } }
    for (int i = i0; i < nComp; i++) { const int *c = comps[i]; bool ok = true;
        for (int r = 0; r < 4 && ok; r++) { if (msRs[r] < c[r]) ok = false; for (int q = r; q < 4; q++) if (msRem[4 * r + q] < c[r] * c[q]) { ok = false; break; } }
        if (!ok) continue;
        for (int r = 0; r < 4; r++) { msRs[r] -= c[r]; for (int q = 0; q < 4; q++) msRem[4 * r + q] -= c[r] * c[q]; }
        msChosen[12 - k] = i; msDfs(i, k - 1, out);
        for (int r = 0; r < 4; r++) { msRs[r] += c[r]; for (int q = 0; q < 4; q++) msRem[4 * r + q] += c[r] * c[q]; } }
}
static void msSetup() {
    if (!nComp) { for (int a = 0; a < 5; a++) for (int b = 0; b < 5; b++) for (int c = 0; c < 5; c++) for (int d = 0; d < 5; d++) { compIdx[a][b][c][d] = -1; if (a + b + c + d == 5) { comps[nComp][0] = a; comps[nComp][1] = b; comps[nComp][2] = c; comps[nComp][3] = d; compIdx[a][b][c][d] = nComp++; } } }
    array<int, 16> A; A.fill(0); for (int b = 0; b < 4; b++) for (int s = 0; s < 5; s++) A[(seedW[b].g[s] / 5) * 4 + b]++;
    auto it = msCache.find(A); if (it != msCache.end()) { msList = it->second; return; }
    for (int r = 0; r < 4; r++) { msRs[r] = 15; for (int q = 0; q < 4; q++) { int g = 0; for (int b = 0; b < 4; b++) g += A[4 * r + b] * A[4 * q + b]; msRem[4 * r + q] = (r == q ? 40 : 20) - g; } }
    msList.clear(); msDfs(0, 12, msList); if (verbose) fprintf(stderr, "multisets %d\n", (int)msList.size()); if (msCache.size() < 2000) msCache[A] = msList; }
vector<u64> profC;             // 56 x NW
vector<int> candQ;
// ---------- stage A ----------
static void dfs(int depth, const M160 &covered, const u64 *alive0, const int *prof, const unsigned char *cnt, const vector<int> &live) {
    nodes++; lvl[depth]++;
    if (verbose && (nodes & 0xFFFFF) == 0) { fprintf(stderr, "   lvl:"); for (int i = 0; i < 13; i++) fprintf(stderr, " %lld", lvl[i]); fprintf(stderr, "  A %lld B %lld\n", solA, solB); }
    if (depth == 12) { solA++; stageB(); return; }
    vector<u64> al(alive0, alive0 + NW); const u64 *alive = al.data();
    if (usePrune && (depth == 0 || live.size() <= 64)) { u64 allowed = 0; for (int m : live) { const MS &M = msList[m]; for (int q = 0; q < 56; q++) if (M[q] > cnt[q]) allowed |= 1ULL << q; }
        for (int q = 0; q < 56; q++) if (!(allowed >> q & 1)) { const u64 *pc = &profC[(size_t)q * NW]; for (int w = 0; w < NW; w++) al[w] &= ~pc[w]; } }
    int best = -1, bestn = 1 << 30;
    for (int it = 0; it < 160; it++) { if (getbit(covered, it)) continue; const u64 *ic = &itemC[(size_t)it * NW]; int n = 0; for (int w = 0; w < NW && n < bestn; w++) n += __builtin_popcountll(ic[w] & alive[w]); if (n < bestn) { bestn = n; best = it; if (n == 0) return; } }
    const u64 *ic = &itemC[(size_t)best * NW];
    vector<u64> na(NW); vector<int> nl; unsigned char nc[56]; memcpy(nc, cnt, 56);
    for (int w = 0; w < NW; w++) { u64 m = ic[w] & alive[w];
        while (m) { int i = w * 64 + __builtin_ctzll(m); m &= m - 1; const Walk &c = cand[i];
            if (depth == 0 && splitM > 1) { if (rootCnt++ % splitM != splitR) continue; }
            int np[4]; bool ok = true; for (int r = 0; r < 4; r++) { np[r] = prof[r] + c.prof[r]; if (np[r] > 15) ok = false; } if (!ok) continue;
            int q = candQ[i]; nl.clear();
            if (usePrune) { for (int mm : live) if (msList[mm][q] > cnt[q]) nl.push_back(mm); if (nl.empty()) continue; }
            const u64 *cp = &compat[(size_t)i * NW]; for (int k = 0; k < NW; k++) na[k] = alive[k] & cp[k];
            M160 cv = covered; orin(cv, c.po); chosen[depth] = i; nc[q]++; dfs(depth + 1, cv, na.data(), np, nc, nl); nc[q]--; } }
}
int main(int argc, char **argv) { SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    if (argc < 3) { printf("usage\n"); return 1; }
    FILE *in = fopen(argv[1], "r"); if (!in) { printf("no input\n"); return 1; } string prefix = argv[2]; long long start = 0, end = 1LL << 60; if (argc >= 5) { start = atoll(argv[3]); end = atoll(argv[4]); } if (argc >= 6) usePrune = atoi(argv[5]) != 0; if (argc >= 8) { splitM = atoi(argv[6]); splitR = atoi(argv[7]); }
    long long done = start; { FILE *lg = fopen((prefix + ".log").c_str(), "r"); if (lg) { char buf[512]; while (fgets(buf, sizeof buf, lg)) { long long i; if (sscanf(buf, "seed %lld", &i) == 1) done = max(done, i + 1); } fclose(lg); } }
    FILE *lg = fopen((prefix + ".log").c_str(), "a"); fsol = fopen((prefix + ".sol").c_str(), "a");
    char line[4096]; long long no = -1; long long totA = 0, totB = 0, totN = 0;
    while (fgets(line, sizeof line, in)) { no++; if (no < done) continue; if (no >= end) break; seedNo = no;
        int p[20]; char *bar = strchr(line, '|'); if (!bar) continue; if (sscanf(line, "%d %d %d", &tw[0], &tw[1], &tw[2]) != 3) continue;
        { char *q = bar + 1; for (int i = 0; i < 20; i++) p[i] = strtol(q, &q, 10); }
        seedW.clear(); bool bad = false; seedPO = {0, 0, 0};
        for (int j = 0; j < 4; j++) { Walk w; for (int s = 0; s < 5; s++) w.g[s] = p[j * 5 + s]; if (!poOf(w) || inter(w.po, seedPO)) bad = true; orin(seedPO, w.po); seedW.push_back(w); }
        for (int s = 0; s < 5 && !bad; s++) { int m = 0; for (int j = 0; j < 4; j++) m |= 1 << (seedW[j].g[s] / 5); if (m != 15) bad = true; }
        for (int j = 0; j < 4 && !bad; j++) { if (!Iok(seedW[j].g, seedW[j].g, 1)) bad = true; for (int k = 0; k < j; k++) if (!Iok(seedW[j].g, seedW[k].g, 0)) bad = true; }
        if (bad) { fprintf(lg, "seed %lld BADSEED\n", no); fflush(lg); continue; }
        msSetup();
        // candidates: translation classes, x(G(0)) = 0
        cand.clear(); int G[5];
        for (int r0 = 0; r0 < 4; r0++) { G[0] = r0 * 5; for (G[1] = 0; G[1] < 20; G[1]++) for (G[2] = 0; G[2] < 20; G[2]++) for (G[3] = 0; G[3] < 20; G[3]++) for (G[4] = 0; G[4] < 20; G[4]++) {
            Walk w; for (int s = 0; s < 5; s++) w.g[s] = G[s];
            { bool mn = true; for (int k = 1; k < 5 && mn; k++) { int x0 = G[k] % 5; for (int s = 0; s < 5; s++) { int p = G[(s + k) % 5]; int q = (p / 5) * 5 + (p % 5 + 5 - x0) % 5; if (q < G[s]) { mn = false; break; } if (q > G[s]) break; } } if (!mn) continue; }   // rotation of a walk is gauge too
            bool anyTw = false; for (int b = 0; b < 3; b++) if (distinctTw(w.g, tw[b])) anyTw = true; if (!anyTw) continue;
            if (!poOf(w) || inter(w.po, seedPO)) continue; if (!Iok(w.g, w.g, 1)) continue;
            bool ok = true; for (auto &e : seedW) if (!Iok(w.g, e.g, 0)) { ok = false; break; } if (!ok) continue;
            memset(w.prof, 0, sizeof w.prof); for (int s = 0; s < 5; s++) w.prof[G[s] / 5]++;
            cand.push_back(w); } }
        N = (int)cand.size(); NW = (N + 63) / 64; if (NW == 0) NW = 1;
        compat.assign((size_t)N * NW, 0); itemC.assign((size_t)160 * NW, 0);
        for (int i = 0; i < N; i++) { for (int k = 0; k < 10; k++) itemC[(size_t)cand[i].items[k] * NW + i / 64] |= 1ULL << (i & 63);
            for (int j = i + 1; j < N; j++) if (!inter(cand[i].po, cand[j].po) && Iok(cand[i].g, cand[j].g, 0)) { compat[(size_t)i * NW + j / 64] |= 1ULL << (j & 63); compat[(size_t)j * NW + i / 64] |= 1ULL << (i & 63); } }
        profC.assign((size_t)56 * NW, 0); candQ.assign(N, 0);
        for (int i = 0; i < N; i++) { int *pf = cand[i].prof; int q = (pf[0] < 5 && pf[1] < 5 && pf[2] < 5 && pf[3] < 5) ? compIdx[pf[0]][pf[1]][pf[2]][pf[3]] : -1; if (q < 0) { q = 0; fprintf(stderr, "profile with entry 5?\n"); } candQ[i] = q; profC[(size_t)q * NW + i / 64] |= 1ULL << (i & 63); }
        vector<u64> alive(NW, 0); for (int i = 0; i < N; i++) alive[i / 64] |= 1ULL << (i & 63);
        nodes = solA = solB = 0; rootCnt = 0; memset(lvl, 0, sizeof lvl); int prof0[4] = {0, 0, 0, 0};
        if (verbose) fprintf(stderr, "seed %lld cand %d\n", no, N);
        unsigned char cnt0[56]; memset(cnt0, 0, 56); vector<int> live0; for (int m = 0; m < (int)msList.size(); m++) live0.push_back(m);
        if (!usePrune || !msList.empty()) dfs(0, seedPO, alive.data(), prof0, cnt0, live0);
        fprintf(lg, "seed %lld cand %d nodes %lld stageA %lld full %lld ms %d split %d/%d\n", no, N, nodes, solA, solB, usePrune ? (int)msList.size() : -1, splitR, splitM); fflush(lg);
        totA += solA; totB += solB; totN += nodes; }
    fprintf(lg, "RANGE %lld..%lld done: nodes %lld stageA %lld full %lld\n", start, end, totN, totA, totB); fclose(lg); fclose(fsol);
    printf("nodes %lld stageA %lld full %lld\n", totN, totA, totB); return 0; }

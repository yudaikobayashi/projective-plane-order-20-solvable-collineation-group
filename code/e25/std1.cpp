// std1.cpp — quotient by an elation group U: array of bijections (values in S4) with a cyclic group Z_h
// acting freely on the lines through c and on the points of l.   (Theorem E25, notes/e25.md)
//
// Model.  B orbits of lines through c (rows a), B orbits of points of l (column blocks b), 4 classes per line.
//   s^a_b(k) in S4 (k in Z_h):  class i of m_a  is incident with class  s^a_b(k)(i)  at the point g^k R_b.
//   Condition for (a,u) != (a',0):   #{(b,k) : s^a_b(k)(i) = s^{a'}_b(k-u)(i')} = lam   for all i, i'.
//
// Modes:
//   std1 rows1 h lam out.txt            (B = 4)  all rows 1 up to symmetry (self conditions only)
//   std1 ext h B lam rowsfile start end prefix    for each line of rowsfile (t rows already chosen):
//                                        all new classes f, and all new rows made of 4 disjoint f's
//   rows file line:  t  then t*B*h permutation indices (0..23, lexicographic order of S4), row by row, block by block, k = 0..h-1
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <unordered_map>
#include <unordered_set>
#include <string>
#include <array>
#include <windows.h>
using namespace std;
typedef unsigned long long u64;
typedef unsigned __int128 u128;

int P[24][4], MUL[24][24], INV[24];
static void initperm() {
    int p[4] = {0, 1, 2, 3}, n = 0;
    do { for (int i = 0; i < 4; i++) P[n][i] = p[i]; n++; } while (next_permutation(p, p + 4));
    auto idx = [&](int *q) { for (int t = 0; t < 24; t++) if (!memcmp(P[t], q, sizeof(int) * 4)) return t; return -1; };
    for (int a = 0; a < 24; a++) for (int b = 0; b < 24; b++) { int q[4]; for (int i = 0; i < 4; i++) q[i] = P[a][P[b][i]]; MUL[a][b] = idx(q); }
    for (int a = 0; a < 24; a++) for (int b = 0; b < 24; b++) if (MUL[a][b] == 0) INV[a] = b;
}

// ---------------------------------------------------------------- rows1
int H, LAM;
struct K2 { u64 a, b; bool operator==(const K2 &o) const { return a == o.a && b == o.b; } };
struct K2h { size_t operator()(const K2 &k) const { u64 x = k.a * 0x9E3779B97F4A7C15ULL ^ (k.b + 0x7F4A7C15ULL) * 0xC2B2AE3D27D4EB4FULL; return x ^ (x >> 29); } };

static void decode(int code, int *s) { s[0] = 0; for (int k = 1; k < H; k++) { s[k] = code % 24; code /= 24; } }
static int encode(const int *s) { int c = 0; for (int k = H - 1; k >= 1; k--) c = c * 24 + s[k]; return c; }
static K2 keyof(const int *s) {
    K2 r = {0, 0};
    for (int u = 1; u <= H / 2 && u <= 2; u++) {
        u64 w = 0;
        for (int k = 0; k < H; k++) { int k2 = ((k - u) % H + H) % H; for (int i = 0; i < 4; i++) { int j = P[s[k]][i]; int i2 = P[INV[s[k2]]][j]; w += 1ULL << (4 * (i * 4 + i2)); } }
        if (u == 1) r.a = w; else r.b = w;
    }
    return r;
}
static inline bool fieldsLE(u64 w, int lam) { return ((w + (u64)(7 - lam) * 0x1111111111111111ULL) & 0x8888888888888888ULL) == 0; }

static int rows1(int argc, char **argv) {
    H = atoi(argv[2]); LAM = atoi(argv[3]); const char *outname = argv[4];
    if (H / 2 > 2) { printf("h too large\n"); return 1; }
    int ns = 1; for (int k = 1; k < H; k++) ns *= 24;
    vector<int> units; for (int r = 1; r < H; r++) { int g = r, a = H; while (a) { int t = g % a; g = a; a = t; } if (g == 1) units.push_back(r); }
    int NG = 24 * (int)units.size();
    // shift-canonical form
    vector<int> scan(ns), ssize(ns);
    for (int c = 0; c < ns; c++) {
        int s[8], t[8]; decode(c, s); int best = c; vector<int> im;
        for (int sh = 0; sh < H; sh++) { for (int k = 0; k < H; k++) t[k] = MUL[INV[s[sh]]][s[(k + sh) % H]]; int e = encode(t); im.push_back(e); best = min(best, e); }
        sort(im.begin(), im.end()); im.erase(unique(im.begin(), im.end()), im.end());
        scan[c] = best; ssize[c] = (int)im.size();
    }
    // gauge images of states:  s'(k) = rho^-1 s(r k) rho, then shift-canonical
    vector<vector<int>> tr(NG, vector<int>(ns));
    for (int gi = 0; gi < NG; gi++) { int rho = gi % 24, r = units[gi / 24];
        for (int c = 0; c < ns; c++) { int s[8], t[8]; decode(c, s); for (int k = 0; k < H; k++) t[k] = MUL[INV[rho]][MUL[s[(r * k) % H]][rho]]; tr[gi][c] = scan[encode(t)]; } }
    // keys
    unordered_map<K2, int, K2h> kid; vector<K2> keys; vector<int> keyOfState(ns); vector<long long> mult; vector<vector<int>> scStates;
    for (int c = 0; c < ns; c++) { int s[8]; decode(c, s); K2 k = keyof(s); auto it = kid.find(k); int id;
        if (it == kid.end()) { id = (int)keys.size(); kid[k] = id; keys.push_back(k); mult.push_back(0); scStates.push_back({}); } else id = it->second;
        keyOfState[c] = id; mult[id]++; if (scan[c] == c) scStates[id].push_back(c); }
    int K = (int)keys.size();
    printf("h=%d lam=%d states=%d keys=%d\n", H, LAM, ns, K); fflush(stdout);
    // classes of keys under the gauge group
    vector<int> rep(K, -1), csize(K, 0);
    for (int k = 0; k < K; k++) if (rep[k] < 0) { vector<int> orb; int c0 = scStates[k][0];
        for (int gi = 0; gi < NG; gi++) orb.push_back(keyOfState[tr[gi][c0]]);
        sort(orb.begin(), orb.end()); orb.erase(unique(orb.begin(), orb.end()), orb.end());
        for (int x : orb) { rep[x] = orb[0]; } csize[orb[0]] = (int)orb.size(); }
    int nrep = 0; for (int k = 0; k < K; k++) if (rep[k] == k) nrep++;
    printf("key classes=%d\n", nrep); fflush(stdout);
    // e-vector (3 entries of A_1), bucket lists
    auto ev = [&](int k, int *e) { u64 w = keys[k].a; e[0] = w & 15; e[1] = (w >> 4) & 15; e[2] = (w >> 16) & 15; };
    int E = LAM + 1; auto eidx = [&](int *e) { return (e[0] * E + e[1]) * E + e[2]; };
    vector<vector<int>> byE(E * E * E), repByE(E * E * E);
    for (int k = 0; k < K; k++) { int e[3]; ev(k, e); if (e[0] > LAM || e[1] > LAM || e[2] > LAM) continue; if (!fieldsLE(keys[k].a, LAM) || !fieldsLE(keys[k].b, LAM)) continue; byE[eidx(e)].push_back(k); if (rep[k] == k) repByE[eidx(e)].push_back(k); }
    u64 TA = (u64)LAM * 0x1111111111111111ULL, TB = (H / 2 >= 2) ? TA : 0;
    struct LE { u64 a, b; int r, k2; };
    unsigned __int128 Nnorm = 0; long long nmatch = 0, probes = 0;
    unordered_set<string> canon; vector<array<int, 4>> canonList; unsigned __int128 orbsum = 0;
    auto canonRow = [&](const int *st, array<int, 4> &best, long long &orb) {
        vector<array<int, 4>> ims;
        for (int gi = 0; gi < NG; gi++) { array<int, 4> t; for (int b = 0; b < 4; b++) t[b] = tr[gi][st[b]]; sort(t.begin(), t.end()); ims.push_back(t); }
        sort(ims.begin(), ims.end()); ims.erase(unique(ims.begin(), ims.end()), ims.end()); best = ims[0];
        long long perms = 24; for (int b = 0; b < 4;) { int e = b; while (e < 4 && best[e] == best[b]) e++; long long f = 1; for (int x = 2; x <= e - b; x++) f *= x; perms /= f; b = e; }
        long long sh = 1; for (int b = 0; b < 4; b++) sh *= ssize[best[b]];
        orb = (long long)ims.size() * perms * sh;
    };
    int v0lo = 0, v0hi = LAM; if (argc >= 7) { v0lo = atoi(argv[5]); v0hi = atoi(argv[6]); }
    vector<long long> orbList;
    for (int v0 = v0lo; v0 <= v0hi; v0++) for (int v1 = 0; v1 <= LAM; v1++) for (int v2 = 0; v2 <= LAM; v2++) {
        // left entries with e(r)+e(k2) = v
        vector<LE> left; int v[3] = {v0, v1, v2};
        for (int a0 = 0; a0 <= v0; a0++) for (int a1 = 0; a1 <= v1; a1++) for (int a2 = 0; a2 <= v2; a2++) {
            int ea[3] = {a0, a1, a2}, eb[3] = {v0 - a0, v1 - a1, v2 - a2};
            for (int r : repByE[eidx(ea)]) for (int k2 : byE[eidx(eb)]) { u64 a = keys[r].a + keys[k2].a, b = keys[r].b + keys[k2].b; if (!fieldsLE(a, LAM) || !fieldsLE(b, LAM)) continue; left.push_back({a, b, r, k2}); } }
        if (left.empty()) continue;
        size_t cap = 16; while (cap < left.size() * 2 + 2) cap <<= 1; vector<int> tab(cap, -1);
        auto hsh = [&](u64 a, u64 b) { u64 x = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x165667B19E3779F9ULL) * 0xC2B2AE3D27D4EB4FULL; x ^= x >> 31; return (size_t)(x & (cap - 1)); };
        for (int i = 0; i < (int)left.size(); i++) { size_t p = hsh(left[i].a, left[i].b); while (tab[p] >= 0) p = (p + 1) & (cap - 1); tab[p] = i; }
        int w[3] = {LAM - v[0], LAM - v[1], LAM - v[2]};
        for (int a0 = 0; a0 <= w[0]; a0++) for (int a1 = 0; a1 <= w[1]; a1++) for (int a2 = 0; a2 <= w[2]; a2++) {
            int ea[3] = {a0, a1, a2}, eb[3] = {w[0] - a0, w[1] - a1, w[2] - a2};
            const vector<int> &L3 = byE[eidx(ea)], &L4 = byE[eidx(eb)];
            for (int k3 : L3) for (int k4 : L4) {
                u64 a = keys[k3].a + keys[k4].a, b = keys[k3].b + keys[k4].b; probes++;
                if (!fieldsLE(a, LAM) || !fieldsLE(b, LAM)) continue;
                u64 ta = TA - a, tb = TB - b; size_t p = hsh(ta, tb);
                while (tab[p] >= 0) { const LE &le = left[tab[p]];
                    if (le.a == ta && le.b == tb) {
                        Nnorm += (unsigned __int128)csize[le.r] * mult[le.r] * mult[le.k2] * mult[k3] * mult[k4];
                        // output restricted: classes of k2,k3,k4 >= r, k2 <= k3 <= k4
                        if (rep[le.k2] >= le.r && rep[k3] >= le.r && rep[k4] >= le.r && le.k2 <= k3 && k3 <= k4) {
                            nmatch++;
                            int ks[4] = {le.r, le.k2, k3, k4}, st[4];
                            for (int x0 : scStates[ks[0]]) for (int x1 : scStates[ks[1]]) for (int x2 : scStates[ks[2]]) for (int x3 : scStates[ks[3]]) {
                                st[0] = x0; st[1] = x1; st[2] = x2; st[3] = x3; array<int, 4> best; long long orb; canonRow(st, best, orb);
                                string key((const char *)best.data(), sizeof(int) * 4);
                                if (canon.insert(key).second) { canonList.push_back(best); orbList.push_back(orb); orbsum += orb; } } } }
                    p = (p + 1) & (cap - 1); } } }
    }
    printf("probes=%lld key-quadruples(restricted)=%lld\n", probes, nmatch);
    printf("rows1 normalised (s_b(0)=id, ordered blocks): %.0f\n", (double)Nnorm);
    printf("canonical rows1: %zu, sum of orbit sizes: %.0f  %s\n", canonList.size(), (double)orbsum, (orbsum == Nnorm) ? "MATCH" : "MISMATCH");
    printf("PART v0 %d..%d Nnorm_part %.0f\n", v0lo, v0hi, (double)Nnorm);
    { vector<int> ord(canonList.size()); for (size_t i = 0; i < ord.size(); i++) ord[i] = (int)i; sort(ord.begin(), ord.end(), [&](int x, int y) { return canonList[x] < canonList[y]; });
      vector<array<int, 4>> c2; vector<long long> o2; for (int i : ord) { c2.push_back(canonList[i]); o2.push_back(orbList[i]); } canonList = c2; orbList = o2; }
    { FILE *fo = fopen((string(outname) + ".orb").c_str(), "w"); for (long long o : orbList) fprintf(fo, "%lld\n", o); fclose(fo); }
    FILE *f = fopen(outname, "w");
    for (auto &r : canonList) { fprintf(f, "1"); for (int b = 0; b < 4; b++) { int s[8]; decode(r[b], s); for (int k = 0; k < H; k++) fprintf(f, " %d", s[k]); } fprintf(f, "\n"); }
    fclose(f);
    return 0;
}

// ---------------------------------------------------------------- ext
static int ext(int argc, char **argv) {
    H = atoi(argv[2]); int B = atoi(argv[3]); LAM = atoi(argv[4]); const char *rowsfile = argv[5];
    long long start = atoll(argv[6]), end = atoll(argv[7]); string prefix = argv[8];
    int np = B * H, half = np / 2, nR = np - half;
    FILE *in = fopen(rowsfile, "r"); if (!in) { printf("no rows file\n"); return 1; }
    vector<vector<int>> items; { int t; while (fscanf(in, "%d", &t) == 1) { vector<int> v(1 + t * np); v[0] = t; for (int i = 0; i < t * np; i++) if (fscanf(in, "%d", &v[1 + i]) != 1) { printf("bad file\n"); return 1; } items.push_back(v); } fclose(in); }
    if (end > (long long)items.size()) end = items.size();
    // resume
    long long done = start; { FILE *lg = fopen((prefix + ".log").c_str(), "r"); if (lg) { char buf[512]; while (fgets(buf, sizeof buf, lg)) { long long i; if (sscanf(buf, "item %lld", &i) == 1) done = max(done, i + 1); } fclose(lg); } }
    FILE *lg = fopen((prefix + ".log").c_str(), "a"), *sol = fopen((prefix + ".sol").c_str(), "a"), *ff = fopen((prefix + ".fcount").c_str(), "a");
    size_t cap = 1; while (cap < ((size_t)1 << (2 * half)) * 2) cap <<= 1;
    vector<u128> tkey(cap); vector<int> tval(cap);
    long long totF = 0, tot4 = 0, totRows = 0;
    for (long long it = done; it < end; it++) {
        const vector<int> &v = items[it]; int t = v[0]; int nf = t * H * 3; if (nf > 32) { printf("too many fields\n"); return 1; }
        // F(a,u,i)(b,k) = s^a_b(k+u)(i);  field (a*H+u)*3+i  for i<3
        vector<array<u128, 4>> inc(np);
        auto S = [&](int a, int b, int k) { return v[1 + (a * B + b) * H + ((k % H) + H) % H]; };
        for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) { int pos = b * H + k; for (int j = 0; j < 4; j++) { u128 w = 0; for (int a = 0; a < t; a++) for (int u = 0; u < H; u++) { int i = P[INV[S(a, b, k + u)]][j]; if (i < 3) w += (u128)1 << (4 * ((a * H + u) * 3 + i)); } inc[pos][j] = w; } }
        u128 ones = 0; for (int f = 0; f < nf; f++) ones |= (u128)1 << (4 * f);
        u128 target = ones * (unsigned)LAM, addc = ones * (unsigned)(7 - LAM), hi = ones * 8u;
        fill(tval.begin(), tval.end(), -1);
        auto hsh = [&](u128 x) { u64 a = (u64)x, b = (u64)(x >> 64); u64 z = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x165667B19E3779F9ULL) * 0xC2B2AE3D27D4EB4FULL; z ^= z >> 29; z *= 0xBF58476D1CE4E5B9ULL; z ^= z >> 32; return (size_t)(z & (cap - 1)); };
        // left half: positions 0..half-1
        { vector<u128> st(half + 1); vector<int> ch(half, 0); st[0] = 0; int d = 0; ch[0] = -1;
          while (d >= 0) { ch[d]++; if (ch[d] == 4) { d--; continue; } u128 s = st[d] + inc[d][ch[d]];
              if (d + 1 == half) { if (((s + addc) & hi) == 0) { int code = 0; for (int x = 0; x < half; x++) code |= ch[x] << (2 * x); size_t p = hsh(s); while (tval[p] >= 0) p = (p + 1) & (cap - 1); tval[p] = code; tkey[p] = s; } }
              else { st[d + 1] = s; d++; ch[d] = -1; } } }
        vector<vector<signed char>> fs;
        { vector<u128> st(nR + 1); vector<int> ch(nR, 0); st[0] = 0; int d = 0; ch[0] = -1;
          while (d >= 0) { ch[d]++; if (ch[d] == 4) { d--; continue; } u128 s = st[d] + inc[half + d][ch[d]];
              if (d + 1 == nR) { if (((s + addc) & hi) == 0) { u128 need = target - s; size_t p = hsh(need);
                      while (tval[p] >= 0) { if (tkey[p] == need) { vector<signed char> f(np); int code = tval[p]; for (int x = 0; x < half; x++) f[x] = (code >> (2 * x)) & 3; for (int x = 0; x < nR; x++) f[half + x] = ch[x];
                              // full verification from the definition
                              bool ok = true; for (int a = 0; a < t && ok; a++) for (int u = 0; u < H && ok; u++) { int cnt[4] = {0, 0, 0, 0}; for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) cnt[P[INV[S(a, b, k + u)]][f[b * H + k]]]++; for (int i = 0; i < 4; i++) if (cnt[i] != LAM) ok = false; }
                              if (!ok) { printf("VERIFY FAILED item %lld\n", it); return 2; }
                              fs.push_back(f); }
                          p = (p + 1) & (cap - 1); } } }
              else { st[d + 1] = s; d++; ch[d] = -1; } } }
        int nfs = (int)fs.size();
        // self-correlation of a single f:  #{pos: f(b,k) = f(b,k-u)} = lam for u != 0 ; mark
        auto corr = [&](const vector<signed char> &f, const vector<signed char> &g, int u) { int c = 0; for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) if (f[b * H + k] == g[b * H + ((k - u) % H + H) % H]) c++; return c; };
        vector<char> selfok(nfs, 1); int nself = 0;
        for (int x = 0; x < nfs; x++) { for (int u = 1; u < H; u++) if (corr(fs[x], fs[x], u) != LAM) selfok[x] = 0; nself += selfok[x]; }
        // rows: 4 pairwise disjoint f's (all self-ok) with cross-correlation lam for all u != 0
        vector<int> cand; for (int x = 0; x < nfs; x++) if (selfok[x]) cand.push_back(x);
        int nc = (int)cand.size(); vector<vector<char>> adj(nc, vector<char>(nc, 0)); long long n4 = 0, nrows = 0;
        for (int x = 0; x < nc; x++) for (int y = x + 1; y < nc; y++) { bool dj = true; for (int p = 0; p < np && dj; p++) if (fs[cand[x]][p] == fs[cand[y]][p]) dj = false;
            if (dj) { bool ok = true; for (int u = 1; u < H && ok; u++) if (corr(fs[cand[x]], fs[cand[y]], u) != LAM) ok = false; if (ok) adj[x][y] = adj[y][x] = 1; } }
        for (int a = 0; a < nc; a++) for (int b = a + 1; b < nc; b++) if (adj[a][b]) for (int c = b + 1; c < nc; c++) if (adj[a][c] && adj[b][c]) for (int d = c + 1; d < nc; d++) if (adj[a][d] && adj[b][d] && adj[c][d]) {
            n4++; nrows++; int q[4] = {cand[a], cand[b], cand[c], cand[d]};
            fprintf(sol, "%d", t + 1); for (int i = 1; i <= t * np; i++) fprintf(sol, " %d", v[i]);
            for (int bb = 0; bb < B; bb++) for (int k = 0; k < H; k++) { int pm[4]; for (int i = 0; i < 4; i++) pm[i] = fs[q[i]][bb * H + k]; int id = -1; for (int z = 0; z < 24; z++) if (!memcmp(P[z], pm, sizeof pm)) id = z; fprintf(sol, " %d", id); }
            fprintf(sol, "\n"); }
        fflush(sol);
        fprintf(lg, "item %lld f=%d fself=%d rows=%lld\n", it, nfs, nself, nrows); fflush(lg);
        fprintf(ff, "%lld %d %d %lld\n", it, nfs, nself, nrows); fflush(ff);
        totF += nfs; tot4 += n4; totRows += nrows;
    }
    fprintf(lg, "RANGE %lld..%lld finished this run: f=%lld rows=%lld\n", start, end, totF, totRows); fclose(lg); fclose(sol); fclose(ff);
    printf("range %lld..%lld  (this run from %lld): f=%lld rows=%lld\n", start, end, done, totF, totRows);
    return 0;
}

// ---------------------------------------------------------------- ext2 (faster; same result as ext)
// A new row has exactly one class f with f(position 0) = 0.  Stage 1: all such f (left half 4^(half-1), right half 4^(np-half)).
// Stage 2, for each such f0 with the right self-correlations: all f disjoint from f0 (3 values per position).
template <class KT> struct Mitm {
    int np, half, lam, nf; vector<array<KT, 4>> inc; KT target, addc, hi; vector<KT> tkey; vector<int> tval; vector<int> stamp; int gen = 0; size_t cap = 0;
    static inline size_t mix(u64 a, u64 b) { u64 z = a * 0x9E3779B97F4A7C15ULL ^ (b + 0x165667B19E3779F9ULL) * 0xC2B2AE3D27D4EB4FULL; z ^= z >> 29; z *= 0xBF58476D1CE4E5B9ULL; z ^= z >> 32; return (size_t)z; }
    inline size_t hsh(KT x) const { if (sizeof(KT) == 8) return mix((u64)x, 0) & (cap - 1); return mix((u64)x, (u64)((u128)x >> 64)) & (cap - 1); }
    // allowed[p]: list of allowed values at position p.  Calls out(f) for every f meeting the target.
    template <class F> void run(const vector<vector<int>> &al, F out) {
        size_t nl = 1; for (int p = 0; p < half; p++) nl *= al[p].size();
        size_t need = 16; while (need < nl * 2) need <<= 1;
        if (need > cap) { cap = need; tkey.assign(cap, 0); tval.assign(cap, 0); stamp.assign(cap, 0); gen = 0; }
        else { size_t c2 = need; if (c2 < cap) { cap = c2; } }
        gen++; if (gen == 0x7fffffff) { fill(stamp.begin(), stamp.end(), 0); gen = 1; }
        int nR = np - half; vector<KT> st(max(half, nR) + 1); vector<int> ch(max(half, nR));
        { st[0] = 0; int d = 0; ch[0] = -1;
          while (d >= 0) { ch[d]++; if (ch[d] == (int)al[d].size()) { d--; continue; } KT s = st[d] + inc[d][al[d][ch[d]]];
              if (d + 1 == half) { if (((s + addc) & hi) == 0) { int code = 0; for (int x = 0; x < half; x++) code |= al[x][ch[x]] << (2 * x); size_t p = hsh(s); while (stamp[p] == gen) p = (p + 1) & (cap - 1); stamp[p] = gen; tval[p] = code; tkey[p] = s; } }
              else { st[d + 1] = s; d++; ch[d] = -1; } } }
        { st[0] = 0; int d = 0; ch[0] = -1; vector<signed char> f(np);
          while (d >= 0) { ch[d]++; if (ch[d] == (int)al[half + d].size()) { d--; continue; } KT s = st[d] + inc[half + d][al[half + d][ch[d]]];
              if (d + 1 == nR) { if (((s + addc) & hi) == 0) { KT nd = target - s; size_t p = hsh(nd);
                      while (stamp[p] == gen) { if (tkey[p] == nd) { int code = tval[p]; for (int x = 0; x < half; x++) f[x] = (code >> (2 * x)) & 3; for (int x = 0; x < nR; x++) f[half + x] = al[half + x][ch[x]]; out(f); } p = (p + 1) & (cap - 1); } } }
              else { st[d + 1] = s; d++; ch[d] = -1; } } }
    }
};
template <class KT> static int ext2T(int B, const vector<vector<int>> &items, long long start, long long end, long long done, const string &prefix) {
    int np = B * H, half = np / 2;
    FILE *lg = fopen((prefix + ".log").c_str(), "a"), *sol = fopen((prefix + ".sol").c_str(), "a");
    Mitm<KT> M; M.np = np; M.half = half; M.lam = LAM; M.inc.resize(np);
    long long totF0 = 0, totRows = 0;
    for (long long it = done; it < end; it++) {
        const vector<int> &v = items[it]; int t = v[0]; int nf = t * H * 3; if (nf * 4 > (int)sizeof(KT) * 8) { printf("too many fields\n"); return 1; }
        auto S = [&](int a, int b, int k) { return v[1 + (a * B + b) * H + ((k % H) + H) % H]; };
        for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) { int pos = b * H + k; for (int j = 0; j < 4; j++) { KT w = 0; for (int a = 0; a < t; a++) for (int u = 0; u < H; u++) { int i = P[INV[S(a, b, k + u)]][j]; if (i < 3) w += (KT)1 << (4 * ((a * H + u) * 3 + i)); } M.inc[pos][j] = w; } }
        KT ones = 0; for (int f = 0; f < nf; f++) ones |= (KT)1 << (4 * f);
        M.target = ones * (KT)(unsigned)LAM; M.addc = ones * (KT)(unsigned)(7 - LAM); M.hi = ones * (KT)8u; M.nf = nf;
        auto verify = [&](const vector<signed char> &f) { for (int a = 0; a < t; a++) for (int u = 0; u < H; u++) { int cnt[4] = {0, 0, 0, 0}; for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) cnt[P[INV[S(a, b, k + u)]][f[b * H + k]]]++; for (int i = 0; i < 4; i++) if (cnt[i] != LAM) return false; } return true; };
        auto corr = [&](const vector<signed char> &f, const vector<signed char> &g, int u) { int c = 0; for (int b = 0; b < B; b++) for (int k = 0; k < H; k++) if (f[b * H + k] == g[b * H + ((k - u) % H + H) % H]) c++; return c; };
        auto selfok = [&](const vector<signed char> &f) { for (int u = 1; u < H; u++) if (corr(f, f, u) != LAM) return false; return true; };
        auto compat = [&](const vector<signed char> &f, const vector<signed char> &g) { for (int p = 0; p < np; p++) if (f[p] == g[p]) return false; for (int u = 1; u < H; u++) if (corr(f, g, u) != LAM) return false; return true; };
        vector<vector<int>> al(np, vector<int>{0, 1, 2, 3}); al[0] = {0};
        vector<vector<signed char>> F0; bool bad = false; int nF0 = 0;
        M.run(al, [&](const vector<signed char> &f) { if (!verify(f)) bad = true; nF0++; if (selfok(f)) F0.push_back(f); });
        if (bad) { printf("VERIFY FAILED item %lld\n", it); return 2; }
        long long nrows = 0, nG = 0;
        for (auto &f0 : F0) {
            for (int p = 0; p < np; p++) { al[p].clear(); for (int j = 0; j < 4; j++) if (j != f0[p]) al[p].push_back(j); }
            vector<vector<signed char>> G;
            M.run(al, [&](const vector<signed char> &f) { if (!verify(f)) bad = true; if (selfok(f) && compat(f0, f)) G.push_back(f); });
            if (bad) { printf("VERIFY FAILED item %lld\n", it); return 2; }
            int ng = (int)G.size(); nG += ng; vector<vector<char>> adj(ng, vector<char>(ng, 0));
            for (int x = 0; x < ng; x++) for (int y = x + 1; y < ng; y++) if (compat(G[x], G[y])) adj[x][y] = adj[y][x] = 1;
            for (int a = 0; a < ng; a++) for (int b = a + 1; b < ng; b++) if (adj[a][b]) for (int c = b + 1; c < ng; c++) if (adj[a][c] && adj[b][c]) {
                nrows++; const vector<signed char> *q[4] = {&f0, &G[a], &G[b], &G[c]};
                fprintf(sol, "%d", t + 1); for (int i = 1; i <= t * np; i++) fprintf(sol, " %d", v[i]);
                for (int pp = 0; pp < np; pp++) { int pm[4]; for (int i = 0; i < 4; i++) pm[i] = (*q[i])[pp]; int id = -1; for (int z = 0; z < 24; z++) if (!memcmp(P[z], pm, sizeof pm)) id = z; fprintf(sol, " %d", id); }
                fprintf(sol, "\n"); }
        }
        fflush(sol);
        fprintf(lg, "item %lld f0=%d f0self=%d g=%lld rows=%lld\n", it, nF0, (int)F0.size(), nG, nrows); fflush(lg);
        totF0 += nF0; totRows += nrows;
    }
    fprintf(lg, "RANGE %lld..%lld finished this run: f0=%lld rows=%lld\n", start, end, totF0, totRows); fclose(lg); fclose(sol);
    printf("range %lld..%lld  (this run from %lld): f0=%lld rows=%lld\n", start, end, done, totF0, totRows);
    return 0;
}
static int ext2(int argc, char **argv) {
    H = atoi(argv[2]); int B = atoi(argv[3]); LAM = atoi(argv[4]); const char *rowsfile = argv[5];
    long long start = atoll(argv[6]), end = atoll(argv[7]); string prefix = argv[8];
    int np = B * H;
    FILE *in = fopen(rowsfile, "r"); if (!in) { printf("no rows file\n"); return 1; }
    vector<vector<int>> items; int tmax = 0; { int t; while (fscanf(in, "%d", &t) == 1) { vector<int> v(1 + t * np); v[0] = t; tmax = max(tmax, t); for (int i = 0; i < t * np; i++) if (fscanf(in, "%d", &v[1 + i]) != 1) { printf("bad file\n"); return 1; } items.push_back(v); } fclose(in); }
    if (end > (long long)items.size()) end = items.size();
    long long done = start; { FILE *lg = fopen((prefix + ".log").c_str(), "r"); if (lg) { char buf[512]; while (fgets(buf, sizeof buf, lg)) { long long i; if (sscanf(buf, "item %lld", &i) == 1) done = max(done, i + 1); } fclose(lg); } }
    if (tmax * H * 3 <= 16) return ext2T<u64>(B, items, start, end, done, prefix);
    return ext2T<u128>(B, items, start, end, done, prefix);
}

int main(int argc, char **argv) {
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    initperm();
    if (argc >= 5 && !strcmp(argv[1], "rows1")) return rows1(argc, argv);
    if (argc >= 9 && !strcmp(argv[1], "ext")) return ext(argc, argv);
    if (argc >= 9 && !strcmp(argv[1], "ext2")) return ext2(argc, argv);
    printf("usage: std1 rows1 h lam out | std1 ext h B lam rowsfile start end prefix\n");
    return 1;
}

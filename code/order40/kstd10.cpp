// kstd.cpp -- generic stage-1 search: K = H/Omega acting on the quotient of a plane of order 20 by an
// elation group Omega = Z2^2 (an STD_4[20;5]).  Rows = 5 levels (point classes on the base C-line m0, K regular
// on the orbit of m0), 20 slots, each slot a bijection levels -> 5 options.  E_u(i,i') = 4 for u != 1.
// Systems (K-orbits on l \ {C}):
//   type B: point stabiliser 1.  Slots = elements of K, options = 5 interchangeable columns.
//   type C: point stabiliser Z (cyclic).  Slots = right cosets Zg.  Options: nL regular class orbits (|Z| options
//           each = the elements of the coset) and nM fixed classes (1 option each).  |Z| nL + nM = 5.
// The first system must be of type B.
// usage: kstd <case> real [first last] | kstd <case> plant seed | kstd <case> list
// cases: a4, z10a0, d10a0, z10a2, d10a2
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <set>
#include <unordered_map>
#include <algorithm>
using namespace std;
typedef unsigned long long u64;
const int MAXN = 13;   // group order <= 12, one more component for the identity coefficient
int VL, NROWS = 5;      // VL = NU + 1; rows 5..9 (NROWS = 10) are the levels on a second regular orbit of C-lines
int N, MUL[MAXN][MAXN], INV[MAXN], ID, UI[MAXN], NU;
struct Sys { int type; int s0, ns; vector<int> Z; int nL, nM; int cid[MAXN]; vector<int> rep; int tOf[MAXN]; };
vector<Sys> SY; int NS;            // NS = 20 slots
int slotSys[20];
vector<int> REL[100][100];
int TGT[10][10][MAXN];
bool plantMode = false; string CASE;
int H1;                             // number of slots of system 0
bool BB = false;                    // two type-B systems: use sizes, Aut(K) and the swap of the two systems
vector<vector<int>> AUT;            // automorphisms of K used in the canonical form (identity only unless BB)
int inv10[10];
void computeAut() {
    AUT.clear();
    if (!BB) { vector<int> id(N); for (int g = 0; g < N; g++) id[g] = g; AUT.push_back(id); return; }
    for (int x = 0; x < N; x++) for (int y = 0; y < N; y++) {       // images of all elements: brute force over maps defined on generators
        // find a generating pair (gx, gy) once
        static int gx = -1, gy = -1; static vector<vector<int>> word;   // word[g] = sequence of 0/1 (gx/gy) with product g
        if (gx < 0) { for (int a = 0; a < N && gx < 0; a++) for (int b = 0; b < N && gx < 0; b++) {
                vector<vector<int>> w(N); vector<int> seen(N, 0), q; seen[ID] = 1; q.push_back(ID);
                for (int i = 0; i < (int)q.size(); i++) for (int t = 0; t < 2; t++) { int h = MUL[q[i]][t ? b : a]; if (!seen[h]) { seen[h] = 1; w[h] = w[q[i]]; w[h].push_back(t); q.push_back(h); } }
                if ((int)q.size() == N) { gx = a; gy = b; word = w; } } }
        vector<int> al(N); for (int g = 0; g < N; g++) { int h = ID; for (int t : word[g]) h = MUL[h][t ? y : x]; al[g] = h; }
        bool ok = true; vector<int> hit(N, 0); for (int g = 0; g < N; g++) hit[al[g]]++; for (int g = 0; g < N; g++) if (hit[g] != 1) ok = false;
        for (int a = 0; a < N && ok; a++) for (int b = 0; b < N; b++) if (al[MUL[a][b]] != MUL[al[a]][al[b]]) { ok = false; break; }
        if (ok) AUT.push_back(al);
    }
    sort(AUT.begin(), AUT.end()); AUT.erase(unique(AUT.begin(), AUT.end()), AUT.end());
}

void finishGroup() {
    for (int a = 0; a < N; a++) { bool isid = true; for (int b = 0; b < N; b++) if (MUL[a][b] != b) isid = false; if (isid) ID = a; }
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) if (MUL[a][b] == ID) INV[a] = b;
    for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) for (int c = 0; c < N; c++) if (MUL[MUL[a][b]][c] != MUL[a][MUL[b][c]]) { printf("not associative\n"); exit(1); }
    int k = 0; for (int g = 0; g < N; g++) UI[g] = (g == ID) ? -1 : k++; NU = N - 1;
}
int RHOEL = -1; int a4lab[12];   // a4lab[g] = g^{-1}(3): the coset label used by a4std.cpp
void groupA4() {
    N = 12; int P[12][4]; int n = 0; int p[4] = {0,1,2,3};
    do { int invc = 0; for (int i = 0; i < 4; i++) for (int j = i+1; j < 4; j++) if (p[i] > p[j]) invc++;
        if (invc % 2 == 0) { for (int i = 0; i < 4; i++) P[n][i] = p[i]; n++; } } while (next_permutation(p, p+4));
    auto find = [&](int *q) { for (int g = 0; g < 12; g++) { bool ok = true; for (int i = 0; i < 4; i++) if (P[g][i] != q[i]) ok = false; if (ok) return g; } return -1; };
    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) { int q[4]; for (int x = 0; x < 4; x++) q[x] = P[a][P[b][x]]; MUL[a][b] = find(q); }
    int r[4] = {1,2,0,3}; RHOEL = find(r); finishGroup();
    for (int g = 0; g < 12; g++) for (int x = 0; x < 4; x++) if (P[g][x] == 3) a4lab[g] = x;
}
void groupZ10() { N = 10; for (int a = 0; a < 10; a++) for (int b = 0; b < 10; b++) MUL[a][b] = (a+b) % 10; RHOEL = 2; finishGroup(); }
void groupD10() { N = 10; // element = r + 5 f ; (r,f)(r',f') = (r + (-1)^f r', f+f')
    for (int a = 0; a < 10; a++) for (int b = 0; b < 10; b++) { int r = a % 5, f = a / 5, r2 = b % 5, f2 = b / 5; MUL[a][b] = ((r + (f ? 5 - r2 : r2)) % 5) + 5 * ((f + f2) % 2); }
    RHOEL = 1; finishGroup(); }
void addB() { Sys s; s.type = 0; s.ns = N; s.nL = s.nM = 0; SY.push_back(s); }
void addC(int gen, int nL, int nM) {
    Sys s; s.type = 1; s.nL = nL; s.nM = nM; int e = ID; do { s.Z.push_back(e); e = MUL[gen][e]; } while (e != ID);
    if ((int)s.Z.size() * nL + nM != 5) { printf("bad system\n"); exit(1); }
    for (int g = 0; g < N; g++) s.cid[g] = -1;
    for (int g = 0; g < N; g++) if (s.cid[g] < 0) { int c = s.rep.size(); s.rep.push_back(g); for (int t = 0; t < (int)s.Z.size(); t++) { int x = MUL[s.Z[t]][g]; s.cid[x] = c; s.tOf[x] = t; } }
    s.ns = s.rep.size(); SY.push_back(s);
}
void setupCase() {
    if (CASE == "a4") { groupA4(); addB(); addC(RHOEL, 1, 2); addC(RHOEL, 1, 2); }
    else if (CASE == "z10a0") { groupZ10(); addB(); addB(); }
    else if (CASE == "d10a0") { groupD10(); addB(); addB(); }
    else if (CASE == "z10a2") { groupZ10(); addB(); for (int i = 0; i < 5; i++) addC(RHOEL, 1, 0); }
    else if (CASE == "d10a2") { groupD10(); addB(); for (int i = 0; i < 5; i++) addC(RHOEL, 1, 0); }
    else { printf("unknown case\n"); exit(1); }
    int s0 = 0; for (int i = 0; i < (int)SY.size(); i++) { SY[i].s0 = s0; for (int k = 0; k < SY[i].ns; k++) slotSys[s0+k] = i; s0 += SY[i].ns; }
    NS = s0; if (NS != 20 || SY[0].type != 0) { printf("bad case: %d slots\n", NS); exit(1); }
    H1 = SY[0].ns;
    BB = (SY.size() == 2 && SY[1].type == 0);
    computeAut();
    for (int a = 0; a < 100; a++) for (int b = 0; b < 100; b++) {
        int s = a/5, o = a%5, s2 = b/5, o2 = b%5; if (slotSys[s] != slotSys[s2]) continue;
        Sys &y = SY[slotSys[s]]; int c = s - y.s0, c2 = s2 - y.s0; vector<int> &R = REL[a][b];
        if (y.type == 0) { if (o == o2 && c != c2) R.push_back(UI[MUL[INV[c]][c2]]); }
        else { int z = y.Z.size(), nel = z * y.nL;
            if (o < nel && o2 < nel) { if (o / z == o2 / z) { int e = MUL[y.Z[o % z]][y.rep[c]], e2 = MUL[y.Z[o2 % z]][y.rep[c2]]; if (e != e2) R.push_back(UI[MUL[INV[e]][e2]]); } }
            else if (o >= nel && o == o2) { for (int u = 0; u < N; u++) if (u != ID && y.cid[MUL[y.rep[c]][u]] == c2) R.push_back(UI[u]); } }
    }
}
// ---------------- search for rows r >= 1 ----------------
int rowv[10][20]; int V[10][100][MAXN];
u64 cnt[12], nodes, nsol; FILE *solf = nullptr; int inv0[5];
void fixRow(int r) { for (int b = 0; b < 100; b++) { for (int u = 0; u < NU; u++) V[r][b][u] = 0; for (int s = 0; s < NS; s++) for (int u : REL[s*5+rowv[r][s]][b]) V[r][b][u]++; V[r][b][NU] = (rowv[r][b/5] == b%5); } }
bool fullCheck(int nrows) {
    for (int i = 0; i < nrows; i++) for (int j = i; j < nrows; j++) { int E[MAXN] = {0};
        for (int s = 0; s < NS; s++) for (int s2 = 0; s2 < NS; s2++) for (int u : REL[s*5+rowv[i][s]][s2*5+rowv[j][s2]]) E[u]++;
        for (int u = 0; u < NU; u++) if (E[u] != TGT[i][j][u]) return false;
        if (i != j) { int e = 0; for (int s = 0; s < NS; s++) e += (rowv[i][s] == rowv[j][s]); if (e != TGT[i][j][NU]) return false; } }
    return true;
}
struct Ctx { int r; int S[MAXN]; int X[10][MAXN]; unordered_map<string, vector<string>> h2; int lo, hi; bool build; bool capOn; int cap[5]; };
void ext(int r);
u64 dualRejected = 0;
// dual condition (two type-B systems): line classes Lbar_a and g Lbar_b have at most 4 common point classes
// among the rows found so far (exactly 4, or 0 for the same point of l, when all 10 rows are present)
bool dualOK(int nrows) {
    static int pos[10][10][MAXN]; // pos[row][column a = 5*system + option] = bitmask of elements h
    int msk[10][10];
    for (int i = 0; i < nrows; i++) { for (int a = 0; a < 10; a++) msk[i][a] = 0; for (int s = 0; s < NS; s++) msk[i][(s < H1 ? 0 : 5) + rowv[i][s]] |= 1 << (s < H1 ? s : s - H1); }
    for (int a = 0; a < 10; a++) for (int b = a; b < 10; b++) for (int g = 0; g < N; g++) {
        if (a == b && g == ID) continue;
        int c = 0;
        for (int i = 0; i < nrows; i++) { int mb = msk[i][b], ma = msk[i][a]; for (int k = 0; k < N; k++) if ((mb >> k & 1) && (ma >> MUL[g][k] & 1)) c++; }
        bool samePoint = (a / 5 == b / 5 && g == ID);
        if (c > (samePoint ? 0 : 4)) return false;
        if (nrows == 10 && c != (samePoint ? 0 : 4)) return false;
    }
    return true;
}
void rowFound(int r) {
    if (BB && NROWS == 10 && r >= 2 && !dualOK(r+1)) { dualRejected++; return; }
    cnt[r+1]++;
    if (r == NROWS - 1) { bool good = fullCheck(NROWS); nsol++;
        if (solf) { fprintf(solf, "SOL check=%d", (int)good); for (int i = 0; i < NROWS; i++) { fprintf(solf, " |"); for (int s = 0; s < NS; s++) fprintf(solf, "%d", rowv[i][s]); } fprintf(solf, "\n"); fflush(solf); }
    } else { int save[20]; memcpy(save, rowv[r], sizeof save); fixRow(r); ext(r+1); memcpy(rowv[r], save, sizeof save); }
}
void dfs(Ctx &c, int s) {
    int r = c.r; nodes++;
    if (s == c.hi) {
        if (c.build) { string key((r+1)*VL, '\0'); for (int u = 0; u < VL; u++) { key[u] = (char)c.S[u]; for (int q = 0; q < r; q++) key[(1+q)*VL+u] = (char)c.X[q][u]; }
            string cfg(c.hi - c.lo, '\0'); for (int k = c.lo; k < c.hi; k++) cfg[k - c.lo] = (char)rowv[r][k]; c.h2[key].push_back(cfg); return; }
        if (!plantMode && !BB && r < 5) { int t[5] = {0}; for (int k = 0; k < H1; k++) t[rowv[r][k]]++; sort(t, t+5, greater<int>()); if (lexicographical_compare(t, t+5, inv0, inv0+5)) return; }
        string key((r+1)*VL, '\0'); for (int u = 0; u < VL; u++) { key[u] = (char)(TGT[r][r][u] - c.S[u]); for (int q = 0; q < r; q++) key[(1+q)*VL+u] = (char)(TGT[q][r][u] - c.X[q][u]); }
        auto it = c.h2.find(key); if (it == c.h2.end()) return;
        vector<string> lst = it->second;   // copy: recursion may not touch this ctx, but keep it simple
        for (const string &cfg : lst) { for (int k = H1; k < NS; k++) rowv[r][k] = cfg[k - H1];
            if (!plantMode && BB && r < 5) { int t[10] = {0}; for (int k = 0; k < NS; k++) t[(k < H1 ? 0 : 5) + rowv[r][k]]++; sort(t, t+10, greater<int>()); if (lexicographical_compare(t, t+10, inv10, inv10+10)) continue; }
            rowFound(r); }
        return;
    }
    int used = 0; for (int q = (r / 5) * 5; q < r; q++) used |= 1 << rowv[q][s];
    for (int o = 0; o < 5; o++) if (!(used >> o & 1) && (!c.capOn || c.cap[o] > 0)) {
        int b = s*5+o; bool ok = true; int dS[MAXN] = {0};
        for (int s2 = c.lo; s2 < s; s2++) { int a = s2*5 + rowv[r][s2]; for (int u : REL[a][b]) dS[u]++; for (int u : REL[b][a]) dS[u]++; }
        for (int u : REL[b][b]) dS[u]++;
        for (int u = 0; u < NU; u++) if (c.S[u] + dS[u] > TGT[r][r][u]) { ok = false; break; }
        if (ok) for (int q = 0; q < r && ok; q++) for (int u = 0; u < VL; u++) if (c.X[q][u] + V[q][b][u] > TGT[q][r][u]) { ok = false; break; }
        if (!ok) continue;
        for (int u = 0; u < VL; u++) { c.S[u] += dS[u]; for (int q = 0; q < r; q++) c.X[q][u] += V[q][b][u]; }
        rowv[r][s] = o; if (c.capOn) c.cap[o]--; dfs(c, s+1); if (c.capOn) c.cap[o]++;
        for (int u = 0; u < VL; u++) { c.S[u] -= dS[u]; for (int q = 0; q < r; q++) c.X[q][u] -= V[q][b][u]; }
    }
}
void ext(int r) {
    Ctx c; c.r = r; memset(c.S, 0, sizeof c.S); memset(c.X, 0, sizeof c.X); c.capOn = false;
    if (!BB) {
        c.build = true; c.lo = H1; c.hi = NS; dfs(c, H1);
        if (c.h2.empty()) return;
        c.build = false; c.lo = 0; c.hi = H1; memset(c.S, 0, sizeof c.S); memset(c.X, 0, sizeof c.X); dfs(c, 0);
        return;
    }
    // BB: sizes first.  masses: self = sum a(a-1) over both systems, cross with row q = sum a_q a
    int totS = 0, totX[10] = {0}; for (int u = 0; u < VL; u++) { totS += TGT[r][r][u]; for (int q = 0; q < r; q++) totX[q] += TGT[q][r][u]; }
    int prev[10][10]; int room[10]; for (int j = 0; j < 10; j++) room[j] = N;
    for (int q = 0; q < r; q++) { for (int j = 0; j < 10; j++) prev[q][j] = 0; for (int s = 0; s < NS; s++) prev[q][(s < H1 ? 0 : 5) + rowv[q][s]]++; if (q / 5 == r / 5) for (int j = 0; j < 10; j++) room[j] -= prev[q][j]; }
    vector<vector<int>> cs[2];
    for (int y = 0; y < 2; y++) { int a[5]; const int *rm = room + 5*y;
        for (a[0] = 0; a[0] <= rm[0]; a[0]++) for (a[1] = 0; a[1] <= rm[1]; a[1]++) for (a[2] = 0; a[2] <= rm[2]; a[2]++) for (a[3] = 0; a[3] <= rm[3]; a[3]++) {
            a[4] = N - a[0] - a[1] - a[2] - a[3]; if (a[4] < 0 || a[4] > rm[4]) continue; cs[y].push_back(vector<int>(a, a+5)); } }
    auto massOf = [&](const vector<int> &a, int y) { string m(r+1, '\0'); int t = 0; for (int j = 0; j < 5; j++) t += a[j]*(a[j]-1); m[0] = (char)t; for (int q = 0; q < r; q++) { int x = 0; for (int j = 0; j < 5; j++) x += prev[q][5*y+j]*a[j]; m[1+q] = (char)x; } return m; };
    unordered_map<string, vector<int>> need1;      // complement mass -> indices of size vectors of system 0
    for (int i = 0; i < (int)cs[0].size(); i++) { string m = massOf(cs[0][i], 0); bool ok = true; string k(r+1, '\0');
        int d = totS - (unsigned char)m[0]; if (d < 0) ok = false; else k[0] = (char)d;
        for (int q = 0; q < r && ok; q++) { int e = totX[q] - (unsigned char)m[1+q]; if (e < 0) ok = false; else k[1+q] = (char)e; }
        if (ok) need1[k].push_back(i); }
    vector<char> use0(cs[0].size(), 0), use1(cs[1].size(), 0);
    for (int j = 0; j < (int)cs[1].size(); j++) { auto it = need1.find(massOf(cs[1][j], 1)); if (it == need1.end()) continue;
        for (int i : it->second) { bool ok = true;
            if (!plantMode && r < 5) { int t[10]; for (int k = 0; k < 5; k++) { t[k] = cs[0][i][k]; t[5+k] = cs[1][j][k]; } sort(t, t+10, greater<int>()); if (lexicographical_compare(t, t+10, inv10, inv10+10)) ok = false; }
            if (ok) { use0[i] = 1; use1[j] = 1; } } }
    c.capOn = true; c.build = true; c.lo = H1; c.hi = NS;
    for (int j = 0; j < (int)cs[1].size(); j++) if (use1[j]) { memcpy(c.cap, cs[1][j].data(), sizeof c.cap); dfs(c, H1); }
    if (c.h2.empty()) return;
    c.build = false; c.lo = 0; c.hi = H1; memset(c.S, 0, sizeof c.S); memset(c.X, 0, sizeof c.X);
    for (int i = 0; i < (int)cs[0].size(); i++) if (use0[i]) { memcpy(c.cap, cs[0][i].data(), sizeof c.cap); dfs(c, 0); }
}
// ---------------- row 1 ----------------
vector<vector<int>> row1; u64 rawRows = 0, parts = 0, canonParts = 0;
// half-2 configurations for row 1: type-B systems as restricted growth strings, identical systems sorted
vector<vector<int>> C2; unordered_map<string, vector<int>> H2;
int cur2[20]; int S2[MAXN];
bool sameSpec(int a, int b) { return SY[a].type == SY[b].type && SY[a].nL == SY[b].nL && SY[a].nM == SY[b].nM && SY[a].Z == SY[b].Z; }
void gen2(int s) {
    if (s == NS) { string key(NU, '\0'); for (int u = 0; u < NU; u++) key[u] = (char)S2[u]; H2[key].push_back(C2.size()); C2.push_back(vector<int>(cur2 + H1, cur2 + NS)); return; }
    int si = slotSys[s]; Sys &y = SY[si]; int maxo = 4;
    if (y.type == 0) { maxo = -1; for (int k = y.s0; k < s; k++) maxo = max(maxo, cur2[k]); maxo = min(4, maxo + 1); }
    for (int o = 0; o <= maxo; o++) {
        int b = s*5+o; int dS[MAXN] = {0}; bool ok = true;
        for (int s2 = H1; s2 < s; s2++) { int a = s2*5 + cur2[s2]; for (int u : REL[a][b]) dS[u]++; for (int u : REL[b][a]) dS[u]++; }
        for (int u : REL[b][b]) dS[u]++;
        for (int u = 0; u < NU; u++) if (S2[u] + dS[u] > 4) { ok = false; break; }
        if (!ok) continue;
        cur2[s] = o;
        if (s == y.s0 + y.ns - 1 && si >= 2 && sameSpec(si, si-1)) {   // identical systems in non-decreasing order
            Sys &w = SY[si-1]; if (lexicographical_compare(cur2 + y.s0, cur2 + y.s0 + y.ns, cur2 + w.s0, cur2 + w.s0 + w.ns)) continue; }
        for (int u = 0; u < NU; u++) S2[u] += dS[u];
        gen2(s+1);
        for (int u = 0; u < NU; u++) S2[u] -= dS[u];
    }
}
void rgsNorm(int *v, int n) { int relab[5] = {-1,-1,-1,-1,-1}, k = 0; for (int i = 0; i < n; i++) { if (relab[v[i]] < 0) relab[v[i]] = k++; v[i] = relab[v[i]]; } }
// canonical form of a half-2 configuration under: right translations p in stabP, per-system private symmetries, sorting identical systems
vector<int> canon2(const vector<int> &cfg, const vector<int> &stabP) {
    vector<int> best;
    for (int pa : stabP) { int p = pa % N; const vector<int> &al = AUT[pa / N];
        vector<vector<int>> parts2;
        for (int si = 1; si < (int)SY.size(); si++) { Sys &y = SY[si]; const int *o = &cfg[y.s0 - H1]; vector<int> bestS;
            if (y.type == 0) {
                for (int g = 0; g < N; g++) { vector<int> v(N); for (int h = 0; h < N; h++) v[al[MUL[MUL[g][h]][INV[p]]]] = o[h]; rgsNorm(v.data(), N); if (bestS.empty() || v < bestS) bestS = v; }
            } else { int z = y.Z.size(), nel = z * y.nL; vector<int> w(y.ns);
                // right translation by p
                vector<int> base(y.ns);
                for (int c = 0; c < y.ns; c++) { int x = o[c];
                    if (x < nel) { int e2 = MUL[MUL[y.Z[x % z]][y.rep[c]]][INV[p]]; base[y.cid[e2]] = (x / z) * z + y.tOf[e2]; }
                    else base[y.cid[MUL[y.rep[c]][INV[p]]]] = x; }
                int nsh = 1; for (int l = 0; l < y.nL; l++) nsh *= z;
                vector<int> mp(y.nM); for (int i = 0; i < y.nM; i++) mp[i] = i;
                do { for (int sh = 0; sh < nsh; sh++) { int t = sh;
                        vector<int> shl(y.nL); for (int l = 0; l < y.nL; l++) { shl[l] = t % z; t /= z; }
                        for (int c = 0; c < y.ns; c++) { int x = base[c]; if (x < nel) w[c] = (x / z) * z + (x % z + shl[x / z]) % z; else w[c] = nel + mp[x - nel]; }
                        if (bestS.empty() || w < bestS) bestS = w; }
                } while (next_permutation(mp.begin(), mp.end()));
            }
            parts2.push_back(bestS);
        }
        // sort runs of identical systems
        for (int a = 0; a < (int)parts2.size(); ) { int b = a + 1; while (b < (int)parts2.size() && sameSpec(a+1, b+1)) b++; sort(parts2.begin() + a, parts2.begin() + b); a = b; }
        vector<int> all; for (auto &v : parts2) all.insert(all.end(), v.begin(), v.end());
        if (best.empty() || all < best) best = all;
    }
    return best;
}
int f1[MAXN], sR[MAXN];
void rgsLeaf() {
    parts++;
    string key(NU, '\0'); for (int u = 0; u < NU; u++) key[u] = (char)(4 - sR[u]);
    auto it = H2.find(key); if (it == H2.end()) return;
    vector<int> stabP;
    for (int ai = 0; ai < (int)AUT.size(); ai++) for (int g = 0; g < N; g++) for (int p = 0; p < N; p++) {
        int f2[MAXN]; for (int h = 0; h < N; h++) f2[AUT[ai][MUL[MUL[g][h]][INV[p]]]] = f1[h];
        rgsNorm(f2, N); int cmp = 0; for (int h = 0; h < N && cmp == 0; h++) cmp = (f2[h] < f1[h]) ? -1 : (f2[h] > f1[h]) ? 1 : 0;
        if (cmp < 0) return; if (cmp == 0) stabP.push_back(p + N * ai);
    }
    canonParts++; sort(stabP.begin(), stabP.end()); stabP.erase(unique(stabP.begin(), stabP.end()), stabP.end());
    rawRows += it->second.size();
    set<vector<int>> seen;
    for (int ci : it->second) {
        if (BB) {   // swap of the two systems: keep the row only if system 0 (canonical) <= the canonical form of system 1
            vector<int> all; for (int ai = 0; ai < (int)AUT.size(); ai++) for (int p = 0; p < N; p++) all.push_back(p + N * ai);
            vector<int> c1 = canon2(C2[ci], all); if (lexicographical_compare(c1.begin(), c1.end(), f1, f1 + N)) continue; }
        seen.insert(canon2(C2[ci], stabP)); }
    for (auto &v : seen) { vector<int> R(f1, f1 + N); R.insert(R.end(), v.begin(), v.end()); row1.push_back(R); }
}
void rgs(int h, int nb) {
    if (h == N) { rgsLeaf(); return; }
    for (int j = 0; j <= nb && j < 5; j++) { int d[MAXN] = {0}; bool ok = true;
        for (int h2 = 0; h2 < h; h2++) if (f1[h2] == j) { d[UI[MUL[INV[h2]][h]]]++; d[UI[MUL[INV[h]][h2]]]++; }
        for (int u = 0; u < NU; u++) if (sR[u] + d[u] > 4) { ok = false; break; }
        if (!ok) continue;
        for (int u = 0; u < NU; u++) sR[u] += d[u];
        f1[h] = j; rgs(h+1, max(nb, j+1));
        for (int u = 0; u < NU; u++) sR[u] -= d[u]; }
}
int main(int argc, char **argv) {
    if (argc < 3) { printf("usage: kstd case real|plant|list ...\n"); return 1; }
    CASE = argv[1]; setupCase(); VL = NU + 1;
    if (!strcmp(argv[2], "real10")) { NROWS = 10; if (!BB) { printf("real10 needs two type-B systems\n"); return 1; } }
    if (!strcmp(argv[2], "plant")) {
        plantMode = true; srand(atoi(argv[3])); int pl[5][20];
        for (int s = 0; s < NS; s++) { int p[5] = {0,1,2,3,4}; for (int i = 4; i > 0; i--) { int j = rand() % (i+1); swap(p[i], p[j]); } for (int i = 0; i < 5; i++) pl[i][s] = p[i]; }
        for (int i = 0; i < 5; i++) for (int j = i; j < 5; j++) { for (int u = 0; u < VL; u++) TGT[i][j][u] = 0;
            for (int s = 0; s < NS; s++) for (int s2 = 0; s2 < NS; s2++) for (int u : REL[s*5+pl[i][s]][s2*5+pl[j][s2]]) TGT[i][j][u]++; }
        for (int s = 0; s < NS; s++) rowv[0][s] = pl[0][s];
        fixRow(0); ext(1);
        printf("PLANT %s seed=%s rows2=%llu rows3=%llu rows4=%llu rows5=%llu nsol=%llu nodes=%llu\n", CASE.c_str(), argv[3], cnt[2], cnt[3], cnt[4], cnt[5], nsol, nodes);
        return 0;
    }
    for (int i = 0; i < 10; i++) for (int j = 0; j < 10; j++) { for (int u = 0; u < NU; u++) TGT[i][j][u] = 4; TGT[i][j][NU] = (i / 5 == j / 5) ? 0 : 4; }
    memset(S2, 0, sizeof S2); gen2(H1);
    memset(sR, 0, sizeof sR); rgs(0, 0);
    printf("automorphisms used %d, BB=%d\n", (int)AUT.size(), (int)BB);
    printf("case %s: |K|=%d, half-2 configurations %d, partitions(self<=4) %llu, canonical with a match %llu, rows before symmetry (half 2 reduced) %llu, row-1 representatives %d\n",
        CASE.c_str(), N, (int)C2.size(), parts, canonParts, rawRows, (int)row1.size());
    fflush(stdout);
    if (!strcmp(argv[2], "file")) {   // kstd a4 file <row1 list of a4std.cpp> first last : rows 2.. for the representatives of a4std (cross-check)
        if (CASE != "a4" || argc < 6) { printf("file mode: a4 only\n"); return 1; }
        row1.clear(); FILE *fl = fopen(argv[3], "r"); char buf[256];
        while (fgets(buf, sizeof buf, fl)) { if (strlen(buf) < 20 || buf[0] < '0' || buf[0] > '4' || buf[20] > ' ') continue;
            vector<int> R(20); for (int k = 0; k < 12; k++) R[k] = buf[k] - '0';
            for (int y = 1; y <= 2; y++) for (int c = 0; c < 4; c++) { int g = 0; while (a4lab[g] != c) g++; R[SY[y].s0 + SY[y].cid[g]] = buf[12 + 4*(y-1) + c] - '0'; }
            row1.push_back(R); }
        fclose(fl); printf("read %d rows\n", (int)row1.size());
        int first = atoi(argv[4]), last = atoi(argv[5]); u64 t2 = 0, t3 = 0, t4 = 0, t5 = 0;
        for (int i = first; i < last && i < (int)row1.size(); i++) { memset(cnt, 0, sizeof cnt);
            for (int s = 0; s < NS; s++) rowv[0][s] = row1[i][s];
            if (!fullCheck(1)) { printf("row %d fails the self condition\n", i); return 1; }
            { int t[5] = {0}; for (int s = 0; s < H1; s++) t[rowv[0][s]]++; sort(t, t+5, greater<int>()); memcpy(inv0, t, sizeof t); }
            fixRow(0); ext(1); t2 += cnt[2]; t3 += cnt[3]; t4 += cnt[4]; t5 += cnt[5]; }
        printf("FILE range %d..%d rows2=%llu rows3=%llu rows4=%llu rows5=%llu\n", first, last, t2, t3, t4, t5); return 0;
    }
    if (!strcmp(argv[2], "list")) { for (auto &R : row1) { for (int s = 0; s < NS; s++) printf("%d", R[s]); printf("\n"); } return 0; }
    int first = 0, last = (int)row1.size();
    if (argc >= 5) { first = atoi(argv[3]); last = min(last, atoi(argv[4])); }
    char ckn[96]; sprintf(ckn, "kstd%s_%s_%d_%d.ck", NROWS == 10 ? "10" : "", CASE.c_str(), first, last);
    int done = first; u64 t2 = 0, t3 = 0, t4 = 0, t5 = 0, tn = 0; u64 tot10[12] = {0};
    if (FILE *ck = fopen(ckn, "r")) { int d; u64 a, b, c, e, n; while (fscanf(ck, "%d %llu %llu %llu %llu %llu", &d, &a, &b, &c, &e, &n) == 6) { done = d; t2 = a; t3 = b; t4 = c; t5 = e; tn = n; } fclose(ck); }
    char sn[96]; sprintf(sn, "kstd%s_%s_%d_%d.sol", NROWS == 10 ? "10" : "", CASE.c_str(), first, last); solf = fopen(sn, "a");
    for (int i = done; i < last; i++) {
        memset(cnt, 0, sizeof cnt); nodes = 0;
        for (int s = 0; s < NS; s++) rowv[0][s] = row1[i][s];
        { int t[5] = {0}; for (int s = 0; s < H1; s++) t[rowv[0][s]]++; sort(t, t+5, greater<int>()); memcpy(inv0, t, sizeof t); }
        { int t[10] = {0}; for (int s = 0; s < NS; s++) t[(s < H1 ? 0 : 5) + rowv[0][s]]++; sort(t, t+10, greater<int>()); memcpy(inv10, t, sizeof t); }
        fixRow(0); ext(1);
        t2 += cnt[2]; t3 += cnt[3]; t4 += cnt[4]; t5 += cnt[5]; tn += nodes;
        for (int k = 6; k <= 10; k++) tot10[k] += cnt[k];
        FILE *ck = fopen(ckn, "a"); fprintf(ck, "%d %llu %llu %llu %llu %llu\n", i+1, t2, t3, t4, t5, tn); fclose(ck);
        if (NROWS == 10 && cnt[5]) { printf("rep %d: rows5=%llu rows6=%llu rows7=%llu rows8=%llu rows9=%llu rows10=%llu\n", i, cnt[5], cnt[6], cnt[7], cnt[8], cnt[9], cnt[10]); fflush(stdout); }
        if ((i+1) % 100 == 0 || i+1 == last) { printf("done %d/%d rows2=%llu rows3=%llu rows4=%llu rows5=%llu nodes=%llu\n", i+1, last, t2, t3, t4, t5, tn); fflush(stdout); }
    }
    printf("FINAL %s range %d..%d rows2=%llu rows3=%llu rows4=%llu rows5(arrays)=%llu\n", CASE.c_str(), first, last, t2, t3, t4, t5);
    if (NROWS == 10) printf("rejected by the dual condition: %llu\n", dualRejected);
    if (NROWS == 10) printf("FINAL10 (this run only, not resumed counts) rows6=%llu rows7=%llu rows8=%llu rows9=%llu rows10(full arrays)=%llu\n", tot10[6], tot10[7], tot10[8], tot10[9], tot10[10]);
    return 0;
}

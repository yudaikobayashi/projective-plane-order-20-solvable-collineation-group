// s8.cpp -- order 40, tau an elation (a_tau = 4): 10 x 10 array of transversals of Omega in S = Z4 x Z2.
// Model (order4.md sec.5 with |S| = 8; LOG.md sec.5): T_ij = {w, s w'} (w, w' in Omega), i, j = 1..10,
//   sum_j T_ij^{-1} T_i'j = 5 S (i != i'),   sum_j T_ij^{-1} T_ij = 20 + 5 (S - Omega).
// S = <s> x <t>, element a + 4 b = s^a t^b.  Omega = {1, s^2, t, s^2 t}.
// usage: s8 real | s8 plant seed
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <set>
#include <map>
#include <unordered_map>
#include <algorithm>
using namespace std;
typedef unsigned long long u64;
int mulS(int x, int y) { return ((x % 4 + y % 4) % 4) + 4 * ((x / 4 + y / 4) % 2); }
int invS(int x) { return ((4 - x % 4) % 4) + 4 * (x / 4); }
int OM[4] = {0, 2, 4, 6};
int CELL[16][2];                 // the two elements of the transversal
int PV[16][16][8];               // coefficients of T_c^{-1} T_c'
int shiftCell[8][16];            // r T_c
int autCell[8][16]; int nAut = 0; int autS[8][8];
int cellId(int x, int y) { // {x, y}: one in Omega, one in s Omega
    if (x % 2) swap(x, y);
    for (int c = 0; c < 16; c++) if (CELL[c][0] == x && CELL[c][1] == y) return c;
    return -1;
}
int TG[10][10][8];               // targets (i <= i')
bool plantMode = false;
int row[10][10];
// pack an 8-vector with entries 0..15 into 32 bits
static inline unsigned pk(const int *v) { unsigned k = 0; for (int g = 0; g < 8; g++) k |= (unsigned)v[g] << (4*g); return k; }

int main(int argc, char **argv) {
    for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) { CELL[a*4+b][0] = OM[a]; CELL[a*4+b][1] = mulS(1, OM[b]); }
    for (int c = 0; c < 16; c++) for (int d = 0; d < 16; d++) { for (int g = 0; g < 8; g++) PV[c][d][g] = 0;
        for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) PV[c][d][mulS(invS(CELL[c][x]), CELL[d][y])]++; }
    for (int r = 0; r < 8; r++) for (int c = 0; c < 16; c++) shiftCell[r][c] = cellId(mulS(r, CELL[c][0]), mulS(r, CELL[c][1]));
    // automorphisms of S: s -> element of order 4 (1,3,5,7), t -> involution not the square of the image (4,6 or 2? t -> t or s^2 t)
    for (int si : {1, 3, 5, 7}) for (int ti : {4, 6}) {
        int al[8]; for (int a = 0; a < 4; a++) for (int b = 0; b < 2; b++) { int x = 0; for (int k = 0; k < a; k++) x = mulS(x, si); if (b) x = mulS(x, ti); al[a + 4*b] = x; }
        bool ok = true; int hit[8] = {0}; for (int g = 0; g < 8; g++) hit[al[g]]++; for (int g = 0; g < 8; g++) if (hit[g] != 1) ok = false;
        for (int x = 0; x < 8 && ok; x++) for (int y = 0; y < 8; y++) if (al[mulS(x, y)] != mulS(al[x], al[y])) ok = false;
        if (!ok) continue;
        for (int g = 0; g < 8; g++) autS[nAut][g] = al[g];
        for (int c = 0; c < 16; c++) autCell[nAut][c] = cellId(al[CELL[c][0]], al[CELL[c][1]]);
        nAut++;
    }
    int repA = cellId(0, 1), repB = cellId(0, 5);     // {1, s}, {1, s t}
    printf("automorphisms %d, reps %d %d\n", nAut, repA, repB);
    // orbits of the shifts on cells
    { int orb[16]; for (int c = 0; c < 16; c++) orb[c] = -1; int no = 0; for (int c = 0; c < 16; c++) if (orb[c] < 0) { for (int r = 0; r < 8; r++) orb[shiftCell[r][c]] = no; no++; } printf("shift orbits on cells: %d\n", no); }
    for (int i = 0; i < 10; i++) for (int j = i; j < 10; j++) for (int g = 0; g < 8; g++) TG[i][j][g] = (i == j) ? ((g == 0) ? 20 : (g % 2 ? 5 : 0)) : 5;
    if (argc >= 3 && !strcmp(argv[1], "plant")) {
        plantMode = true; srand(atoi(argv[2]));
        for (int i = 0; i < 10; i++) for (int j = 0; j < 10; j++) row[i][j] = rand() % 16;
        for (int i = 0; i < 10; i++) for (int j = i; j < 10; j++) { for (int g = 0; g < 8; g++) TG[i][j][g] = 0; for (int k = 0; k < 10; k++) for (int g = 0; g < 8; g++) TG[i][j][g] += PV[row[i][k]][row[j][k]][g]; }
    } else {
        for (int j = 0; j < 10; j++) row[0][j] = (j < 5) ? repA : repB;
    }
    // ---- all rows compatible with row 1 (self + cross), first cell normalised by the row shift (real mode) ----
    // half vectors: cross with row 1 (8 comps) and self (8 comps)
    struct HV { unsigned cr, se; unsigned cells; };
    auto halves = [&](int base, bool norm, vector<HV> &out, int r0) {
        int c[5];
        for (int idx = 0; idx < 1048576; idx++) { int t = idx; for (int k = 0; k < 5; k++) { c[k] = t & 15; t >>= 4; }
            if (norm && c[0] != repA && c[0] != repB) continue;
            int cr[8] = {0}, se[8] = {0}; bool ok = true;
            for (int k = 0; k < 5; k++) for (int g = 0; g < 8; g++) { cr[g] += PV[row[0][base+k]][c[k]][g]; se[g] += PV[c[k]][c[k]][g]; }
            for (int g = 0; g < 8; g++) if (cr[g] > TG[0][r0][g] || se[g] > TG[r0][r0][g] || cr[g] > 15 || se[g] > 15) { ok = false; break; }
            if (!ok) continue;
            if (se[0] > 15) { printf("overflow\n"); exit(1); }
            out.push_back({pk(cr), pk(se), (unsigned)idx}); }
    };
    // self identity coefficient is 2 per cell = 10 per half: pack would overflow 4 bits? 10 < 16 fine.
    auto listRows = [&](int r0, vector<u64> &R) {    // rows compatible with row[0] for target index r0 (plant: r0 = row index; real: any)
        vector<HV> L, Rr; halves(0, !plantMode, L, r0); halves(5, false, Rr, r0);
        unordered_map<u64, vector<unsigned>> H; H.reserve(Rr.size() * 2);
        for (auto &h : Rr) H[((u64)h.cr << 32) | h.se].push_back(h.cells);
        int tcr[8], tse[8]; for (int g = 0; g < 8; g++) { tcr[g] = TG[0][r0][g]; tse[g] = TG[r0][r0][g]; }
        for (auto &h : L) { int cr[8], se[8]; bool ok = true;
            for (int g = 0; g < 8; g++) { cr[g] = tcr[g] - (int)((h.cr >> (4*g)) & 15); se[g] = tse[g] - (int)((h.se >> (4*g)) & 15); if (cr[g] < 0 || se[g] < 0) ok = false; }
            if (!ok) continue;
            auto it = H.find(((u64)pk(cr) << 32) | pk(se)); if (it == H.end()) continue;
            for (unsigned rc : it->second) R.push_back((u64)h.cells | ((u64)rc << 20)); }
    };
    auto compat = [&](const int *a, const int *b, const int (*tg)[8], int ia, int ib) {
        int v[8] = {0}; for (int k = 0; k < 10; k++) { const int *p = PV[a[k]][b[k]]; for (int g = 0; g < 8; g++) v[g] += p[g]; }
        for (int g = 0; g < 8; g++) if (v[g] != TG[ia][ib][g]) return false; return true;
    };
    auto unpack = [&](u64 x, int *c) { for (int k = 0; k < 10; k++) { c[k] = x & 15; x >>= 4; } };
    if (plantMode) {
        // rows 2..10 in order, each from its own list; depth-first
        vector<vector<u64>> lists(10); for (int i = 1; i < 10; i++) { listRows(i, lists[i]); }
        printf("plant: list sizes"); for (int i = 1; i < 10; i++) printf(" %d", (int)lists[i].size()); printf("\n");
        u64 nsol = 0; vector<int> chosen; int cur[10][10]; memcpy(cur[0], row[0], sizeof cur[0]);
        // simple recursion
        struct Rec { static void go(int i, vector<vector<u64>> &lists, int cur[10][10], u64 &nsol) {
            if (i == 10) { nsol++; return; }
            for (u64 x : lists[i]) { int c[10]; u64 y = x; for (int k = 0; k < 10; k++) { c[k] = y & 15; y >>= 4; }
                bool ok = true;
                for (int q = 1; q < i && ok; q++) { int v[8] = {0}; for (int k = 0; k < 10; k++) for (int g = 0; g < 8; g++) v[g] += PV[cur[q][k]][c[k]][g]; for (int g = 0; g < 8; g++) if (v[g] != TG[q][i][g]) { ok = false; break; } }
                if (!ok) continue; memcpy(cur[i], c, sizeof c); go(i+1, lists, cur, nsol); } } };
        Rec::go(1, lists, cur, nsol);
        printf("PLANT seed=%s arrays found %llu\n", argv[2], nsol); return 0;
    }
    vector<u64> R; listRows(1, R);
    printf("rows compatible with row 1 (first cell normalised): %d\n", (int)R.size()); fflush(stdout);
    // ---- classes of row 2 under: automorphisms (with the induced column shifts and block swap), row shifts, column permutations in the blocks ----
    // column shift after alpha: bring alpha(T_1j) back to a rep
    int colShiftA[8], colShiftB[8]; bool swapBlk[8];
    for (int a = 0; a < nAut; a++) {
        int ca = autCell[a][repA], cb = autCell[a][repB]; int ra = -1, rb = -1, ta = -1, tb = -1;
        for (int r = 0; r < 8; r++) { int x = shiftCell[r][ca]; if (x == repA || x == repB) { ra = r; ta = x; } int y = shiftCell[r][cb]; if (y == repA || y == repB) { rb = r; tb = y; } }
        if (ta == tb) { printf("aut error\n"); return 1; }
        colShiftA[a] = ra; colShiftB[a] = rb; swapBlk[a] = (ta == repB);
    }
    auto canon = [&](const int *c) { u64 best = ~0ULL;
        for (int a = 0; a < nAut; a++) for (int r = 0; r < 8; r++) { int d[10];
            for (int k = 0; k < 10; k++) { int x = autCell[a][c[k]]; x = shiftCell[k < 5 ? colShiftA[a] : colShiftB[a]][x]; x = shiftCell[r][x]; d[k] = x; }
            if (swapBlk[a]) for (int k = 0; k < 5; k++) swap(d[k], d[5+k]);
            sort(d, d+5); sort(d+5, d+10);
            u64 v = 0; for (int k = 0; k < 10; k++) v = (v << 4) | d[k];
            if (v < best) best = v; }
        return best; };
    set<u64> classes;
    for (u64 x : R) { int c[10]; unpack(x, c); classes.insert(canon(c)); }
    printf("classes of row 2: %d\n", (int)classes.size()); fflush(stdout);
    // sanity: every class representative is itself a valid row
    int maxTotal = 0; u64 nfull = 0; int ci = 0; map<int,int> hist;
    FILE *lg = fopen("s8_classes.log", "w");
    for (u64 cv : classes) {
        int r2[10]; { u64 y = cv; for (int k = 9; k >= 0; k--) { r2[k] = y & 15; y >>= 4; } }
        if (!compat(row[0], r2, nullptr, 0, 1) || !compat(r2, r2, nullptr, 1, 1)) { printf("class rep invalid\n"); return 1; }
        // candidates: rows of R compatible with r2
        vector<vector<int>> cand;
        {   // tables over the 16^5 half rows: packed (8 bits per coefficient) vector of sum_k T_{2k}^{-1} T_k
            static vector<u64> vL(1048576), vR(1048576);
            for (int idx = 0; idx < 1048576; idx++) { int t = idx; u64 a = 0, b = 0;
                for (int k = 0; k < 5; k++) { int cc = t & 15; t >>= 4; const int *p = PV[r2[k]][cc], *q = PV[r2[5+k]][cc]; for (int g = 0; g < 8; g++) { a += (u64)p[g] << (8*g); b += (u64)q[g] << (8*g); } }
                vL[idx] = a; vR[idx] = b; }
            const u64 T5 = 0x0505050505050505ULL;
            for (u64 x : R) if (vL[x & 0xFFFFF] + vR[x >> 20] == T5) { int c[10]; unpack(x, c); if (!compat(r2, c, nullptr, 1, 2)) { printf("table error\n"); return 1; } cand.push_back(vector<int>(c, c+10)); }
        }
        int n = cand.size();
        // keep only candidates whose class is >= the class of row 2 (row 2 = the row of smallest class among rows 2..10)
        { vector<vector<int>> keep; for (auto &c : cand) if (canon(c.data()) >= cv) keep.push_back(c); cand.swap(keep); }
        int n2 = cand.size();
        // largest set of mutually compatible candidates (8 needed): depth-first with filtered lists, packed products
        static u64 PVp[16][16]; static bool pvInit = false;
        if (!pvInit) { for (int a = 0; a < 16; a++) for (int b = 0; b < 16; b++) { u64 v = 0; for (int g = 0; g < 8; g++) v += (u64)PV[a][b][g] << (8*g); PVp[a][b] = v; } pvInit = true; }
        int best = 0;
        struct Cl { static void go(const vector<vector<int>> &cand, const vector<int> &P, int size, int &best) {
            if (size > best) best = size;
            if (best >= 8) return;
            for (int idx = 0; idx < (int)P.size(); idx++) { if (size + (int)P.size() - idx <= best) return; const int *a = cand[P[idx]].data();
                vector<int> Q; for (int k = idx+1; k < (int)P.size(); k++) { const int *b = cand[P[k]].data(); u64 v = 0; for (int j = 0; j < 10; j++) v += PVp[a[j]][b[j]]; if (v == 0x0505050505050505ULL) Q.push_back(P[k]); }
                go(cand, Q, size+1, best); if (best >= 8) return; } } };
        { vector<int> P(n2); for (int a = 0; a < n2; a++) P[a] = a; Cl::go(cand, P, 0, best); }
        int total = 2 + best; hist[total]++; if (total > maxTotal) maxTotal = total; if (best >= 8) nfull++;
        fprintf(lg, "class %d rep", ci); for (int k = 0; k < 10; k++) fprintf(lg, " %d", r2[k]); fprintf(lg, " : candidates %d, with class >= this %d, max rows %d\n", n, n2, total); fflush(lg);
        ci++; if (ci % 20 == 0) { printf("class %d/%d, max rows so far %d\n", ci, (int)classes.size(), maxTotal); fflush(stdout); }
    }
    fclose(lg);
    printf("FINAL: classes %d, max number of mutually compatible rows %d (10 needed), classes reaching 10: %llu\n", (int)classes.size(), maxTotal, nfull);
    for (auto &h : hist) printf("  max rows %d : %d classes\n", h.first, h.second);
    return 0;
}

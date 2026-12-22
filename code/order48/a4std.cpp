// a4std.cpp  --  (Z4xZ4):Z3 on a plane of order 20, stage 1 (quotient by Omega, group A4 = G/Omega).
// Model (LOG.md sec.2): 20 slots x 5 levels.  Slots 0..11 = elements h of A4 (block 1: columns L1..L5),
// slots 12..15 = cosets Zg (system A: L6, M8, M9), slots 16..19 = cosets Zg (system B: L7, M10, M11).
// For each slot a bijection levels -> 5 options.  E_u(i,i') = 4 for all u != 1 and all levels i,i'.
// usage: a4std real [first last]      |  a4std plant seed
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <unordered_map>
#include <algorithm>
#include <array>
using namespace std;
typedef unsigned long long u64;
int P[12][4], MUL[12][12], INV[12], ID, RHO;
int UI[12];            // index of non-identity element 0..10, -1 for id
int NU = 11;
int cosetOf[12];       // g^{-1}(3)
int eA[4][3];          // elements of coset c: rho^t g_c
int tOf[12];           // t index of element within its coset
// cells: slot*5+opt
vector<int> REL[100][100];
int TGT[5][5][11];     // target E_u(i,i') for i<=i'
bool plantMode = false;

void buildGroup() {
    int n = 0; int p[4] = {0,1,2,3};
    do {
        int invc = 0; for (int i = 0; i < 4; i++) for (int j = i+1; j < 4; j++) if (p[i] > p[j]) invc++;
        if (invc % 2 == 0) { for (int i = 0; i < 4; i++) P[n][i] = p[i]; n++; }
    } while (next_permutation(p, p+4));
    auto find = [&](int *q) { for (int g = 0; g < 12; g++) { bool ok = true; for (int i = 0; i < 4; i++) if (P[g][i] != q[i]) ok = false; if (ok) return g; } return -1; };
    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) { int q[4]; for (int x = 0; x < 4; x++) q[x] = P[a][P[b][x]]; MUL[a][b] = find(q); }
    { int q[4] = {0,1,2,3}; ID = find(q); int r[4] = {1,2,0,3}; RHO = find(r); }
    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) if (MUL[a][b] == ID) INV[a] = b;
    int k = 0; for (int g = 0; g < 12; g++) UI[g] = (g == ID) ? -1 : k++;
    for (int g = 0; g < 12; g++) cosetOf[g] = P[INV[g]][3];
    for (int c = 0; c < 4; c++) {
        int gc = -1; for (int g = 0; g < 12; g++) if (cosetOf[g] == c) { gc = g; break; }
        int e = gc; for (int t = 0; t < 3; t++) { eA[c][t] = e; tOf[e] = t; if (cosetOf[e] != c) { printf("coset error\n"); exit(1); } e = MUL[RHO][e]; }
    }
}
void buildRel() {
    for (int a = 0; a < 100; a++) for (int b = 0; b < 100; b++) {
        int s = a/5, o = a%5, s2 = b/5, o2 = b%5;
        vector<int> &R = REL[a][b];
        if (s < 12 && s2 < 12) { if (o == o2 && s != s2) R.push_back(UI[MUL[INV[s]][s2]]); }
        else if (s >= 12 && s2 >= 12 && (s < 16) == (s2 < 16)) {
            int c = (s-12) % 4, c2 = (s2-12) % 4;
            if (o < 3 && o2 < 3) { int e = eA[c][o], e2 = eA[c2][o2]; if (e != e2) R.push_back(UI[MUL[INV[e]][e2]]); }
            else if (o >= 3 && o == o2) { for (int u = 0; u < 12; u++) if (u != ID && P[u][c2] == c) R.push_back(UI[u]); }
        }
    }
}
// ---------- rows ----------
struct Row { int o[20]; };
int rowv[5][20];                 // current rows (options per slot)
int V[5][100][11];               // V[r'][cell beta][u] = sum over cells alpha of row r' [u in REL[alpha][beta]]
u64 cnt[6]; u64 nodes = 0; u64 nsol = 0;
FILE *solf = nullptr;

void fixRow(int r) {
    for (int b = 0; b < 100; b++) { for (int u = 0; u < 11; u++) V[r][b][u] = 0;
        for (int s = 0; s < 20; s++) { int a = s*5 + rowv[r][s]; for (int u : REL[a][b]) V[r][b][u]++; } }
}
bool fullCheck(int nrows) {
    for (int i = 0; i < nrows; i++) for (int j = i; j < nrows; j++) {
        int E[11] = {0};
        for (int s = 0; s < 20; s++) for (int s2 = 0; s2 < 20; s2++) for (int u : REL[s*5+rowv[i][s]][s2*5+rowv[j][s2]]) E[u]++;
        for (int u = 0; u < 11; u++) if (E[u] != TGT[i][j][u]) return false;
    }
    for (int s = 0; s < 20; s++) { int m = 0; for (int i = 0; i < nrows; i++) { if (m >> rowv[i][s] & 1) return false; m |= 1 << rowv[i][s]; } }
    return true;
}
struct Part { int o[4]; unsigned char vec[5][11]; };   // vec[0] = self, vec[1+r'] = cross with row r'
void ext(int r);
// enumerate the option 4-tuples of system (base slot sb) for row r avoiding earlier rows
void partList(int r, int sb, vector<Part> &out) {
    int o[4];
    for (o[0] = 0; o[0] < 5; o[0]++) for (o[1] = 0; o[1] < 5; o[1]++) for (o[2] = 0; o[2] < 5; o[2]++) for (o[3] = 0; o[3] < 5; o[3]++) {
        bool ok = true;
        for (int c = 0; c < 4 && ok; c++) for (int q = 0; q < r; q++) if (rowv[q][sb+c] == o[c]) { ok = false; break; }
        if (!ok) continue;
        Part p; memcpy(p.o, o, sizeof o); memset(p.vec, 0, sizeof p.vec);
        for (int c = 0; c < 4; c++) for (int c2 = 0; c2 < 4; c2++) for (int u : REL[(sb+c)*5+o[c]][(sb+c2)*5+o[c2]]) p.vec[0][u]++;
        for (int q = 0; q < r; q++) for (int c = 0; c < 4; c++) for (int u = 0; u < 11; u++) p.vec[1+q][u] += V[q][(sb+c)*5+o[c]][u];
        for (int u = 0; u < 11 && ok; u++) { if (p.vec[0][u] > TGT[r][r][u]) ok = false; for (int q = 0; q < r; q++) if (p.vec[1+q][u] > TGT[q][r][u]) ok = false; }
        if (ok) out.push_back(p);
    }
}
struct Ctx { int r; vector<Part> A, B; unordered_map<string, vector<pair<int,int>>> hab; unordered_map<string,int> masses; int S[11]; int X[5][11]; int cap[5]; };
int UIDX[12][12];
int inv0[5];  // sorted block-1 sizes of row 0 (real mode: every later row has sorted sizes >= this)
void leaf(Ctx &c) {
    int r = c.r;
    string key((r+1)*11, '\0');
    for (int u = 0; u < 11; u++) { key[u] = (char)(TGT[r][r][u] - c.S[u]); for (int q = 0; q < r; q++) key[(1+q)*11+u] = (char)(TGT[q][r][u] - c.X[q][u]); }
    auto it = c.hab.find(key); if (it == c.hab.end()) return;
    for (auto &ab : it->second) {
        for (int k = 0; k < 4; k++) { rowv[r][12+k] = c.A[ab.first].o[k]; rowv[r][16+k] = c.B[ab.second].o[k]; }
        cnt[r+1]++;
        if (r == 4) {
            bool good = fullCheck(5);
            nsol++;
            if (solf) { fprintf(solf, "SOL check=%d", (int)good); for (int i = 0; i < 5; i++) { fprintf(solf, " |"); for (int s = 0; s < 20; s++) fprintf(solf, "%d", rowv[i][s]); } fprintf(solf, "\n"); fflush(solf); }
        } else {
            int save[12]; for (int s = 0; s < 12; s++) save[s] = rowv[r][s];
            fixRow(r); ext(r+1);
            for (int s = 0; s < 12; s++) rowv[r][s] = save[s];
        }
    }
}
void dfs(Ctx &c, int s) {
    int r = c.r; nodes++;
    if (s == 12) { leaf(c); return; }
    int used = 0; for (int q = 0; q < r; q++) used |= 1 << rowv[q][s];
    for (int o = 0; o < 5; o++) if (!(used >> o & 1) && c.cap[o] > 0) {
        int b = s*5+o; bool ok = true;
        int dS[11] = {0};
        for (int s2 = 0; s2 < s; s2++) if (rowv[r][s2] == o) { dS[UIDX[s2][s]]++; dS[UIDX[s][s2]]++; }
        for (int u = 0; u < 11; u++) if (c.S[u] + dS[u] > TGT[r][r][u]) { ok = false; break; }
        if (ok) for (int q = 0; q < r && ok; q++) for (int u = 0; u < 11; u++) if (c.X[q][u] + V[q][b][u] > TGT[q][r][u]) { ok = false; break; }
        if (!ok) continue;
        for (int u = 0; u < 11; u++) { c.S[u] += dS[u]; for (int q = 0; q < r; q++) c.X[q][u] += V[q][b][u]; }
        rowv[r][s] = o; c.cap[o]--;
        dfs(c, s+1);
        c.cap[o]++;
        for (int u = 0; u < 11; u++) { c.S[u] -= dS[u]; for (int q = 0; q < r; q++) c.X[q][u] -= V[q][b][u]; }
    }
}
void ext(int r) {
    Ctx c; c.r = r; memset(c.S, 0, sizeof c.S); memset(c.X, 0, sizeof c.X);
    partList(r, 12, c.A); partList(r, 16, c.B);
    if (c.A.empty() || c.B.empty()) return;
    for (int i = 0; i < (int)c.A.size(); i++) for (int j = 0; j < (int)c.B.size(); j++) {
        string key((r+1)*11, '\0'); string mk(r+1, '\0'); bool ok = true;
        for (int q = 0; q <= r && ok; q++) { int tot = 0; for (int u = 0; u < 11; u++) { int v = c.A[i].vec[q][u] + c.B[j].vec[q][u]; int t = (q == 0) ? TGT[r][r][u] : TGT[q-1][r][u]; if (v > t) { ok = false; break; } key[q*11+u] = (char)v; tot += v; } mk[q] = (char)tot; }
        if (!ok) continue;
        c.hab[key].push_back({i, j}); c.masses[mk] = 1;
    }
    if (c.hab.empty()) return;
    int totS = 0, totX[5] = {0}; for (int u = 0; u < 11; u++) { totS += TGT[r][r][u]; for (int q = 0; q < r; q++) totX[q] += TGT[q][r][u]; }
    int prevSz[5][5]; int room[5]; for (int j = 0; j < 5; j++) room[j] = 12;
    for (int q = 0; q < r; q++) { for (int j = 0; j < 5; j++) prevSz[q][j] = 0; for (int s = 0; s < 12; s++) prevSz[q][rowv[q][s]]++; for (int j = 0; j < 5; j++) room[j] -= prevSz[q][j]; }
    int a[5];
    for (a[0] = 0; a[0] <= room[0]; a[0]++) for (a[1] = 0; a[1] <= room[1]; a[1]++) for (a[2] = 0; a[2] <= room[2]; a[2]++) for (a[3] = 0; a[3] <= room[3]; a[3]++) {
        a[4] = 12 - a[0] - a[1] - a[2] - a[3]; if (a[4] < 0 || a[4] > room[4]) continue;
        string mk(r+1, '\0'); int m = totS; for (int j = 0; j < 5; j++) m -= a[j]*(a[j]-1); if (m < 0) continue; mk[0] = (char)m;
        bool ok = true;
        for (int q = 0; q < r; q++) { int x = totX[q]; for (int j = 0; j < 5; j++) x -= prevSz[q][j]*a[j]; if (x < 0) { ok = false; break; } mk[1+q] = (char)x; }
        if (!ok || !c.masses.count(mk)) continue;
        if (!plantMode) { int t[5]; memcpy(t, a, sizeof t); sort(t, t+5, greater<int>()); if (lexicographical_compare(t, t+5, inv0, inv0+5)) continue; }
        memcpy(c.cap, a, sizeof a);
        dfs(c, 0);
    }
}
// ---------- row 1 enumeration (real mode) ----------
struct Cfg { int o[4]; int v[11]; };
vector<Cfg> PA;
unordered_map<unsigned, vector<pair<short,short>>> HAB;
unsigned pack5(const int *v) { unsigned k = 0; for (int u = 0; u < 11; u++) k = k*5 + v[u]; return k; }
vector<Row> row1;
u64 rawRows = 0, rawParts = 0, canonParts = 0;
int f[12];
void cfgAct(const int *o, int p, int z, int sw, int *out) {   // right translation by p (e -> e p^{-1}), then Z-left shift z, swap 3<->4 if sw
    for (int c = 0; c < 4; c++) {
        int c2 = P[p][c]; int x = o[c];
        if (x < 3) { int e2 = MUL[eA[c][x]][INV[p]]; if (cosetOf[e2] != c2) { printf("act error\n"); exit(1); } x = (tOf[e2] + z) % 3; }
        else if (sw) x = 7 - x;
        out[c2] = x;
    }
}
void rgsLeaf() {
    rawParts++;
    int s[11] = {0};
    for (int h = 0; h < 12; h++) for (int h2 = 0; h2 < 12; h2++) if (h != h2 && f[h] == f[h2]) s[UI[MUL[INV[h]][h2]]]++;
    int need[11]; for (int u = 0; u < 11; u++) { need[u] = 4 - s[u]; if (need[u] < 0) return; }
    auto it = HAB.find(pack5(need)); if (it == HAB.end()) return;
    int nb = 0; for (int h = 0; h < 12; h++) nb = max(nb, f[h]+1);
    u64 lab = 1; for (int i = 0; i < nb; i++) lab *= (5-i);
    rawRows += lab * it->second.size();
    // canonical under (g,p)?
    vector<int> stabP;
    for (int g = 0; g < 12; g++) for (int p = 0; p < 12; p++) {
        int f2[12]; for (int h = 0; h < 12; h++) f2[MUL[MUL[g][h]][INV[p]]] = f[h];
        int relab[5] = {-1,-1,-1,-1,-1}, k = 0, cmp = 0;
        for (int h = 0; h < 12 && cmp == 0; h++) { if (relab[f2[h]] < 0) relab[f2[h]] = k++; int x = relab[f2[h]]; if (x < f[h]) cmp = -1; else if (x > f[h]) cmp = 1; }
        if (cmp < 0) return;
        if (cmp == 0) stabP.push_back(p);
    }
    canonParts++;
    sort(stabP.begin(), stabP.end()); stabP.erase(unique(stabP.begin(), stabP.end()), stabP.end());
    for (auto &ab : it->second) {
        const int *a = PA[ab.first].o, *b = PA[ab.second].o;
        int cur[8]; memcpy(cur, a, 16); memcpy(cur+4, b, 16);
        bool canon = true;
        for (int p : stabP) { for (int za = 0; za < 3 && canon; za++) for (int zb = 0; zb < 3 && canon; zb++) for (int sa = 0; sa < 2 && canon; sa++) for (int sb = 0; sb < 2 && canon; sb++) for (int sw = 0; sw < 2 && canon; sw++) {
            int im[8]; cfgAct(a, p, za, sa, sw ? im+4 : im); cfgAct(b, p, zb, sb, sw ? im : im+4);
            for (int i = 0; i < 8; i++) { if (im[i] < cur[i]) { canon = false; break; } if (im[i] > cur[i]) break; }
        } if (!canon) break; }
        if (!canon) continue;
        Row R; for (int h = 0; h < 12; h++) R.o[h] = f[h]; for (int i = 0; i < 8; i++) R.o[12+i] = cur[i];
        row1.push_back(R);
    }
}
int sR[11];
void rgs(int h, int nb) {
    if (h == 12) { rgsLeaf(); return; }
    for (int j = 0; j <= nb && j < 5; j++) {
        int d[11] = {0}; bool ok = true;
        for (int h2 = 0; h2 < h; h2++) if (f[h2] == j) { d[UI[MUL[INV[h2]][h]]]++; d[UI[MUL[INV[h]][h2]]]++; }
        for (int u = 0; u < 11; u++) if (sR[u] + d[u] > 4) { ok = false; break; }
        if (!ok) continue;
        for (int u = 0; u < 11; u++) sR[u] += d[u];
        f[h] = j; rgs(h+1, max(nb, j+1));
        for (int u = 0; u < 11; u++) sR[u] -= d[u];
    }
}
void enumRow1() {
    int o[4];
    for (o[0] = 0; o[0] < 5; o[0]++) for (o[1] = 0; o[1] < 5; o[1]++) for (o[2] = 0; o[2] < 5; o[2]++) for (o[3] = 0; o[3] < 5; o[3]++) {
        Cfg c; memcpy(c.o, o, sizeof o); memset(c.v, 0, sizeof c.v); bool ok = true;
        for (int a = 0; a < 4; a++) for (int b = 0; b < 4; b++) for (int u : REL[(12+a)*5+o[a]][(12+b)*5+o[b]]) c.v[u]++;
        for (int u = 0; u < 11; u++) if (c.v[u] > 4) ok = false;
        if (ok) PA.push_back(c);
    }
    for (int a = 0; a < (int)PA.size(); a++) for (int b = 0; b < (int)PA.size(); b++) {
        int v[11]; bool ok = true; for (int u = 0; u < 11; u++) { v[u] = PA[a].v[u] + PA[b].v[u]; if (v[u] > 4) ok = false; }
        if (ok) HAB[pack5(v)].push_back({(short)a, (short)b});
    }
    memset(sR, 0, sizeof sR); rgs(0, 0);
}
int main(int argc, char **argv) {
    buildGroup(); buildRel();
    for (int a = 0; a < 12; a++) for (int b = 0; b < 12; b++) UIDX[a][b] = (a == b) ? 0 : UI[MUL[INV[a]][b]];
    if (argc >= 3 && !strcmp(argv[1], "plant")) {
        plantMode = true; srand(atoi(argv[2]));
        int pl[5][20];
        for (int s = 0; s < 20; s++) { int p[5] = {0,1,2,3,4}; for (int i = 4; i > 0; i--) { int j = rand() % (i+1); swap(p[i], p[j]); } for (int i = 0; i < 5; i++) pl[i][s] = p[i]; }
        for (int i = 0; i < 5; i++) for (int j = i; j < 5; j++) { for (int u = 0; u < 11; u++) TGT[i][j][u] = 0;
            for (int s = 0; s < 20; s++) for (int s2 = 0; s2 < 20; s2++) for (int u : REL[s*5+pl[i][s]][s2*5+pl[j][s2]]) TGT[i][j][u]++; }
        for (int s = 0; s < 20; s++) rowv[0][s] = pl[0][s];
        solf = stdout; fixRow(0); ext(1);
        printf("PLANT seed=%s rows2=%llu rows3=%llu rows4=%llu rows5=%llu nsol=%llu nodes=%llu\n", argv[2], cnt[2], cnt[3], cnt[4], cnt[5], nsol, nodes);
        printf("planted:"); for (int i = 0; i < 5; i++) { printf(" |"); for (int s = 0; s < 20; s++) printf("%d", pl[i][s]); } printf("\n");
        return 0;
    }
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) for (int u = 0; u < 11; u++) TGT[i][j][u] = 4;
    enumRow1();
    printf("A-configs %d, AB-keys %d\n", (int)PA.size(), (int)HAB.size());
    printf("partitions(self<=4) %llu, canonical %llu, raw rows (ordered columns) %llu, row-1 representatives %d\n", rawParts, canonParts, rawRows, (int)row1.size());
    fflush(stdout);
    if (argc >= 2 && !strcmp(argv[1], "list")) { for (auto &R : row1) { for (int s = 0; s < 20; s++) printf("%d", R.o[s]); printf("\n"); } return 0; }
    int first = 0, last = (int)row1.size();
    if (argc >= 4) { first = atoi(argv[2]); last = min(last, atoi(argv[3])); }
    // resume
    char ckn[64]; sprintf(ckn, "a4std_%d_%d.ck", first, last);
    int done = first; u64 t2 = 0, t3 = 0, t4 = 0, t5 = 0, tn = 0;
    if (FILE *ck = fopen(ckn, "r")) { int d; u64 a, b, c, e, n; while (fscanf(ck, "%d %llu %llu %llu %llu %llu", &d, &a, &b, &c, &e, &n) == 6) { done = d; t2 = a; t3 = b; t4 = c; t5 = e; tn = n; } fclose(ck); }
    char sn[64]; sprintf(sn, "a4std_%d_%d.sol", first, last); solf = fopen(sn, "a");
    for (int i = done; i < last; i++) {
        memset(cnt, 0, sizeof cnt); nodes = 0;
        for (int s = 0; s < 20; s++) rowv[0][s] = row1[i].o[s];
        { int t[5] = {0}; for (int s = 0; s < 12; s++) t[rowv[0][s]]++; sort(t, t+5, greater<int>()); memcpy(inv0, t, sizeof t); }
        fixRow(0); ext(1);
        t2 += cnt[2]; t3 += cnt[3]; t4 += cnt[4]; t5 += cnt[5]; tn += nodes;
        FILE *ck = fopen(ckn, "a"); fprintf(ck, "%d %llu %llu %llu %llu %llu\n", i+1, t2, t3, t4, t5, tn); fclose(ck);
        if ((i+1) % 50 == 0 || i+1 == last) { printf("done %d/%d rows2=%llu rows3=%llu rows4=%llu rows5=%llu nodes=%llu\n", i+1, last, t2, t3, t4, t5, tn); fflush(stdout); }
    }
    printf("FINAL range %d..%d rows2=%llu rows3=%llu rows4=%llu rows5(solutions)=%llu\n", first, last, t2, t3, t4, t5);
    return 0;
}

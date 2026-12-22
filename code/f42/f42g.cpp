// f42g.cpp — generic version of f42.cpp (LOG §2, §4) for controls.
// Group Z_p ⋊ <kappa>, kappa^m' = t an elation inverting Z_p, psi = kappa^2 of order m acting on Z_p by i -> mu*i,
// Z_p has 1 + 2e orbits on L (e = 0 or 1), n = p(1+2e) - 1. Lines through c_0 other than L, A_0: NL = n - 1 = 1 + norb*m.
// Columns: A_j (j = 1..(p-1)/2), and if e = 1: B_i (i in Z_p). Label column: B_0 if e = 1, else A_{labA} (must be mu-fixed).
// psi on line/value indices: 0 fixed, 1+m(o-1)+s -> 1+m(o-1)+(s+1)%m.
// Equivariance: (psi r, A_{|mu j|}) = psi (r, A_j); (psi r, B_{mu i}) = psi (r, B_i).
// Pair condition for lines l != l', k = 1..(p-1)/2: exactly one equal pair among
//   A: i in Z_p\{0,k}: (l, A|i|) vs (l', A|i-k|);  B: i in Z_p: (l,B_i) vs (l',B_{i-k}) and (l,B_i) vs (l',B_{i+k}).
// Usage: f42g p mu e m labA mode ...
//   mode all | enum D file | task file idx startOrbit | verify file
// env NOVSYM=1: no value symmetry.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
using namespace std;
typedef unsigned long long u64;
const int MAXL = 40, MAXC = 24, MAXP = 80;
int p, mu, e, m, labA, NL, NC, nA, norb, labcol;
int cellv[MAXL][MAXC];
int usedcol[MAXC][MAXL];
int colimg[MAXC];
struct PairList { int n; int c1[MAXP], c2[MAXP]; } PL[12];
int cntA[MAXL], cntB[MAXL];
bool novsym = false, novsymA = false, novsymB = false;
u64 nodes = 0, sols = 0, depthcnt[16];
int ordmode = 0;
FILE *enumf = nullptr; int enumDepth = -100;
int target; // p - 1 = 4a + 2b

int psi(int x) { if (x == 0) return 0; int o = (x - 1) / m, s = (x - 1) % m; return 1 + m * o + (s + 1) % m; }
int orb(int x) { return (x - 1) / m + 1; }
int absi(int i) { i %= p; if (i < 0) i += p; return i <= (p - 1) / 2 ? i : p - i; }
void init() {
    nA = (p - 1) / 2; NC = nA + (e ? p : 0); NL = p * (1 + 2 * e) - 2; norb = (NL - 1) / m;
    if ((NL - 1) % m) { fprintf(stderr, "bad m\n"); exit(1); }
    labcol = e ? nA : labA - 1; target = p - 1;
    for (int j = 1; j <= nA; j++) colimg[j - 1] = absi(mu * j) - 1;
    if (e) for (int i = 0; i < p; i++) colimg[nA + i] = nA + (mu * i) % p;
    if (colimg[labcol] != labcol) { fprintf(stderr, "label column not mu-fixed\n"); exit(1); }
    for (int k = 1; k <= nA; k++) {
        PairList &q = PL[k]; q.n = 0;
        for (int i = 1; i < p; i++) { if (i == k) continue; q.c1[q.n] = absi(i) - 1; q.c2[q.n] = absi(i - k) - 1; q.n++; }
        if (e) for (int i = 0; i < p; i++) {
            q.c1[q.n] = nA + i; q.c2[q.n] = nA + ((i - k) % p + p) % p; q.n++;
            q.c1[q.n] = nA + i; q.c2[q.n] = nA + (i + k) % p; q.n++;
        }
    }
}
bool checkPair(int l, int mm) {
    const int *x = cellv[l], *y = cellv[mm];
    bool full = true;
    for (int c = 0; c < NC; c++) if (x[c] < 0 || y[c] < 0) { full = false; break; }
    for (int k = 1; k <= nA; k++) {
        const PairList &q = PL[k]; int cnt = 0, open = 0;
        for (int j = 0; j < q.n; j++) {
            int a = x[q.c1[j]], b = y[q.c2[j]];
            if (a < 0 || b < 0) open++; else if (a == b) cnt++;
        }
        if (cnt > 1) return false;
        if (cnt + open < 1) return false;
    }
    int a = 0, b = 0;
    for (int i = 0; i < nA; i++) if (x[i] >= 0) for (int j = 0; j < nA; j++) if (x[i] == y[j]) a++;
    for (int i = nA; i < NC; i++) if (x[i] >= 0) for (int j = nA; j < NC; j++) if (x[i] == y[j]) b++;
    if (4 * a + 2 * b > target) return false;
    if (full && 4 * a + 2 * b != target) return false;
    return true;
}
void cnt(int c, int v, int d) {
    if (v > 0 && c != labcol) { if (c < nA) cntA[orb(v)] += d; else cntB[orb(v)] += d; }
}
struct Asg { int l, c, v; };
bool tryAssign(int r, int c, int v, Asg as[], int &done) {
    done = 0;
    int l = r, cc = c, vv = v;
    for (int t = 0; t < m; t++) {
        if (cellv[l][cc] >= 0) {
            if (cellv[l][cc] != vv) return false;
        } else {
            if (usedcol[cc][vv]) return false;
            const int *x = cellv[l];
            if (cc < nA) { for (int j = 0; j < nA; j++) if (x[j] == vv) return false; }
            else { for (int j = nA; j < NC; j++) if (x[j] == vv) return false; }
            cellv[l][cc] = vv; usedcol[cc][vv]++; cnt(cc, vv, +1);
            as[done++] = {l, cc, vv};
        }
        l = psi(l); vv = psi(vv); cc = colimg[cc];
    }
    for (int t = 0; t < done; t++) {
        int ll = as[t].l;
        bool dup = false; for (int u = 0; u < t; u++) if (as[u].l == ll) dup = true;
        if (dup) continue;
        for (int q = 0; q < NL; q++) if (q != ll) if (!checkPair(ll, q)) return false;
    }
    return true;
}
void undo(Asg as[], int done) {
    for (int t = done - 1; t >= 0; t--) { Asg &a = as[t]; cellv[a.l][a.c] = -1; usedcol[a.c][a.v]--; cnt(a.c, a.v, -1); }
}
void dumpState(FILE *f) {
    for (int l = 0; l < NL; l++) for (int c = 0; c < NC; c++) fprintf(f, "%d ", cellv[l][c]);
    fprintf(f, "\n");
}
void solveLine(int o);
void fillCells(int o) {
    int r = o == 0 ? 0 : 1 + m * (o - 1);
    int best = -1, bestn = 1000;
    if (ordmode == 0) {
        for (int c = 0; c < NC; c++) if (cellv[r][c] < 0) {
            int n = 0;
            for (int v = 0; v < NL; v++) if (!usedcol[c][v]) n++;
            if (n < bestn) { bestn = n; best = c; }
        }
    } else if (ordmode == 1) { // fixed order, columns descending
        for (int c = NC - 1; c >= 0; c--) if (cellv[r][c] < 0) { best = c; break; }
    } else { // fixed order, columns ascending
        for (int c = 0; c < NC; c++) if (cellv[r][c] < 0) { best = c; break; }
    }
    if (best < 0) { solveLine(o + 1); return; }
    int c = best;
    bool seenUntouched = false;
    bool labType = (labcol < nA) == (c < nA); // values of this column are of the label type
    for (int v = 0; v < NL; v++) {
        if (usedcol[c][v]) continue;
        if (!novsym && !(c < nA ? novsymA : novsymB) && v > 0) {
            int ov = orb(v);
            bool untouched = (c < nA ? cntA[ov] == 0 : cntB[ov] == 0);
            if (labType && ov <= o) untouched = false;
            if (untouched) { if (seenUntouched || (v - 1) % m != 0) continue; seenUntouched = true; }
        }
        Asg as[8]; int done;
        nodes++;
        if (tryAssign(r, c, v, as, done)) fillCells(o);
        undo(as, done);
    }
}
void solveLine(int o) {
    depthcnt[o]++;
    if (o - 1 == enumDepth) { if (enumf) dumpState(enumf); return; }
    if (o > norb) { sols++; if (sols <= 20) { printf("SOLUTION: "); dumpState(stdout); fflush(stdout); } return; }
    fillCells(o);
}
void loadState(const char *fn, int idx) {
    FILE *f = fopen(fn, "r"); static char buf[1 << 16]; int ln = 0; bool ok = false;
    while (fgets(buf, sizeof buf, f)) { if (ln == idx) { ok = true; break; } ln++; }
    fclose(f); if (!ok) { fprintf(stderr, "no such state\n"); exit(1); }
    memset(usedcol, 0, sizeof usedcol); memset(cntA, 0, sizeof cntA); memset(cntB, 0, sizeof cntB);
    char *q = buf;
    for (int l = 0; l < NL; l++) for (int c = 0; c < NC; c++) {
        int v = strtol(q, &q, 10); cellv[l][c] = v;
        if (v >= 0) { usedcol[c][v]++; cnt(c, v, +1); }
    }
}
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: f42g p mu e m labA mode ...\n"); return 1; }
    p = atoi(argv[1]); mu = atoi(argv[2]); e = atoi(argv[3]); m = atoi(argv[4]); labA = atoi(argv[5]);
    string mode = argv[6];
    init();
    if (getenv("ORD")) ordmode = atoi(getenv("ORD"));
    if (getenv("STOPD")) enumDepth = atoi(getenv("STOPD"));
    novsym = getenv("NOVSYM") != nullptr; novsymA = getenv("NOVSYMA") != nullptr; novsymB = getenv("NOVSYMB") != nullptr;
    memset(cellv, -1, sizeof cellv); memset(usedcol, 0, sizeof usedcol);
    for (int l = 0; l < NL; l++) { cellv[l][labcol] = l; usedcol[labcol][l]++; }
    if (mode == "all") solveLine(0);
    else if (mode == "enum") { enumDepth = atoi(argv[7]); enumf = fopen(argv[8], "w"); solveLine(0); fclose(enumf); }
    else if (mode == "task") { loadState(argv[7], atoi(argv[8])); solveLine(atoi(argv[9])); printf("task %s ", argv[8]); }
    else if (mode == "verify") {
        loadState(argv[7], 0);
        bool ok = true;
        for (int l = 0; l < NL; l++) for (int c = 0; c < NC; c++) {
            if (cellv[l][c] < 0 || cellv[l][c] >= NL) { ok = false; printf("bad cell %d %d\n", l, c); }
            if (cellv[psi(l)][colimg[c]] != psi(cellv[l][c])) { ok = false; printf("equivariance fails at %d %d\n", l, c); }
        }
        for (int c = 0; c < NC; c++) for (int v = 0; v < NL; v++) if (usedcol[c][v] != 1) { ok = false; printf("column %d not a bijection\n", c); break; }
        for (int l = 0; l < NL; l++) { if (cellv[l][labcol] != l) { ok = false; printf("label fails %d\n", l); } }
        for (int l = 0; l < NL; l++) {
            for (int i = 0; i < nA; i++) for (int j = 0; j < i; j++) if (cellv[l][i] == cellv[l][j]) { ok = false; printf("A not distinct %d\n", l); }
            for (int i = nA; i < NC; i++) for (int j = nA; j < i; j++) if (cellv[l][i] == cellv[l][j]) { ok = false; printf("B not injective %d\n", l); }
        }
        int bad = 0;
        for (int l = 0; l < NL; l++) for (int q = 0; q < NL; q++) if (l != q && !checkPair(l, q)) bad++;
        printf("verify: %s, bad pairs %d\n", ok ? "structure ok" : "STRUCTURE FAILS", bad);
        return 0;
    }
    printf("nodes %llu sols %llu depth:", nodes, sols);
    for (int i = 0; i <= norb + 1 && i < 16; i++) printf(" %llu", depthcnt[i]);
    printf("\n");
    return 0;
}

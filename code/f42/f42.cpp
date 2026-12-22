// f42.cpp — F42 = Z7 ⋊ Z6 on a plane of order 20: the pencil at c_0 (LOG §2).
// 19 lines through c_0 (other than L, A_0). Line r: A-cells y1,y2,y3 (values in Y_A', 19 values),
// B-cells b0..b6 (values in Y_B' = lines, b0 = r).
// psi: line/value index 0 fixed, 1+3(o-1)+s -> 1+3(o-1)+(s+1)%3.
// Equivariance: (psi r, A2) = psi (r, A1); (psi r, A3) = psi (r, A2); (psi r, A1) = psi (r, A3);
//               (psi r, B_{2i}) = psi (r, B_i).
// Condition for lines l != l', k = 1,2,3: exactly one equal pair among
//   A: i in Z7\{0,k}: (l, A|i|) vs (l', A|i-k|);  B: i in Z7: (l,B_i) vs (l',B_{i-k}) and (l,B_i) vs (l',B_{i+k}).
// Within a line: y1,y2,y3 distinct, b injective. Each column is a bijection.
// Usage: f42 [mode] ...   mode "all": full search. mode "enum D": print states after D line orbits.
//        mode "task file idx": continue from state idx in file.  NOVSYM=1 env disables value symmetry.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
using namespace std;
typedef unsigned long long u64;
const int NL = 19, NC = 10; // cols 0..2 = A1..A3, 3..9 = B0..B6
int cellv[NL][NC];
int usedcol[NC][NL]; // count of value in column
int psi(int x) { if (x == 0) return 0; int o = (x - 1) / 3, s = (x - 1) % 3; return 1 + 3 * o + (s + 1) % 3; }
struct PairList { int n; int c1[19], c2[19]; } PL[4]; // k=1..3
int absi(int i) { i %= 7; if (i < 0) i += 7; return i <= 3 ? i : 7 - i; }
int cntA[7], cntB[7]; // usage count of value orbits (o = 1..6), excluding column B0
bool novsym = false;
u64 nodes = 0, sols = 0, depthcnt[8];
int maxOrb = 6;
FILE *enumf = nullptr; int enumDepth = -1;

void initPL() {
    for (int k = 1; k <= 3; k++) {
        PairList &p = PL[k]; p.n = 0;
        for (int i = 1; i < 7; i++) { if (i == k) continue; p.c1[p.n] = absi(i) - 1; p.c2[p.n] = absi(i - k) - 1; p.n++; }
        for (int i = 0; i < 7; i++) {
            p.c1[p.n] = 3 + i; p.c2[p.n] = 3 + ((i - k) % 7 + 7) % 7; p.n++;
            p.c1[p.n] = 3 + i; p.c2[p.n] = 3 + (i + k) % 7; p.n++;
        }
    }
}
// check pair of distinct lines
bool checkPair(int l, int m) {
    const int *x = cellv[l], *y = cellv[m];
    bool full = true;
    for (int c = 0; c < NC; c++) if (x[c] < 0 || y[c] < 0) { full = false; break; }
    for (int k = 1; k <= 3; k++) {
        const PairList &p = PL[k]; int cnt = 0, open = 0;
        for (int j = 0; j < p.n; j++) {
            int a = x[p.c1[j]], b = y[p.c2[j]];
            if (a < 0 || b < 0) open++; else if (a == b) cnt++;
        }
        if (cnt > 1) return false;
        if (cnt + open < 1) return false;
    }
    // derived: a = |A-set ∩ A-set|, b = |B-set ∩ B-set|, 2a + b = 3
    int a = 0, b = 0;
    for (int i = 0; i < 3; i++) if (x[i] >= 0) for (int j = 0; j < 3; j++) if (x[i] == y[j]) a++;
    for (int i = 3; i < 10; i++) if (x[i] >= 0) for (int j = 3; j < 10; j++) if (x[i] == y[j]) b++;
    if (a >= 2 || b > 3 || (a == 1 && b > 1)) return false;
    if (full && 2 * a + b != 3) return false;
    return true;
}
struct Asg { int l, c, v; };
// expand a rep cell assignment into its 3 images
void images(int r, int c, int v, Asg out[3]) {
    int l = r, cc = c, vv = v;
    for (int t = 0; t < 3; t++) {
        out[t] = {l, cc, vv};
        l = psi(l); vv = psi(vv);
        if (cc < 3) cc = (cc + 1) % 3; else cc = 3 + (2 * (cc - 3)) % 7;
    }
}
bool tryAssign(int r, int c, int v, Asg as[3], int &done) {
    images(r, c, v, as); done = 0;
    for (int t = 0; t < 3; t++) {
        Asg &a = as[t];
        if (cellv[a.l][a.c] >= 0) { // only for line 0 (fixed by psi)
            return false;
        }
        // column bijection
        if (usedcol[a.c][a.v]) return false;
        // in-line distinctness
        const int *x = cellv[a.l];
        if (a.c < 3) { for (int j = 0; j < 3; j++) if (x[j] == a.v) return false; }
        else { for (int j = 3; j < 10; j++) if (x[j] == a.v) return false; }
        cellv[a.l][a.c] = a.v; usedcol[a.c][a.v]++; done++;
        if (a.v > 0) { if (a.c < 3) cntA[(a.v - 1) / 3 + 1]++; else if (a.c > 3) cntB[(a.v - 1) / 3 + 1]++; }
    }
    for (int t = 0; t < 3; t++) {
        int l = as[t].l;
        for (int m = 0; m < NL; m++) if (m != l) if (!checkPair(l, m)) return false;
    }
    return true;
}
void undo(Asg as[3], int done) {
    for (int t = done - 1; t >= 0; t--) {
        Asg &a = as[t];
        cellv[a.l][a.c] = -1; usedcol[a.c][a.v]--;
        if (a.v > 0) { if (a.c < 3) cntA[(a.v - 1) / 3 + 1]--; else if (a.c > 3) cntB[(a.v - 1) / 3 + 1]--; }
    }
}
void dumpState(FILE *f) {
    for (int l = 0; l < NL; l++) for (int c = 0; c < NC; c++) fprintf(f, "%d ", cellv[l][c]);
    fprintf(f, "\n");
}
void solveLine(int o);
void fillCells(int o) {
    int r = 1 + 3 * (o - 1);
    // pick the unassigned cell with the smallest cheap domain
    int best = -1, bestn = 1000;
    for (int c = 0; c < NC; c++) if (cellv[r][c] < 0) {
        int n = 0;
        for (int v = 0; v < NL; v++) if (!usedcol[c][v]) n++;
        // prefer B cells slightly? keep simple
        if (n < bestn) { bestn = n; best = c; }
    }
    if (best < 0) { solveLine(o + 1); return; }
    int c = best;
    // value symmetry: untouched orbits
    bool seenUntouched = false;
    for (int v = 0; v < NL; v++) {
        if (usedcol[c][v]) continue;
        if (!novsym && v > 0) {
            int ov = (v - 1) / 3 + 1;
            bool untouched;
            if (c < 3) untouched = (cntA[ov] == 0);
            else untouched = (cntB[ov] == 0 && ov > o);
            if (untouched) { if (seenUntouched || (v - 1) % 3 != 0) continue; seenUntouched = true; }
        }
        Asg as[3]; int done;
        nodes++;
        if (tryAssign(r, c, v, as, done)) fillCells(o);
        undo(as, done);
    }
}
void solveLine(int o) {
    depthcnt[o - 1]++;
    if (o - 1 == enumDepth) { dumpState(enumf); return; }
    if (o > maxOrb) { sols++; printf("SOLUTION: "); dumpState(stdout); fflush(stdout); return; }
    fillCells(o);
}
void initState() {
    memset(cellv, -1, sizeof cellv); memset(usedcol, 0, sizeof usedcol);
    memset(cntA, 0, sizeof cntA); memset(cntB, 0, sizeof cntB);
    auto put = [&](int l, int c, int v) {
        cellv[l][c] = v; usedcol[c][v]++;
        if (v > 0) { if (c < 3) cntA[(v - 1) / 3 + 1]++; else if (c > 3) cntB[(v - 1) / 3 + 1]++; }
    };
    for (int l = 0; l < NL; l++) put(l, 3, l); // b0 = own label
    // f_0: y = (1,0),(1,1),(1,2); b1=(1,0), b2=(1,1), b4=(1,2); b3=(2,0), b6=(2,1), b5=(2,2)
    put(0, 0, 1); put(0, 1, 2); put(0, 2, 3);
    put(0, 3 + 1, 1); put(0, 3 + 2, 2); put(0, 3 + 4, 3);
    put(0, 3 + 3, 4); put(0, 3 + 6, 5); put(0, 3 + 5, 6);
}
int main(int argc, char **argv) {
    initPL();
    novsym = getenv("NOVSYM") != nullptr;
    string mode = argc > 1 ? argv[1] : "all";
    initState();
    if (mode == "all") { solveLine(1); }
    else if (mode == "enum") {
        enumDepth = atoi(argv[2]); enumf = fopen(argv[3], "w"); solveLine(1); fclose(enumf);
    } else if (mode == "task") {
        // task file idx startOrbit
        FILE *f = fopen(argv[2], "r"); int idx = atoi(argv[3]); int so = atoi(argv[4]);
        char buf[4096]; int ln = 0; bool ok = false;
        while (fgets(buf, sizeof buf, f)) { if (ln == idx) { ok = true; break; } ln++; }
        fclose(f); if (!ok) { fprintf(stderr, "no such task\n"); return 1; }
        memset(usedcol, 0, sizeof usedcol); memset(cntA, 0, sizeof cntA); memset(cntB, 0, sizeof cntB);
        char *p = buf;
        for (int l = 0; l < NL; l++) for (int c = 0; c < NC; c++) {
            int v = strtol(p, &p, 10); cellv[l][c] = v;
            if (v >= 0) { usedcol[c][v]++; if (v > 0) { if (c < 3) cntA[(v - 1) / 3 + 1]++; else if (c > 3) cntB[(v - 1) / 3 + 1]++; } }
        }
        solveLine(so);
        printf("task %d ", idx);
    }
    printf("nodes %llu sols %llu depth:", nodes, sols);
    for (int i = 0; i < 8; i++) printf(" %llu", depthcnt[i]);
    printf("\n");
    return 0;
}

// ctl.cpp -- controls for cand.cpp.
// (1) brute force 3+1: for class c and subgroup k, loop B1 (translation rep), B2, B3 over all cells,
//     solve for B4 by a table of direct 25-coordinate difference vectors (no quotient pushforwards),
//     count all rows (all 25 translates, deduplicated).
// (2) symmetry invariance: apply a random symmetry g to row 1 (matrix fixing K0, column permutation,
//     cellwise translations keeping 0) and count candidates per k with the same brute force; the counts
//     must be the counts for row 1 permuted by the action of g on subgroups.
// usage: ctl.exe c  [sym]
#include "z10.h"
#include <set>
#include <map>
typedef std::array<Cell, 4> Row;

static std::vector<Cell> TK[6];
static int count_k(const Cell A[4], int k, std::set<Row>* outset) {
    const std::vector<Cell>& T = TK[k];
    // vector for one cell x in column j: self diffs (25) and cross diffs with A_j (25) -> 50 ints
    static int V[4][3125][50];
    for (int j = 0; j < 4; j++) for (int x = 0; x < 3125; x++) {
        int d[25]; diffcount(T[x], T[x], d); for (int q = 0; q < 25; q++) V[j][x][q] = d[q];
        diffcount(A[j], T[x], d); for (int q = 0; q < 25; q++) V[j][x][25 + q] = d[q];
    }
    int tgt[50]; for (int q = 0; q < 25; q++) { tgt[q] = q == 0 ? 20 : (INSUB[k][q] ? 0 : 4); tgt[25 + q] = 4; }
    // map for column 4: vector -> list of x
    std::map<std::vector<int>, std::vector<int>> M4;
    for (int x = 0; x < 3125; x++) M4[std::vector<int>(V[3][x], V[3][x] + 50)].push_back(x);
    std::vector<int> reps;
    for (int x = 0; x < 3125; x++) { bool r = true; for (int p = 1; p < 25; p++) if (translate(T[x], p) < T[x]) { r = false; break; } if (r) reps.push_back(x); }
    std::set<Row> sols;
    std::vector<int> need(50);
    for (int a : reps) for (int b = 0; b < 3125; b++) {
        int ab[50]; bool bad = false;
        for (int t = 0; t < 50; t++) { ab[t] = V[0][a][t] + V[1][b][t]; if (ab[t] > tgt[t]) bad = true; }
        if (bad) continue;
        for (int c = 0; c < 3125; c++) {
            bool bad2 = false;
            for (int t = 0; t < 50; t++) { need[t] = tgt[t] - ab[t] - V[2][c][t]; if (need[t] < 0) { bad2 = true; break; } }
            if (bad2) continue;
            auto it = M4.find(need); if (it == M4.end()) continue;
            for (int d : it->second) {
                Row R = {T[a], T[b], T[c], T[d]};
                for (int p = 0; p < 25; p++) sols.insert(Row{translate(R[0], p), translate(R[1], p), translate(R[2], p), translate(R[3], p)});
            }
        }
    }
    if (outset) *outset = sols;
    return (int)sols.size();
}

int main(int argc, char** argv) {
    set_idle(); init_group();
    int cid = atoi(argv[1]); bool sym = argc > 2;
    for (int k = 0; k < 6; k++) TK[k] = transversals(k);
    FILE* f = fopen("classes.txt", "r"); char line[512]; Cell A[4] = {0};
    while (fgets(line, sizeof line, f)) { int id; unsigned long long o; unsigned a, b, c, d; if (sscanf(line, "%d %llu %x %x %x %x", &id, &o, &a, &b, &c, &d) == 6 && id == cid) { A[0] = a; A[1] = b; A[2] = c; A[3] = d; } }
    fclose(f);
    int perm[6] = {0, 1, 2, 3, 4, 5};
    if (sym) {
        // symmetry: (a,b) -> (p a, r a + s b), p=2, r=3, s=4; columns rotated; cell j translated by its smallest element
        int p = 2, r = 3, s = 4;
        auto mapc = [&](Cell c) { Cell o = 0; for (int e = 0; e < 25; e++) if (c >> e & 1) o |= 1u << mk(p * ea(e), r * ea(e) + s * eb(e)); return o; };
        Cell B[4]; for (int j = 0; j < 4; j++) B[j] = mapc(A[(j + 1) % 4]);
        for (int j = 0; j < 4; j++) { int t = -1; for (int e = 24; e >= 0; e--) if (B[j] >> e & 1) t = e; (void)t; int e2 = -1; for (int e = 0; e < 25; e++) if ((B[j] >> e & 1) && e) { e2 = e; break; } if (e2 > 0) B[j] = translate(B[j], subq(0, e2)); }
        for (int K = 0; K < 6; K++) { int g = mk(p * GX[K], r * GX[K] + s * GY[K]); for (int L = 0; L < 6; L++) if (INSUB[L][g]) perm[K] = L; }
        printf("row1 after symmetry: %07x %07x %07x %07x  row condition %d\n", B[0], B[1], B[2], B[3], (int)direct_self(B, 0));
        printf("subgroup map:"); for (int K = 0; K < 6; K++) printf(" %d->%d", K, perm[K]); printf("\n");
        memcpy(A, B, sizeof A);
    }
    printf("class %d%s brute force 3+1 counts:", cid, sym ? " (transformed)" : "");
    for (int k = 0; k < 6; k++) { printf(" k%d=%d", k, count_k(A, k, nullptr)); fflush(stdout); }
    printf("\n");
    return 0;
}

// Independent check (second recheck) of notes/order4.md §6: order 80, a = 0.
// Q is a group of order 20 (Z2xZ10 or D20). A "row" is an unordered partition {D_1..D_5} of Q
// with sum_j D_j^{-1} D_j = 16 + 4Q  (every g != 1 occurs exactly 4 times as d^{-1} d', d, d' in one block).
// Two rows are compatible if for some bijection of blocks  sum_j D_j^{-1} E_j = 4Q - 4.
// We enumerate all rows from scratch, reduce row 1 to orbit representatives under
// x -> b phi(x) a (a, b in Q, phi in Aut Q), and test row 1 against every row and every matching.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <set>
#include <ctime>
using namespace std;
const int N = 20;
int MUL[N][N], INV[N];
bool dih;
int mk(int e, int k) { return e * 10 + ((k % 10) + 10) % 10; }
int mulf(int x, int y) {
    int e = x / 10, k = x % 10, f = y / 10, m = y % 10;
    // D20: elements r^k s^e with s r s = r^-1 ; product (r^k s^e)(r^m s^f) = r^(k + (-1)^e m) s^(e+f)
    int kk = dih && e ? k - m : k + m;
    return mk((e + f) & 1, kk);
}
int cnt[N];
int lab[N], nb = 0, sz[5], sq = 0;
vector<vector<unsigned>> rows;
long long nodes = 0;
int WK = 1, WID = 0; long long branch = 0; const int SPLIT = 7;   // worker split at depth SPLIT
unsigned RT[N][5][16]; // RT[g]: mask U -> {d : d*g in U}
int RG[N][N];
void rec(int x) {
    nodes++;
    {   // lower bound: ordered pairs (d, dg) not yet both assigned can still add at most one each
        unsigned U = ((1u << N) - 1) & ~((1u << x) - 1);
        for (int g = 1; g < N; g++) {
            unsigned M = RT[g][0][U & 15] | RT[g][1][U >> 4 & 15] | RT[g][2][U >> 8 & 15] | RT[g][3][U >> 12 & 15] | RT[g][4][U >> 16 & 15];
            if (cnt[g] + __builtin_popcount(U | M) < 4) return;
        }
    }
    if (x == N) {
        if (nb != 5) return;
        for (int g = 1; g < N; g++) if (cnt[g] != 4) return;
        vector<unsigned> r(5, 0);
        for (int i = 0; i < N; i++) r[lab[i]] |= 1u << i;
        rows.push_back(r);
        return;
    }
    if (nb + (N - x) < 5) return;
    if (x == SPLIT && WK > 1) { if ((branch++) % WK != WID) return; }
    for (int b = 0; b <= nb && b < 5; b++) {
        // add x to block b
        bool ok = true;
        int touched[2 * N], nt = 0;
        for (int y = 0; y < x; y++) if (lab[y] == b) {
            int g = MUL[INV[y]][x], h = MUL[INV[x]][y];
            cnt[g]++; cnt[h]++; touched[nt++] = g; touched[nt++] = h;
            if (cnt[g] > 4 || cnt[h] > 4) ok = false;
        }
        int nsq = sq + 2 * sz[b] + 1;   // sum of squares of block sizes must end at 96
        if (ok && nsq <= 96) {
            lab[x] = b; int old = nb; if (b == nb) nb++;
            sz[b]++; int osq = sq; sq = nsq;
            rec(x + 1);
            sq = osq; sz[b]--;
            nb = old; lab[x] = -1;
        }
        for (int i = 0; i < nt; i++) cnt[touched[i]]--;
    }
}
vector<unsigned> canon(const vector<unsigned>& r) { vector<unsigned> s = r; sort(s.begin(), s.end()); return s; }
unsigned imgmask(unsigned m, const int* p) { unsigned o = 0; for (int i = 0; i < N; i++) if (m >> i & 1) o |= 1u << p[i]; return o; }
struct PT { unsigned t[5][16]; };
unsigned imgfast(unsigned m, const PT& T) { return T.t[0][m & 15] | T.t[1][m >> 4 & 15] | T.t[2][m >> 8 & 15] | T.t[3][m >> 12 & 15] | T.t[4][m >> 16 & 15]; }
int main(int argc, char** argv) {
    dih = argc > 1 && !strcmp(argv[1], "D20");
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) MUL[i][j] = mulf(i, j);
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) for (int k = 0; k < N; k++)
        if (MUL[MUL[i][j]][k] != MUL[i][MUL[j][k]]) { printf("not associative\n"); return 1; }
    for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) if (MUL[i][j] == 0) INV[i] = j;
    for (int g = 0; g < N; g++) for (int c = 0; c < 5; c++) for (int v = 0; v < 16; v++) {
        unsigned m = (unsigned)v << (4 * c), o = 0;
        for (int d = 0; d < N; d++) if (m >> MUL[d][g] & 1) o |= 1u << d;
        RT[g][c][v] = o;
    }
    memset(lab, -1, sizeof lab);
    if (argc > 2) {   // read rows from a file (5 masks per line) instead of enumerating; each row is re-checked
        FILE* f = fopen(argv[2], "r"); unsigned m[5];
        while (fscanf(f, "%u %u %u %u %u", m, m + 1, m + 2, m + 3, m + 4) == 5) {
            int c[N] = {0}; unsigned un = 0; bool ok = true;
            for (int j = 0; j < 5; j++) { if (!m[j] || (un & m[j])) ok = false; un |= m[j];
                for (int d = 0; d < N; d++) if (m[j] >> d & 1) for (int e = 0; e < N; e++) if (m[j] >> e & 1) c[MUL[INV[d]][e]]++; }
            if (un != (1u << N) - 1) ok = false;
            for (int g = 1; g < N; g++) if (c[g] != 4) ok = false;
            if (!ok) { printf("bad row in file\n"); return 1; }
            rows.push_back(vector<unsigned>(m, m + 5));
        }
        fclose(f);
    } else if (argc > 2 && false) {
    } else {
        if (getenv("PQ_WK")) { WK = atoi(getenv("PQ_WK")); WID = atoi(getenv("PQ_WID")); }
        rec(0);
        if (WK > 1) {   // worker mode: write the rows and stop
            char fn[64]; sprintf(fn, "enum_w%d.txt", WID); FILE* f = fopen(fn, "w");
            for (auto& r : rows) { vector<unsigned> c = canon(r); fprintf(f, "%u %u %u %u %u\n", c[0], c[1], c[2], c[3], c[4]); }
            fclose(f); printf("worker %d/%d rows %zu nodes %lld\n", WID, WK, rows.size(), nodes); return 0;
        }
    }
    fflush(stdout);
    printf("%s rows %zu (search nodes %lld)\n", dih ? "D20" : "Z2xZ10", rows.size(), nodes);
    // size types
    set<vector<int>> types;
    for (auto& r : rows) { vector<int> t; for (unsigned m : r) t.push_back(__builtin_popcount(m)); sort(t.begin(), t.end()); types.insert(t); }
    printf("size types:"); for (auto& t : types) { printf(" ("); for (int v : t) printf("%d,", v); printf(")"); } printf("\n");
    // automorphisms: brute force over all permutations given by images of generators r=(0,1) and s=(1,0)
    vector<vector<int>> perms;
    vector<vector<int>> auts;
    for (int X = 0; X < N; X++) for (int Y = 0; Y < N; Y++) {
        int A[N]; bool ok = true; int used = 0;
        for (int q = 0; q < N; q++) {
            int k = q % 10, e = q / 10, v = 0;
            for (int t = 0; t < k; t++) v = MUL[v][X];
            for (int t = 0; t < e; t++) v = MUL[v][Y];
            A[q] = v; if (used >> v & 1) ok = false; used |= 1 << v;
        }
        if (!ok) continue;
        for (int i = 0; i < N && ok; i++) for (int j = 0; j < N && ok; j++) if (A[MUL[i][j]] != MUL[A[i]][A[j]]) ok = false;
        if (ok) auts.push_back(vector<int>(A, A + N));
    }
    printf("|Aut| %zu\n", auts.size()); fflush(stdout);
    for (auto& A : auts) for (int a = 0; a < N; a++) for (int b = 0; b < N; b++) {
        vector<int> p(N); for (int x = 0; x < N; x++) p[x] = MUL[MUL[b][A[x]]][a]; perms.push_back(p);
    }
    { set<vector<int>> u(perms.begin(), perms.end()); perms.assign(u.begin(), u.end()); }
    printf("symmetry permutations %zu\n", perms.size());
    vector<PT> tabs(perms.size());
    for (size_t k = 0; k < perms.size(); k++) for (int c = 0; c < 5; c++) for (int v = 0; v < 16; v++) tabs[k].t[c][v] = imgmask((unsigned)v << (4 * c), perms[k].data());
    // orbit representatives: rows equal to their minimal image
    set<vector<unsigned>> all;
    for (auto& r : rows) all.insert(canon(r));
    if (all.size() != rows.size()) { printf("duplicate rows?\n"); return 1; }
    vector<vector<unsigned>> reps;
    size_t ri = 0;
    for (auto& r : rows) {
        vector<unsigned> c = canon(r); bool minimal = true; bool chk = ri++ < 300;
        vector<unsigned> im(5);
        for (auto& T : tabs) {
            for (int j = 0; j < 5; j++) im[j] = imgfast(r[j], T);
            sort(im.begin(), im.end());
            if (chk && !all.count(im)) { printf("list not closed under symmetry!\n"); return 1; }
            if (im < c) { minimal = false; if (!chk) break; }
        }
        if (minimal) reps.push_back(c);
    }
    printf("orbit representatives %zu\n", reps.size()); fflush(stdout);
    // compatibility test
    long long disjointMatchings = 0, compatible = 0;
    int perm5[5] = {0, 1, 2, 3, 4};
    vector<vector<int>> P5; do P5.push_back(vector<int>(perm5, perm5 + 5)); while (next_permutation(perm5, perm5 + 5));
    for (auto& r1 : reps) {
        for (auto& r2 : rows) {
            int dis[5]; for (int i = 0; i < 5; i++) { dis[i] = 0; for (int j = 0; j < 5; j++) if (!(r1[i] & r2[j])) dis[i] |= 1 << j; }
            for (auto& s : P5) {
                bool ok = true; for (int i = 0; i < 5 && ok; i++) if (!(dis[i] >> s[i] & 1)) ok = false;
                if (!ok) continue;
                disjointMatchings++;
                int c[N] = {0};
                for (int i = 0; i < 5; i++) {
                    unsigned A = r1[i], B = r2[s[i]];
                    for (int d = 0; d < N; d++) if (A >> d & 1) for (int e = 0; e < N; e++) if (B >> e & 1) c[MUL[INV[d]][e]]++;
                }
                bool good = c[0] == 0; for (int g = 1; g < N && good; g++) if (c[g] != 4) good = false;
                if (good) compatible++;
            }
        }
    }
    printf("row-1 reps %zu x rows %zu: blockwise-disjoint matchings %lld, compatible pairs %lld\n", reps.size(), rows.size(), disjointMatchings, compatible);
    return 0;
}

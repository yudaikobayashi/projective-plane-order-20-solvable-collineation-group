// For |G| = 200: 2 point orbits (sheets i = 0, 1), nl line orbits (1 or 2). Searches D_ij ⊂ G (10 elements each, a set of representatives of the left cosets of N_i).
//   Σ_j D_ij^{-1} D_ij = 20 + G - N_i,   Σ_j D_0j^{-1} D_1j = G
// <=> for two elements d (sheet k), x (sheet i) on the same line j, the differences (k, i, d^{-1} x) are all distinct and not in (i, i, N_i).
// Input: g |N| / multiplication table / N_0 (20 elements) / N_1 (20 elements) / q (order of the quotient) qmap[g] / nl / E for each (j, i) (q numbers).
// Arguments: file limit [probes]. Assumes 1 ∈ D_0j (needs E_0j(1) > 0).
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstring>
#include <random>
using namespace std;
int g, q, nl; vector<int> mul, inv_, qmap; vector<char> inN[2]; vector<vector<int>> cos_[2]; vector<int> cid[2];
vector<int> E[2][2];            // E[j][i][s]
int cnt[2][2][64];
char used[2][2][512];           // used[k][i][d^{-1}x]
struct El { int sheet, x; };
vector<El> cur[2];              // elements chosen on line j
char done[2][2][16];
long long sols = 0, nodes = 0, limit_;
static inline int M(int a, int b) { return mul[a * g + b]; }
bool okc(int j, int i, int x) {
    if (cnt[j][i][qmap[x]] >= E[j][i][qmap[x]]) return false;
    int xi = inv_[x]; int same[40]; int ns = 0;
    for (auto& d : cur[j]) {
        int a = M(inv_[d.x], x), b = M(xi, d.x);
        if (used[d.sheet][i][a] || used[i][d.sheet][b]) return false;
        if (d.sheet == i) { if (a == b) return false; same[ns++] = a; same[ns++] = b; }
    }
    for (int u = 0; u < ns; u++) for (int v = u + 1; v < ns; v++) if (same[u] == same[v]) return false;
    return true;
}
void put(int j, int i, int x, char val) {
    int xi = inv_[x];
    for (auto& d : cur[j]) { used[d.sheet][i][M(inv_[d.x], x)] = val; used[i][d.sheet][M(xi, d.x)] = val; }
}
bool pick(int j, int& bi, int& bc, vector<int>& bl) {     // the (sheet, coset) with the fewest candidates
    bc = 1 << 30; bi = -1; int bcl = -1;
    for (int i = 0; i < 2; i++) for (int c = 0; c < (int)cos_[i].size(); c++) if (!done[j][i][c]) {
        vector<int> l; for (int x : cos_[i][c]) if (okc(j, i, x)) l.push_back(x);
        if ((int)l.size() < bc) { bc = l.size(); bi = i; bcl = c; bl.swap(l); if (bc == 0) return true; }
    }
    if (bi < 0) return false;
    bc = bl.size(); done[j][bi][bcl] = 1; cur[j].push_back({bi, -1 - bcl}); cur[j].pop_back();
    bl.push_back(bcl);       // the coset number at the end
    return true;
}
void start(int j);
void dfs(int j) {
    int bi, bc; vector<int> bl;
    if (!pick(j, bi, bc, bl)) {           // line j is complete
        if (j + 1 == nl) { sols++; if (sols == 1) { printf("first:"); for (int jj = 0; jj < nl; jj++) { for (auto& d : cur[jj]) printf(" %d.%d", d.sheet, d.x); printf(" |"); } printf("\n"); fflush(stdout); } }
        else start(j + 1);
        return;
    }
    nodes++;
    if (bc == 0) return;
    int c = bl.back(); bl.pop_back();
    for (int x : bl) {
        put(j, bi, x, 1); cur[j].push_back({bi, x}); cnt[j][bi][qmap[x]]++;
        dfs(j);
        cnt[j][bi][qmap[x]]--; cur[j].pop_back(); put(j, bi, x, 0);
        if (limit_ && sols >= limit_) break;
    }
    done[j][bi][c] = 0;
}
int e_;
void start(int j) {
    if (E[j][0][qmap[e_]] < 1) return;
    // 1 ∈ D_0j; check it against the differences of earlier lines (cur[j] is empty, so no differences)
    done[j][0][cid[0][e_]] = 1; cur[j].push_back({0, e_}); cnt[j][0][qmap[e_]]++;
    dfs(j);
    cnt[j][0][qmap[e_]]--; cur[j].pop_back(); done[j][0][cid[0][e_]] = 0;
}
std::mt19937_64 rng_(777);
double probe(int& depth) {               // Knuth estimate for line 0 only
    double w = 1, tot = 1; depth = 1; vector<pair<int,int>> dn;
    done[0][0][cid[0][e_]] = 1; cur[0].push_back({0, e_}); cnt[0][0][qmap[e_]]++;
    while (true) {
        int bi, bc; vector<int> bl;
        if (!pick(0, bi, bc, bl)) { depth = 99; break; }
        if (bc == 0) break;
        int c = bl.back(); bl.pop_back(); dn.push_back({bi, c});
        w *= bc; tot += w; int x = bl[rng_() % bc];
        put(0, bi, x, 1); cur[0].push_back({bi, x}); cnt[0][bi][qmap[x]]++; depth++;
    }
    while (cur[0].size() > 1) { El d = cur[0].back(); cur[0].pop_back(); cnt[0][d.sheet][qmap[d.x]]--; put(0, d.sheet, d.x, 0); }
    cnt[0][0][qmap[e_]]--; cur[0].pop_back(); done[0][0][cid[0][e_]] = 0;
    for (auto& p : dn) done[0][p.first][p.second] = 0;
    return tot;
}
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "r"); limit_ = argc > 2 ? atoll(argv[2]) : 0;
    int nn; fscanf(f, "%d %d", &g, &nn); mul.resize(g * g); for (int i = 0; i < g * g; i++) fscanf(f, "%d", &mul[i]);
    for (int i = 0; i < g; i++) if (M(i, i) == i) e_ = i;
    inv_.resize(g); for (int i = 0; i < g; i++) for (int j = 0; j < g; j++) if (M(i, j) == e_) inv_[i] = j;
    memset(used, 0, sizeof used); memset(done, 0, sizeof done); memset(cnt, 0, sizeof cnt);
    for (int i = 0; i < 2; i++) {
        inN[i].assign(g, 0); for (int t = 0; t < nn; t++) { int x; fscanf(f, "%d", &x); inN[i][x] = 1; used[i][i][x] = 1; }
        cid[i].assign(g, -1);
        for (int x = 0; x < g; x++) if (cid[i][x] < 0) { vector<int> c; for (int y = 0; y < g; y++) if (inN[i][y]) { int z = M(x, y); cid[i][z] = cos_[i].size(); c.push_back(z); } cos_[i].push_back(c); }
    }
    fscanf(f, "%d", &q); qmap.resize(g); for (int i = 0; i < g; i++) fscanf(f, "%d", &qmap[i]);
    fscanf(f, "%d", &nl);
    for (int j = 0; j < nl; j++) for (int i = 0; i < 2; i++) { E[j][i].resize(q); for (int s = 0; s < q; s++) fscanf(f, "%d", &E[j][i][s]); }
    if (argc > 3) { int T = atoi(argv[3]); double sm = 0; int hist[128] = {0}; for (int t = 0; t < T; t++) { int d; sm += probe(d); hist[d]++; }
        printf("estimated nodes (line 1) %.3g (probes %d) depth:", sm / T, T); for (int i = 0; i < 128; i++) if (hist[i]) printf(" %d:%d", i, hist[i]); printf("\n"); return 0; }
    start(0);
    printf("solutions %lld%s nodes %lld\n", sols, (limit_ && sols >= limit_) ? "+" : "", nodes);
    return 0;
}

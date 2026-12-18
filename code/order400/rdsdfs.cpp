// Count all D in G with 1 in D, |D| = |G:N|, D^{-1} D = |D| + G - N (N a subgroup, not necessarily normal).
// D is a system of representatives of the left cosets gN, and the d^{-1} d' (d != d') are all distinct.
// Input: g n / elements of N / multiplication table (g rows) [/ Q k / qmap[g] / E[k]]. Output: number of solutions (cut at limit), nodes.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cstring>
#include <random>
using namespace std;
int g, n; vector<int> mul, inv_; vector<char> inN; vector<vector<int>> cos_; 
long long sols = 0, nodes = 0, limit_;
vector<int> D; vector<char> used; vector<char> done; vector<int> qmap, qE, qcnt; bool useQ = false;
static inline int M(int a, int b) { return mul[a * g + b]; }
std::mt19937_64 rng_(12345); double est_sum = 0; int est_depth[64];
double probe() {   // Knuth's estimate: one random descent estimates the number of nodes
    double w = 1, tot = 1; int k = 1; vector<int> pushed, chosen;
    while (true) {
        int best = -1, bc = 1 << 30; vector<int> bl;
        for (int c = 0; c < (int)cos_.size(); c++) if (!done[c]) {
            vector<int> l;
            for (int x : cos_[c]) {
                if (useQ && qcnt[qmap[x]] >= qE[qmap[x]]) continue;
                bool ok = true; int xi = inv_[x]; int tmp[64]; int nt = 0;
                for (int d : D) { int a = M(inv_[d], x), b = M(xi, d); if (used[a] || used[b] || a == b) { ok = false; break; } tmp[nt++] = a; tmp[nt++] = b; }
                if (ok) { for (int i = 0; i < nt && ok; i++) for (int j = i + 1; j < nt; j++) if (tmp[i] == tmp[j]) { ok = false; break; } }
                if (ok) l.push_back(x);
            }
            if ((int)l.size() < bc) { bc = l.size(); best = c; bl.swap(l); if (bc == 0) break; }
        }
        if (best < 0 || bc == 0) break;
        w *= bc; tot += w; int x = bl[rng_() % bc]; int xi = inv_[x];
        for (int d : D) { used[M(inv_[d], x)] = 1; used[M(xi, d)] = 1; }
        D.push_back(x); if (useQ) qcnt[qmap[x]]++; done[best] = 1; chosen.push_back(best); k++;
    }
    est_depth[k]++;
    while (D.size() > 1) { int x = D.back(); D.pop_back(); if (useQ) qcnt[qmap[x]]--; int xi = inv_[x]; for (int d : D) { used[M(inv_[d], x)] = 0; used[M(xi, d)] = 0; } }
    for (int c : chosen) done[c] = 0;
    return tot;
}
void dfs(int k) {
    if (k == (int)cos_.size()) { sols++; if (sols == 1) { printf("first:"); for (int d : D) printf(" %d", d); printf("\n"); fflush(stdout);} return; }
    // choose the coset with fewest candidates
    int best = -1, bc = 1 << 30; vector<int> bl;
    for (int c = 0; c < (int)cos_.size(); c++) if (!done[c]) {
        vector<int> l;
        for (int x : cos_[c]) {
            if (useQ && qcnt[qmap[x]] >= qE[qmap[x]]) continue;
            bool ok = true; int xi = inv_[x];
            int tmp[64]; int nt = 0;
            for (int d : D) {
                int a = M(inv_[d], x), b = M(xi, d);
                if (used[a] || used[b] || a == b) { ok = false; break; }
                tmp[nt++] = a; tmp[nt++] = b;
            }
            if (ok) { for (int i = 0; i < nt && ok; i++) for (int j = i + 1; j < nt; j++) if (tmp[i] == tmp[j]) { ok = false; break; } }
            if (ok) l.push_back(x);
        }
        if ((int)l.size() < bc) { bc = l.size(); best = c; bl.swap(l); if (bc == 0) break; }
    }
    nodes++;
    if (bc == 0) return;
    done[best] = 1;
    for (int x : bl) {
        int xi = inv_[x];
        for (int d : D) { used[M(inv_[d], x)] = 1; used[M(xi, d)] = 1; }
        D.push_back(x); if (useQ) qcnt[qmap[x]]++;
        dfs(k + 1);
        D.pop_back(); if (useQ) qcnt[qmap[x]]--;
        for (int d : D) { used[M(inv_[d], x)] = 0; used[M(xi, d)] = 0; }
        if (limit_ && sols >= limit_) break;
    }
    done[best] = 0;
}
int main(int argc, char** argv) {
    FILE* f = fopen(argv[1], "r"); limit_ = argc > 2 ? atoll(argv[2]) : 0;
    if (fscanf(f, "%d %d", &g, &n) != 2) return 1;
    inN.assign(g, 0); for (int i = 0; i < n; i++) { int x; fscanf(f, "%d", &x); inN[x] = 1; }
    mul.resize(g * g); for (int i = 0; i < g * g; i++) fscanf(f, "%d", &mul[i]);
    int e = -1; for (int i = 0; i < g; i++) if (M(i, i) == i) e = i;
    inv_.resize(g); for (int i = 0; i < g; i++) for (int j = 0; j < g; j++) if (M(i, j) == e) inv_[i] = j;
    vector<int> cid(g, -1);
    for (int x = 0; x < g; x++) if (cid[x] < 0) { vector<int> c; for (int y = 0; y < g; y++) if (inN[y]) { int z = M(x, y); cid[z] = cos_.size(); c.push_back(z); } cos_.push_back(c); }
    used.assign(g, 0); done.assign(cos_.size(), 0);
    { char tag[8]; int k; if (fscanf(f, "%7s %d", tag, &k) == 2) { useQ = true; qmap.resize(g); for (int i = 0; i < g; i++) fscanf(f, "%d", &qmap[i]); qE.resize(k); for (int i = 0; i < k; i++) fscanf(f, "%d", &qE[i]); qcnt.assign(k, 0); } }
    D.push_back(e); done[cid[e]] = 1; if (useQ) { if (qE[qmap[e]] < 1) { printf("solutions 0 nodes 0 (E(1) = 0)\n"); return 0; } qcnt[qmap[e]]++; }
    if (argc > 3) { int T = atoi(argv[3]); memset(est_depth, 0, sizeof est_depth); double sm = 0; for (int i = 0; i < T; i++) sm += probe();
        printf("estimated nodes %.3g (probes %d) depth histogram:", sm / T, T); for (int i = 0; i < 64; i++) if (est_depth[i]) printf(" %d:%d", i, est_depth[i]); printf("\n"); return 0; }
    dfs(1);
    printf("solutions %lld%s nodes %lld\n", sols, (limit_ && sols >= limit_) ? "+" : "", nodes);
    return 0;
}

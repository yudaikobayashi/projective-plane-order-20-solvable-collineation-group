// cand.cpp -- for each class of first rows (classes.txt):
//  (a) for each subgroup k, all rows B (cells K_k-transversals, no normalization) with
//      row condition for K_k and cross condition with row 1 (sum_j A_j B_j^{-1} = 4Q);
//      split {1,3}/{2,4}, B_1 normalized to a translation-class representative, then all 25 translates.
//      Conditions tested through the pushforwards to the six quotients Q/K = Z5.
//  (b) pairwise compatibility of candidates (pushforward convolutions);
//  (c) all 4-row arrays (triangles), column (dual) conditions, control: transposes.
// usage: cand.exe nthreads [lo hi]     results: res/cNNN.txt (last line DONE)
#include "z10.h"
#include <set>
#include <thread>
#include <atomic>
#include <mutex>
#include <direct.h>
#include <map>

struct ClassRep { int id; uint64_t osz; Cell A[4]; };
static std::vector<ClassRep> CL;
static std::vector<Cell> TK[6];
static std::vector<int> REPS[6]; // indices of translation-class representatives
static std::mutex mtx;

typedef std::array<Cell, 4> Row;

static bool file_done(const char* p) {
    FILE* f = fopen(p, "r"); if (!f) return false;
    char buf[512]; bool d = false; while (fgets(buf, sizeof buf, f)) if (!strncmp(buf, "DONE", 4)) d = true;
    fclose(f); return d;
}

// column check: returns number of failed column conditions among 16 (4 diagonal + 12 ordered pairs)
static int column_fail(const Cell D[4][4], int Wout[4]) {
    int fails = 0, d[25];
    for (int j = 0; j < 4; j++) {
        int s[25] = {0};
        for (int i = 0; i < 4; i++) { diffcount(D[i][j], D[i][j], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
        int W = -1;
        for (int K = 0; K < 6; K++) {
            bool ok = (s[0] == 20);
            for (int q = 1; q < 25 && ok; q++) if (s[q] != (INSUB[K][q] ? 0 : 4)) ok = false;
            if (ok) W = K;
        }
        Wout[j] = W; if (W < 0) fails++;
    }
    for (int j = 0; j < 4; j++) for (int jj = 0; jj < 4; jj++) if (j != jj) {
        int s[25] = {0};
        for (int i = 0; i < 4; i++) { diffcount(D[i][j], D[i][jj], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
        bool ok = true; for (int q = 0; q < 25; q++) if (s[q] != 4) ok = false;
        if (!ok) fails++;
    }
    return fails;
}
// row check of a 4x4 array with row subgroups U[i] (direct)
static bool rows_ok(const Cell D[4][4], const int U[4]) {
    for (int i = 0; i < 4; i++) if (!direct_self(D[i], U[i])) return false;
    for (int i = 0; i < 4; i++) for (int ii = i + 1; ii < 4; ii++) if (!direct_cross(D[i], D[ii])) return false;
    return true;
}

static void do_class(const ClassRep& C) {
    char path[256]; sprintf(path, getenv("COLW") ? "resw/c%03d.txt" : "res/c%03d.txt", C.id);
    if (file_done(path)) return;
    remove(path);
    std::string out;
    char buf[512];
    sprintf(buf, "class %d orbit %llu A %07x %07x %07x %07x\n", C.id, (unsigned long long)C.osz, C.A[0], C.A[1], C.A[2], C.A[3]); out += buf;
    if (!direct_self(C.A, 0)) { out += "ERROR row1\n"; }
    int cA[6][4][5];
    for (int K = 0; K < 6; K++) for (int j = 0; j < 4; j++) proj(C.A[j], K, cA[K][j]);
    std::vector<Row> cand; std::vector<int> candk;
    int ncount[6];
    // hash table
    const int TS = 1 << 20;
    std::vector<uint64_t> th(TS); std::vector<uint32_t> tst(TS), tln(TS); std::vector<uint8_t> tused(TS);
    std::vector<int8_t> key(4 * 3125 * 48); std::vector<uint64_t> hc(4 * 3125);
    for (int k = 0; k < 6; k++) {
        const std::vector<Cell>& T = TK[k];
        int tgt[48]; uint64_t HT = 0;
        for (int K = 0; K < 6; K++) for (int r = 1; r < 5; r++) { tgt[K * 4 + r - 1] = (K == k) ? 20 : 16; tgt[24 + K * 4 + r - 1] = 20; }
        for (int t = 0; t < 48; t++) HT += (uint64_t)tgt[t] * RNDK[t];
        for (int x = 0; x < 3125; x++) {
            int cb[6][5]; for (int K = 0; K < 6; K++) proj(T[x], K, cb[K]);
            for (int j = 0; j < 4; j++) {
                int8_t* kk = &key[(j * 3125 + x) * 48]; uint64_t h = 0;
                for (int K = 0; K < 6; K++) {
                    int cv[5], cx[5]; conv(cb[K], cb[K], cv); conv(cA[K][j], cb[K], cx);
                    for (int r = 1; r < 5; r++) {
                        kk[K * 4 + r - 1] = (int8_t)cv[r]; kk[24 + K * 4 + r - 1] = (int8_t)cx[r];
                        h += (uint64_t)cv[r] * RNDK[K * 4 + r - 1] + (uint64_t)cx[r] * RNDK[24 + K * 4 + r - 1];
                    }
                }
                hc[j * 3125 + x] = h;
            }
        }
        // left side: B1 representative, B3 any
        std::vector<std::pair<uint64_t, uint32_t>> left;
        for (int a : REPS[k]) for (int c = 0; c < 3125; c++) left.push_back({hc[0 * 3125 + a] + hc[2 * 3125 + c], (uint32_t)(a * 3125 + c)});
        std::sort(left.begin(), left.end());
        std::fill(tused.begin(), tused.end(), 0);
        for (size_t i = 0; i < left.size();) {
            size_t j = i; while (j < left.size() && left[j].first == left[i].first) j++;
            uint64_t h = left[i].first; uint32_t s = (uint32_t)((h * 0x9E3779B97F4A7C15ull) >> 44);
            while (tused[s]) s = (s + 1) & (TS - 1);
            tused[s] = 1; th[s] = h; tst[s] = (uint32_t)i; tln[s] = (uint32_t)(j - i);
            i = j;
        }
        std::set<Row> sols;
        for (int b = 0; b < 3125; b++) for (int d = 0; d < 3125; d++) {
            uint64_t need = HT - hc[1 * 3125 + b] - hc[3 * 3125 + d];
            uint32_t s = (uint32_t)((need * 0x9E3779B97F4A7C15ull) >> 44);
            while (tused[s] && th[s] != need) s = (s + 1) & (TS - 1);
            if (!tused[s]) continue;
            for (uint32_t i = tst[s]; i < tst[s] + tln[s]; i++) {
                int a = left[i].second / 3125, c = left[i].second % 3125;
                const int8_t *k0 = &key[(0 * 3125 + a) * 48], *k1 = &key[(1 * 3125 + b) * 48], *k2 = &key[(2 * 3125 + c) * 48], *k3 = &key[(3 * 3125 + d) * 48];
                bool ok = true; for (int t = 0; t < 48; t++) if (k0[t] + k1[t] + k2[t] + k3[t] != tgt[t]) { ok = false; break; }
                if (!ok) continue;
                Row R = {T[a], T[b], T[c], T[d]};
                if (!direct_self(R.data(), k) || !direct_cross(C.A, R.data())) { out += "ERROR direct mismatch\n"; continue; }
                for (int p = 0; p < 25; p++) { Row S = {translate(R[0], p), translate(R[1], p), translate(R[2], p), translate(R[3], p)}; sols.insert(S); }
            }
        }
        // sanity: every translate must also satisfy (translation is a symmetry)
        for (const Row& R : sols) if (!direct_self(R.data(), k) || !direct_cross(C.A, R.data())) out += "ERROR translate\n";
        ncount[k] = (int)sols.size();
        for (const Row& R : sols) { cand.push_back(R); candk.push_back(k); }
    }
    sprintf(buf, "candidates k0..k5: %d %d %d %d %d %d total %zu\n", ncount[0], ncount[1], ncount[2], ncount[3], ncount[4], ncount[5], cand.size()); out += buf;
    if (getenv("COLW")) {
        // cross-check with m2: candidates B for which every column j admits W_j with A_j, B_j both W_j-transversals
        // (a) all columns admissible, (b) additionally some choice (W_j) whose multiset contains {K0, k}
        uint64_t na = 0, nb = 0;
        for (size_t u = 0; u < cand.size(); u++) {
            int M[4]; bool all = true;
            for (int j = 0; j < 4; j++) { M[j] = 0; for (int W = 0; W < 6; W++) if (is_transversal(C.A[j], W) && is_transversal(cand[u][j], W)) M[j] |= 1 << W; if (!M[j]) all = false; }
            if (!all) continue;
            na++;
            bool okb = false;
            for (int w = 0; w < 1296 && !okb; w++) {
                int W[4], x = w; bool in = true;
                for (int j = 0; j < 4; j++) { W[j] = x % 6; x /= 6; if (!(M[j] >> W[j] & 1)) in = false; }
                if (!in) continue;
                int c[6] = {0}; for (int j = 0; j < 4; j++) c[W[j]]++;
                bool four = false; for (int t = 0; t < 6; t++) if (c[t] == 4) four = true;
                c[0]--; c[candk[u]]--;
                if (c[0] >= 0 && c[candk[u]] >= 0 && !four) okb = true;
            }
            if (okb) nb++;
        }
        sprintf(buf, "COLW all-columns-admissible %llu  with multiset containing {K0,k}, not type (4): %llu\nDONE\n", (unsigned long long)na, (unsigned long long)nb); out += buf;
        write_log(path, out);
        std::lock_guard<std::mutex> g(mtx); printf("class %d COLW %llu %llu\n", C.id, (unsigned long long)na, (unsigned long long)nb); fflush(stdout);
        return;
    }
    // (b) pairs
    size_t N = cand.size();
    std::vector<int8_t> pc(N * 6 * 4 * 5);
    for (size_t u = 0; u < N; u++) for (int K = 0; K < 6; K++) for (int j = 0; j < 4; j++) { int c[5]; proj(cand[u][j], K, c); for (int r = 0; r < 5; r++) pc[((u * 6 + K) * 4 + j) * 5 + r] = (int8_t)c[r]; }
    std::vector<std::vector<int>> adj(N);
    uint64_t npairs = 0, dmis = 0;
    for (size_t u = 0; u < N; u++) for (size_t v = u + 1; v < N; v++) {
        bool ok = true;
        for (int K = 0; K < 6 && ok; K++) {
            if (K == candk[u] || K == candk[v]) continue;
            const int8_t* a = &pc[(u * 6 + K) * 20]; const int8_t* b = &pc[(v * 6 + K) * 20];
            for (int r = 0; r < 5 && ok; r++) {
                int s = 0;
                for (int j = 0; j < 4; j++) for (int t = 0; t < 5; t++) s += a[j * 5 + (t + r) % 5] * b[j * 5 + t];
                if (s != 20) ok = false;
            }
        }
        if (ok) {
            if (!direct_cross(cand[u].data(), cand[v].data())) dmis++;
            adj[u].push_back((int)v); npairs++;
        }
    }
    sprintf(buf, "compatible pairs %llu (direct mismatches %llu)\n", (unsigned long long)npairs, (unsigned long long)dmis); out += buf;
    // (c) triangles -> 4-row arrays
    uint64_t ntri = 0, colpass = 0, trpass = 0, rowbad = 0;
    uint64_t failhist[17] = {0};
    std::map<std::string, uint64_t> types;
    for (size_t u = 0; u < N; u++) for (int v : adj[u]) {
        // common neighbours w > v
        const std::vector<int>& au = adj[u]; const std::vector<int>& av = adj[v];
        size_t p = 0, q = 0;
        while (p < au.size() && q < av.size()) {
            if (au[p] < av[q]) p++; else if (au[p] > av[q]) q++; else {
                int w = au[p]; p++; q++;
                ntri++;
                Cell D[4][4]; int U[4] = {0, candk[u], candk[v], candk[w]};
                for (int j = 0; j < 4; j++) { D[0][j] = C.A[j]; D[1][j] = cand[u][j]; D[2][j] = cand[v][j]; D[3][j] = cand[w][j]; }
                if (!rows_ok(D, U)) rowbad++;
                int W[4]; int f = column_fail(D, W); failhist[f]++;
                if (f == 0) colpass++;
                Cell Tt[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) Tt[j][i] = D[i][j];
                if (column_fail(Tt, W) == 0) trpass++;
                int s[4] = {U[0], U[1], U[2], U[3]}; std::sort(s, s + 4);
                char tb[32]; sprintf(tb, "%d%d%d%d", s[0], s[1], s[2], s[3]); types[tb]++;
            }
        }
    }
    sprintf(buf, "4-row arrays (unordered rows 2-4) %llu  ordered %llu  rowcheck_bad %llu\n", (unsigned long long)ntri, (unsigned long long)(6 * ntri), (unsigned long long)rowbad); out += buf;
    if (ntri) {
        out += "column-failure histogram (#failed of 16):";
        for (int f = 0; f <= 16; f++) if (failhist[f]) { sprintf(buf, " %d:%llu", f, (unsigned long long)failhist[f]); out += buf; }
        out += "\nrow-subgroup types:";
        for (auto& t : types) { sprintf(buf, " %s:%llu", t.first.c_str(), (unsigned long long)t.second); out += buf; }
        sprintf(buf, "\ncontrol: transposes passing column check %llu of %llu\n", (unsigned long long)trpass, (unsigned long long)ntri); out += buf;
    }
    sprintf(buf, "column-condition survivors %llu\nDONE\n", (unsigned long long)colpass); out += buf;
    write_log(path, out);
    std::lock_guard<std::mutex> g(mtx);
    printf("class %d done: cand %zu pairs %llu arrays %llu survivors %llu\n", C.id, N, (unsigned long long)npairs, (unsigned long long)ntri, (unsigned long long)colpass);
    fflush(stdout);
}

int main(int argc, char** argv) {
    set_idle(); init_group(); init_hash();
    int nth = argc > 1 ? atoi(argv[1]) : 1; if (nth > 4) nth = 4;
    int lo = argc > 2 ? atoi(argv[2]) : 1, hi = argc > 3 ? atoi(argv[3]) : 1000;
    _mkdir("res"); _mkdir("resw");
    for (int k = 0; k < 6; k++) {
        TK[k] = transversals(k);
        for (int x = 0; x < 3125; x++) {
            Cell m = TK[k][x]; bool rep = true;
            for (int p = 1; p < 25; p++) if (translate(m, p) < m) { rep = false; break; }
            if (rep) REPS[k].push_back(x);
        }
    }
    printf("translation-class representatives per subgroup: %zu\n", REPS[0].size());
    FILE* f = fopen("classes.txt", "r"); if (!f) { printf("no classes.txt\n"); return 1; }
    char line[512];
    while (fgets(line, sizeof line, f)) {
        ClassRep c; unsigned long long o; unsigned a, b, d, e;
        if (sscanf(line, "%d %llu %x %x %x %x", &c.id, &o, &a, &b, &d, &e) == 6) { c.osz = o; c.A[0] = a; c.A[1] = b; c.A[2] = d; c.A[3] = e; if (c.id >= lo && c.id <= hi) CL.push_back(c); }
    }
    fclose(f);
    std::atomic<size_t> next(0);
    std::vector<std::thread> th;
    for (int t = 0; t < nth; t++) th.emplace_back([&] { for (;;) { size_t i = next++; if (i >= CL.size()) break; do_class(CL[i]); } });
    for (auto& t : th) t.join();
    return 0;
}

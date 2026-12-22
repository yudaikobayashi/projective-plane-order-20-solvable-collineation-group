// rows.cpp -- enumerate normalized first rows (subgroup K0, every cell a K0-transversal containing 0,
// row condition sum_j D_j D_j^{-1} = 20 + 4(Q - K0)), count them by two different splits,
// and compute the orbits under (cellwise translation keeping 0) x (column permutations) x Stab_GL(K0).
// Output: rows_count.txt, classes.txt
#include "z10.h"
#include <map>

static std::vector<Cell> T0;
static int KEY[625][24];
static uint64_t HC[625];
static int TARGET[24];

static int cell_index(Cell c) {
    auto it = std::lower_bound(T0.begin(), T0.end(), c);
    if (it == T0.end() || *it != c) return -1;
    return (int)(it - T0.begin());
}
static inline uint64_t rowkey(int a, int b, int c, int d) { return (((uint64_t)a * 625 + b) * 625 + c) * 625 + d; }

int main() {
    set_idle(); init_group(); init_hash();
    for (Cell c : transversals(0)) if (c & 1) T0.push_back(c);
    printf("cells (K0-transversal containing 0): %zu\n", T0.size());
    if (T0.size() != 625) return 1;
    for (int K = 0; K < 6; K++) for (int r = 1; r < 5; r++) TARGET[K * 4 + r - 1] = (K == 0) ? 20 : 16;
    uint64_t HT = 0; for (int t = 0; t < 24; t++) HT += (uint64_t)TARGET[t] * RNDK[t];
    for (int i = 0; i < 625; i++) {
        uint64_t h = 0;
        for (int K = 0; K < 6; K++) { int cnt[5], cv[5]; proj(T0[i], K, cnt); conv(cnt, cnt, cv);
            for (int r = 1; r < 5; r++) { KEY[i][K * 4 + r - 1] = cv[r]; h += (uint64_t)cv[r] * RNDK[K * 4 + r - 1]; } }
        HC[i] = h;
    }
    // ---- split {1,3} / {2,4} ----
    std::vector<std::pair<uint64_t, uint32_t>> left; left.reserve(390625);
    for (int a = 0; a < 625; a++) for (int c = 0; c < 625; c++) left.push_back({HC[a] + HC[c], (uint32_t)(a * 625 + c)});
    std::sort(left.begin(), left.end());
    std::vector<uint64_t> rows; rows.reserve(40000000);
    uint64_t badhash = 0;
    for (int b = 0; b < 625; b++) for (int d = 0; d < 625; d++) {
        uint64_t need = HT - HC[b] - HC[d];
        auto it = std::lower_bound(left.begin(), left.end(), std::make_pair(need, (uint32_t)0));
        for (; it != left.end() && it->first == need; ++it) {
            int a = it->second / 625, c = it->second % 625;
            bool ok = true;
            for (int t = 0; t < 24; t++) if (KEY[a][t] + KEY[b][t] + KEY[c][t] + KEY[d][t] != TARGET[t]) { ok = false; break; }
            if (!ok) { badhash++; continue; }
            rows.push_back(rowkey(a, b, c, d));
        }
    }
    std::sort(rows.begin(), rows.end());
    printf("rows by split {1,3}/{2,4}: %zu (hash false positives %llu)\n", rows.size(), (unsigned long long)badhash);
    // direct 25-coordinate check of every row
    uint64_t directbad = 0;
    for (uint64_t k : rows) {
        Cell D[4]; uint64_t x = k; for (int j = 3; j >= 0; j--) { D[j] = T0[x % 625]; x /= 625; }
        if (!direct_self(D, 0)) directbad++;
    }
    printf("direct check failures: %llu\n", (unsigned long long)directbad);
    // ---- split 3+1: loop over cells 1,2,3, look up cell 4 ----
    std::vector<std::pair<uint64_t, int>> single;
    for (int i = 0; i < 625; i++) single.push_back({HC[i], i});
    std::sort(single.begin(), single.end());
    uint64_t cnt31 = 0;
    for (int a = 0; a < 625; a++) for (int b = 0; b < 625; b++) for (int c = 0; c < 625; c++) {
        uint64_t need = HT - HC[a] - HC[b] - HC[c];
        auto it = std::lower_bound(single.begin(), single.end(), std::make_pair(need, 0));
        for (; it != single.end() && it->first == need; ++it) {
            int d = it->second; bool ok = true;
            for (int t = 0; t < 24; t++) if (KEY[a][t] + KEY[b][t] + KEY[c][t] + KEY[d][t] != TARGET[t]) { ok = false; break; }
            if (ok) cnt31++;
        }
    }
    printf("rows by split 3+1: %llu\n", (unsigned long long)cnt31);
    { FILE* f = fopen("rows_count.txt", "w"); fprintf(f, "split13_24 %zu\nsplit3_1 %llu\ndirect_bad %llu\n", rows.size(), (unsigned long long)cnt31, (unsigned long long)directbad); fclose(f); }
    fflush(stdout);
    // ---- orbits ----
    static int TR[625][5];
    for (int i = 0; i < 625; i++) { int m = 0; for (int e = 0; e < 25; e++) if (T0[i] >> e & 1) { TR[i][m++] = cell_index(translate(T0[i], subq(0, e))); } }
    std::vector<std::array<int, 4>> mats; // (p, r, s): (a,b) -> (p a, r a + s b)
    for (int p = 1; p < 5; p++) for (int r = 0; r < 5; r++) for (int s = 1; s < 5; s++) mats.push_back({p, r, s, 0});
    static int MI[80][625];
    for (int m = 0; m < 80; m++) for (int i = 0; i < 625; i++) {
        Cell c = 0; for (int e = 0; e < 25; e++) if (T0[i] >> e & 1) { int a = ea(e), b = eb(e); c |= 1u << mk(mats[m][0] * a, mats[m][1] * a + mats[m][2] * b); }
        MI[m][i] = cell_index(c); if (MI[m][i] < 0) { printf("matrix error\n"); return 1; }
    }
    int perms[24][4]; { int p[4] = {0, 1, 2, 3}, n = 0; do { memcpy(perms[n++], p, sizeof p); } while (std::next_permutation(p, p + 4)); }
    std::vector<uint8_t> seen(rows.size(), 0);
    FILE* fc = fopen("classes.txt", "w");
    int ncls = 0; uint64_t total = 0, missing = 0;
    for (size_t idx = 0; idx < rows.size(); idx++) {
        if (seen[idx]) continue;
        uint64_t k = rows[idx]; int R[4]; uint64_t x = k; for (int j = 3; j >= 0; j--) { R[j] = x % 625; x /= 625; }
        uint64_t osz = 0;
        for (int m = 0; m < 80; m++) for (int pi = 0; pi < 24; pi++) {
            int c[4]; for (int j = 0; j < 4; j++) c[j] = MI[m][R[perms[pi][j]]];
            for (int t = 0; t < 625; t++) {
                int tt = t; int n[4]; for (int j = 0; j < 4; j++) { n[j] = TR[c[j]][tt % 5]; tt /= 5; }
                uint64_t key = rowkey(n[0], n[1], n[2], n[3]);
                auto it = std::lower_bound(rows.begin(), rows.end(), key);
                if (it == rows.end() || *it != key) { missing++; continue; }
                size_t p = it - rows.begin(); if (!seen[p]) { seen[p] = 1; osz++; }
            }
        }
        ncls++; total += osz;
        fprintf(fc, "%d %llu %07x %07x %07x %07x stab=%llu\n", ncls, (unsigned long long)osz, T0[R[0]], T0[R[1]], T0[R[2]], T0[R[3]], (unsigned long long)(1200000 / osz));
        fflush(fc);
    }
    fclose(fc);
    printf("classes %d, sum of orbit sizes %llu, images not in list %llu\n", ncls, (unsigned long long)total, (unsigned long long)missing);
    return 0;
}

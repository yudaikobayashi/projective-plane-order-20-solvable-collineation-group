// m2.cpp -- second, type-based method with the column (dual) condition built in from the start.
// By the rank argument {U_i} = {W_j}; GL(2,5) acts on the 6 subgroups as PGL(2,5) (sharply 3-transitive),
// so each type is one sequence S (sorted), rows U_i = S[i], columns W_j = S[j].
// Every cell D_ij is a transversal of both U_i and W_j.
// Normalization: column translations -> row-1 cells contain 0 and are the smallest of their zero-containing
// translates; independent row translations -> cell (i,1) of rows 2..4 is the smallest of its 25 translates.
// Rows 2..4 compatible with row 1: split {1,3}/{2,4}; then all triples, direct row and column checks.
// usage: m2.exe type nthreads     type in {31, 22, 211, 1111}
// output: m2_<type>.txt (one line per row 1, resumable), final line DONE
#include "z10.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <set>
typedef std::array<Cell, 4> Row;
static int S[4];
static std::vector<Cell> OPT[4][4];      // all common transversals for cell (i,j)
static std::mutex mtx;

static std::vector<Cell> common(int U, int W) {
    std::vector<Cell> o; for (Cell c : transversals(U)) if (is_transversal(c, W)) o.push_back(c); return o;
}
static Cell min_trans(Cell c) { Cell m = c; for (int p = 1; p < 25; p++) m = std::min(m, translate(c, p)); return m; }
static Cell min_zero_trans(Cell c) { Cell m = ~0u; for (int e = 0; e < 25; e++) if (c >> e & 1) m = std::min(m, translate(c, subq(0, e))); return m; }

static void cellkey(Cell b, int U, const Cell* Aj, int8_t* kk, uint64_t& h) {
    // self pushforward (24) + cross with Aj (24) if Aj
    h = 0; int cb[5];
    for (int K = 0; K < 6; K++) {
        proj(b, K, cb); int cv[5]; conv(cb, cb, cv);
        int cx[5] = {0, 0, 0, 0, 0};
        if (Aj) { int ca[5]; proj(*Aj, K, ca); conv(ca, cb, cx); }
        for (int r = 1; r < 5; r++) {
            kk[K * 4 + r - 1] = (int8_t)cv[r]; kk[24 + K * 4 + r - 1] = (int8_t)cx[r];
            h += (uint64_t)cv[r] * RNDK[K * 4 + r - 1] + (uint64_t)cx[r] * RNDK[24 + K * 4 + r - 1];
        }
    }
}
// enumerate rows with subgroup U, cell options opts[j] (cell 0 restricted to first0), condition self(U)
// and (if A) cross with A. Returns rows.
static std::vector<Row> mitm(int U, const std::vector<Cell> opts[4], const Row* A) {
    int tgt[48]; uint64_t HT = 0;
    for (int K = 0; K < 6; K++) for (int r = 1; r < 5; r++) { tgt[K * 4 + r - 1] = (K == U) ? 20 : 16; tgt[24 + K * 4 + r - 1] = A ? 20 : 0; }
    for (int t = 0; t < 48; t++) HT += (uint64_t)tgt[t] * RNDK[t];
    std::vector<int8_t> key[4]; std::vector<uint64_t> hc[4];
    for (int j = 0; j < 4; j++) {
        key[j].resize(opts[j].size() * 48); hc[j].resize(opts[j].size());
        for (size_t x = 0; x < opts[j].size(); x++) cellkey(opts[j][x], U, A ? &(*A)[j] : nullptr, &key[j][x * 48], hc[j][x]);
    }
    std::vector<std::pair<uint64_t, uint64_t>> left;
    for (size_t a = 0; a < opts[0].size(); a++) for (size_t c = 0; c < opts[2].size(); c++) left.push_back({hc[0][a] + hc[2][c], ((uint64_t)a << 32) | c});
    std::sort(left.begin(), left.end());
    std::vector<Row> out;
    for (size_t b = 0; b < opts[1].size(); b++) for (size_t d = 0; d < opts[3].size(); d++) {
        uint64_t need = HT - hc[1][b] - hc[3][d];
        auto it = std::lower_bound(left.begin(), left.end(), std::make_pair(need, (uint64_t)0));
        for (; it != left.end() && it->first == need; ++it) {
            size_t a = it->second >> 32, c = it->second & 0xffffffffu;
            bool ok = true;
            for (int t = 0; t < 48; t++) if (key[0][a * 48 + t] + key[1][b * 48 + t] + key[2][c * 48 + t] + key[3][d * 48 + t] != tgt[t]) { ok = false; break; }
            if (!ok) continue;
            Row R = {opts[0][a], opts[1][b], opts[2][c], opts[3][d]};
            if (!direct_self(R.data(), U) || (A && !direct_cross(A->data(), R.data()))) { printf("ERROR direct\n"); continue; }
            out.push_back(R);
        }
    }
    return out;
}
static int column_fail(const Cell D[4][4]) {
    int fails = 0, d[25];
    for (int j = 0; j < 4; j++) {
        int s[25] = {0};
        for (int i = 0; i < 4; i++) { diffcount(D[i][j], D[i][j], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
        bool ok = (s[0] == 20); for (int q = 1; q < 25 && ok; q++) if (s[q] != (INSUB[S[j]][q] ? 0 : 4)) ok = false;
        if (!ok) fails++;
    }
    for (int j = 0; j < 4; j++) for (int jj = 0; jj < 4; jj++) if (j != jj) {
        int s[25] = {0};
        for (int i = 0; i < 4; i++) { diffcount(D[i][j], D[i][jj], d); for (int q = 0; q < 25; q++) s[q] += d[q]; }
        for (int q = 0; q < 25; q++) if (s[q] != 4) { fails++; break; }
    }
    return fails;
}

int main(int argc, char** argv) {
    set_idle(); init_group(); init_hash();
    std::string ty = argv[1]; int nth = argc > 2 ? atoi(argv[2]) : 1; if (nth > 4) nth = 4;
    if (ty == "ctl2") {
        // positive control of the triple/column stage: row 1 = class rep, rows 2..4 with subgroups argv[3..5],
        // cells plain transversals (column restriction dropped), rows normalized by translation.
        int id0 = atoi(argv[2]); S[0] = 0; for (int i = 1; i < 4; i++) S[i] = atoi(argv[2 + i]);
        FILE* f = fopen("classes.txt", "r"); char line[512]; Row A{};
        while (fgets(line, sizeof line, f)) { int id; unsigned long long o; unsigned a, b, c, d; if (sscanf(line, "%d %llu %x %x %x %x", &id, &o, &a, &b, &c, &d) == 6 && id == id0) A = {a, b, c, d}; }
        fclose(f);
        std::vector<Row> L[4];
        for (int i = 1; i < 4; i++) {
            std::vector<Cell> op[4]; op[1] = op[2] = op[3] = transversals(S[i]);
            std::set<Cell> s; for (Cell x : op[1]) s.insert(min_trans(x)); op[0].assign(s.begin(), s.end());
            L[i] = mitm(S[i], op, &A);
        }
        uint64_t arr = 0, colok = 0; int hist[17] = {0};
        for (const Row& r2 : L[1]) for (const Row& r3 : L[2]) { if (!direct_cross(r2.data(), r3.data())) continue;
            for (const Row& r4 : L[3]) { if (!direct_cross(r2.data(), r4.data()) || !direct_cross(r3.data(), r4.data())) continue;
                arr++; Cell D[4][4]; for (int j = 0; j < 4; j++) { D[0][j] = A[j]; D[1][j] = r2[j]; D[2][j] = r3[j]; D[3][j] = r4[j]; }
                // column check against any W: use S as row subgroups for the dual check of the transpose
                int f2 = column_fail(D); hist[f2]++;
                Cell T[4][4]; for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) T[j][i] = D[i][j];
                if (column_fail(T) == 0) colok++; } }
        printf("ctl2 class %d rows %d%d%d%d: L %zu %zu %zu, row-valid arrays %llu, transposes passing %llu, column-fail hist:", id0, S[0], S[1], S[2], S[3], L[1].size(), L[2].size(), L[3].size(), (unsigned long long)arr, (unsigned long long)colok);
        for (int t = 0; t <= 16; t++) if (hist[t]) printf(" %d:%d", t, hist[t]);
        printf("\n"); return 0;
    }
    if (ty == "ctl") {
        // control: run mitm() on the class representatives of classes.txt with plain K_k-transversal cells
        // (no column restriction), expand by translations, compare with cand.cpp's counts.
        FILE* f = fopen("classes.txt", "r"); char line[512]; int lo = atoi(argv[2]), hi = atoi(argv[3]);
        while (fgets(line, sizeof line, f)) {
            int id; unsigned long long o; unsigned a, b, c, d;
            if (sscanf(line, "%d %llu %x %x %x %x", &id, &o, &a, &b, &c, &d) != 6 || id < lo || id > hi) continue;
            Row A = {a, b, c, d};
            printf("class %d m2-mitm counts:", id);
            for (int k = 0; k < 6; k++) {
                std::vector<Cell> op[4]; op[1] = op[2] = op[3] = transversals(k);
                std::set<Cell> s; for (Cell x : op[1]) s.insert(min_trans(x)); op[0].assign(s.begin(), s.end());
                std::vector<Row> L = mitm(k, op, &A);
                std::set<Row> full; for (const Row& R : L) for (int p = 0; p < 25; p++) full.insert(Row{translate(R[0], p), translate(R[1], p), translate(R[2], p), translate(R[3], p)});
                printf(" %zu", full.size()); fflush(stdout);
            }
            printf("\n");
        }
        fclose(f); return 0;
    }
    if (ty == "31") { int s[4] = {0, 0, 0, 1}; memcpy(S, s, sizeof S); }
    else if (ty == "22") { int s[4] = {0, 0, 1, 1}; memcpy(S, s, sizeof S); }
    else if (ty == "211") { int s[4] = {0, 0, 1, 2}; memcpy(S, s, sizeof S); }
    else if (ty == "1111") { int s[4] = {0, 1, 2, 3}; memcpy(S, s, sizeof S); }
    else if (ty == "4") { int s[4] = {0, 0, 0, 0}; memcpy(S, s, sizeof S); }
    else return 1;
    for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) OPT[i][j] = common(S[i], S[j]);
    printf("type %s cells:", ty.c_str()); for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) printf(" %zu", OPT[i][j].size()); printf("\n");
    // row 1 options: cells containing 0, canonical under zero-keeping translations
    std::vector<Cell> o1[4];
    for (int j = 0; j < 4; j++) { std::set<Cell> s; for (Cell c : OPT[0][j]) if (c & 1) s.insert(min_zero_trans(c)); o1[j].assign(s.begin(), s.end()); }
    std::vector<Row> R1 = mitm(S[0], o1, nullptr);
    std::sort(R1.begin(), R1.end());
    printf("row-1 options per cell %zu %zu %zu %zu, normalized rows 1: %zu\n", o1[0].size(), o1[1].size(), o1[2].size(), o1[3].size(), R1.size()); fflush(stdout);
    // rows i options: cell (i,1) translation-class reps
    std::vector<Cell> oi[4][4];
    for (int i = 1; i < 4; i++) for (int j = 0; j < 4; j++) {
        if (j == 0) { std::set<Cell> s; for (Cell c : OPT[i][0]) s.insert(min_trans(c)); oi[i][0].assign(s.begin(), s.end()); }
        else oi[i][j] = OPT[i][j];
    }
    std::string path = "m2_" + ty + ".txt";
    std::set<size_t> done;
    { FILE* f = fopen(path.c_str(), "r"); if (f) { char b[512]; while (fgets(b, sizeof b, f)) { size_t x; if (sscanf(b, "R %zu", &x) == 1) done.insert(x); } fclose(f); } }
    { FILE* f = fopen(path.c_str(), "a"); fprintf(f, "# type %s rows1 %zu (resumed with %zu done)\n", ty.c_str(), R1.size(), done.size()); fclose(f); }
    std::atomic<size_t> next(0); std::atomic<uint64_t> totArr(0), totSurv(0), totL(0);
    auto work = [&]() {
        for (;;) {
            size_t x = next++; if (x >= R1.size()) break;
            if (done.count(x)) continue;
            const Row& A = R1[x];
            std::vector<Row> L[4];
            for (int i = 1; i < 4; i++) {
                if (i >= 2 && S[i] == S[i - 1]) { L[i] = L[i - 1]; continue; }
                L[i] = mitm(S[i], oi[i], &A);
            }
            // triples
            uint64_t arr = 0, surv = 0, p23 = 0;
            for (const Row& r2 : L[1]) for (const Row& r3 : L[2]) {
                if (!direct_cross(r2.data(), r3.data())) continue;
                p23++;
                for (const Row& r4 : L[3]) {
                    if (!direct_cross(r2.data(), r4.data()) || !direct_cross(r3.data(), r4.data())) continue;
                    arr++;
                    Cell D[4][4]; for (int j = 0; j < 4; j++) { D[0][j] = A[j]; D[1][j] = r2[j]; D[2][j] = r3[j]; D[3][j] = r4[j]; }
                    if (column_fail(D) == 0) surv++;
                }
            }
            totArr += arr; totSurv += surv; totL += L[1].size() + L[2].size() + L[3].size();
            std::lock_guard<std::mutex> g(mtx);
            FILE* f = fopen(path.c_str(), "a");
            fprintf(f, "R %zu L %zu %zu %zu pairs23 %llu arrays %llu survivors %llu\n", x, L[1].size(), L[2].size(), L[3].size(), (unsigned long long)p23, (unsigned long long)arr, (unsigned long long)surv);
            fclose(f);
        }
    };
    std::vector<std::thread> th; for (int t = 0; t < nth; t++) th.emplace_back(work); for (auto& t : th) t.join();
    FILE* f = fopen(path.c_str(), "a");
    fprintf(f, "this run: rows1 processed, total L %llu, row-valid arrays %llu, column survivors %llu\nDONE\n", (unsigned long long)totL, (unsigned long long)totArr, (unsigned long long)totSurv);
    fclose(f);
    printf("type %s: arrays %llu survivors %llu\n", ty.c_str(), (unsigned long long)totArr, (unsigned long long)totSurv);
    return 0;
}

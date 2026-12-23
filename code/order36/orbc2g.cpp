// orbc2.cpp — 段 C(速い版): (S, D) を Kb = K/Z(位数 6)の水準に細分する。LOG.md §5。
//   E_ij(k) = |D_ij ∩ kZ| (k in Kb)。Kb = Z6 (s = +1) または S3 (s = -1)。元 k = 3e + x。
//   行: sum_j E_ij = 3 Kb、M 側の和 a_ij、外側の和 b_ij。列: sum_i E_ij = 3 Kb。
//   条件: coef_u( sum_j E_ij E_i'j^{-1} ) = 6 - 2[u=1] - #{(x,y) : x in {m_i,n_i}, y in {m_i',n_i'}, x y^{-1} = u} - 3[tau が 1 と 2][u は M の外]
//   自己: 18[u=1] + 6 - 2[u=1] - (tau = 0: [u = d] + [u = d^{-1}], d = m n^{-1};  tau != 0: 3[u in M] - [u=1])
// 探索: 候補が最少の行を最初の行 r0 にし(基点の取り替えと Aut で標準形だけ)、他の行は r0 と両立する候補の表を
//   半分ずつ(M 側・外側)の突き合わせで作り、表の中で深さ優先。
// 使い方: orbc2 <s: 1 | -1> <first> <last> [file]     ログ orbc2_<z6|s3>.log(追記、済みは飛ばす)、解は .sol
// 環境変数: NOSYM=1(r0 の標準形を使わない)、R0=k(最初の行を k に固定)、TAG=文字列(ログ名に付ける)
#include <bits/stdc++.h>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace std;
typedef unsigned long long u64;
const int NMAX = 10; int n = 10; int zc = 3; // n = 水準の数、zc = Z の剰余類の大きさ(一般化: 対照用)
static double cpuSec() {
#ifdef _WIN32
    FILETIME a, b, c, d; GetProcessTimes(GetCurrentProcess(), &a, &b, &c, &d);
    return ((unsigned long long)d.dwHighDateTime << 32 | d.dwLowDateTime) * 1e-7;
#else
    return double(clock()) / CLOCKS_PER_SEC;
#endif
}
int sgn;
int mulb[6][6], invb[6];
bool useSym = true; int fixR0 = -1;

struct Vec { // 60 成分 (j, b)、値 0..3 のビット面。sh[u] = (j,b) -> e[j][u b]
    u64 lo[6], hi[6];
    signed char e[NMAX][6];
    void pack() {
        for (int u = 0; u < 6; u++) {
            u64 l = 0, h = 0;
            for (int j = 0; j < n; j++) for (int b = 0; b < 6; b++) {
                int v = e[j][mulb[u][b]];
                if (v & 1) l |= 1ull << (j * 6 + b);
                if (v & 2) h |= 1ull << (j * 6 + b);
            }
            lo[u] = l; hi[u] = h;
        }
    }
};
static inline int dotp(u64 al, u64 ah, u64 bl, u64 bh) {
    return __builtin_popcountll(al & bl) + 2 * (__builtin_popcountll(al & bh) + __builtin_popcountll(ah & bl)) + 4 * __builtin_popcountll(ah & bh);
}
// conv(A, B)(u) = sum_{j,b} A_j(u b) B_j(b) = coef_u( sum_j A_j B_j^{-1} )
static inline void conv(const Vec& A, const Vec& B, int* out) {
    for (int u = 0; u < 6; u++) out[u] = dotp(A.lo[u], A.hi[u], B.lo[0], B.hi[0]);
}
static inline u64 key6(const int* v) { u64 k = 0; for (int u = 0; u < 6; u++) k = k * 64 + (u64)(v[u] & 63); return k; }

static vector<Vec> tables(const int* cs, int half) {
    vector<Vec> out; Vec t; memset(&t, 0, sizeof t); int rs[3] = { 0, 0, 0 };
    function<void(int)> rec = [&](int j) {
        if (j == n) { if (rs[0] == zc && rs[1] == zc && rs[2] == zc) { t.pack(); out.push_back(t); } return; }
        int c = cs[j];
        for (int x0 = 0; x0 <= c; x0++) for (int x1 = 0; x0 + x1 <= c; x1++) {
            int x2 = c - x0 - x1;
            if (rs[0] + x0 > zc || rs[1] + x1 > zc || rs[2] + x2 > zc) continue;
            t.e[j][half * 3] = x0; t.e[j][half * 3 + 1] = x1; t.e[j][half * 3 + 2] = x2; rs[0] += x0; rs[1] += x1; rs[2] += x2;
            rec(j + 1);
            rs[0] -= x0; rs[1] -= x1; rs[2] -= x2;
        }
        t.e[j][half * 3] = t.e[j][half * 3 + 1] = t.e[j][half * 3 + 2] = 0;
    };
    rec(0);
    return out;
}

int Am[NMAX][NMAX], Bm[NMAX][NMAX];
int tauOf(int r) { return r == 0 ? 1 : r == 1 ? 2 : 0; }

static void selfTarget(int tau, int d, int* T) {
    for (int u = 0; u < 6; u++) {
        int t = 2 * zc - (u == 0 ? 2 : 0) + (u == 0 ? 6 * zc : 0);
        if (tau == 0) { if (u == d) t--; if (u == invb[d]) t--; }
        else { if (u < 3) t -= zc; if (u == 0) t += 1; }
        T[u] = t;
    }
}
static void pairTarget(int tau1, int m1, int n1, int tau2, int m2, int n2, int* T) { // coef_u( sum_j E_1j E_2j^{-1} )
    for (int u = 0; u < 6; u++) {
        int t = 2 * zc - (u == 0 ? 2 : 0);
        int X[2] = { m1, n1 }, Y[2] = { m2, n2 };
        for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) if (X[x] >= 0 && Y[y] >= 0 && mulb[X[x]][invb[Y[y]]] == u) t--;
        if (tau1 && tau2 && tau1 != tau2 && u >= 3) t -= zc;
        T[u] = t;
    }
}
// 行 r の (m, n) の選択肢
static vector<pair<int, int>> mnOptions(int r) {
    vector<pair<int, int>> o;
    int tau = tauOf(r);
    if (tau == 1) { for (int nn = 3; nn < 6; nn++) o.push_back({ -1, nn }); }
    else if (tau == 2) o.push_back({ 0, -1 }); // Y_* の基点で m = 単位元
    else for (int m = 0; m < 3; m++) for (int nn = 3; nn < 6; nn++) o.push_back({ m, nn });
    return o;
}

struct Ext { Vec v; int m, nn; };
vector<Vec> TM[NMAX], TU[NMAX];
Ext chosen[NMAX]; bool rowDone[NMAX];
int colsum[NMAX][6], mcnt[3], ncnt[3];
u64 depthCnt[NMAX + 1], nodes, nsol;
FILE* solf; long recId;

static bool selfOK(const Vec& v, int tau, int m, int nn) {
    int T[6], c[6];
    selfTarget(tau, (m >= 0 && nn >= 0) ? mulb[m][invb[nn]] : 0, T);
    conv(v, v, c);
    for (int u = 0; u < 6; u++) if (c[u] != T[u]) return false;
    return true;
}

// 遅延版: 表は「選んだ行のうち最初の ver[i] 個と照合済み」。分岐する行の表だけを最新にする。
int chosenOrder[NMAX], nChosen = 0;
static void dfs(int depth, vector<vector<Ext>>& pool, vector<vector<int>>& lists, int* ver) {
    if (depth == n) {
        for (int j = 0; j < n; j++) for (int k = 0; k < 6; k++) if (colsum[j][k] != zc) return;
        nsol++;
        fprintf(solf, "rec %ld s %d\n", recId, sgn);
        for (int i = 0; i < n; i++) {
            fprintf(solf, "%d %d %d :", tauOf(i), chosen[i].m, chosen[i].nn);
            for (int j = 0; j < n; j++) { fprintf(solf, " "); for (int k = 0; k < 6; k++) fprintf(solf, "%d", chosen[i].v.e[j][k]); }
            fprintf(solf, "\n");
        }
        fprintf(solf, "\n"); fflush(solf);
        return;
    }
    int r = -1; size_t best = SIZE_MAX;
    for (int i = 0; i < n; i++) if (!rowDone[i] && lists[i].size() < best) { best = lists[i].size(); r = i; }
    // 行 r の表を、まだ照合していない選択済みの行と照合する
    vector<int> cur;
    for (int yi : lists[r]) {
        const Ext& y = pool[r][yi];
        bool eq = true;
        for (int c = ver[r]; c < nChosen && eq; c++) {
            const Ext& x = chosen[chosenOrder[c]];
            int T[6];
            pairTarget(tauOf(r), y.m, y.nn, tauOf(chosenOrder[c]), x.m, x.nn, T);
            for (int u = 0; u < 6; u++) if (dotp(y.v.lo[u], y.v.hi[u], x.v.lo[0], x.v.hi[0]) != T[u]) { eq = false; break; }
        }
        if (eq) cur.push_back(yi);
    }
    if (cur.empty()) return;
    vector<int> saved; saved.swap(lists[r]);
    int savedVer = ver[r];
    rowDone[r] = true;
    for (int xi : cur) {
        const Ext& x = pool[r][xi];
        nodes++;
        if (x.m >= 0 && mcnt[x.m] >= zc) continue;
        if (x.nn >= 0 && ncnt[x.nn - 3] >= zc) continue;
        bool ok = true;
        for (int j = 0; j < n && ok; j++) for (int k = 0; k < 6; k++) if (colsum[j][k] + x.v.e[j][k] > zc) { ok = false; break; }
        if (!ok) continue;
        depthCnt[depth]++;
        chosen[r] = x; chosenOrder[nChosen++] = r;
        if (x.m >= 0) mcnt[x.m]++;
        if (x.nn >= 0) ncnt[x.nn - 3]++;
        for (int j = 0; j < n; j++) for (int k = 0; k < 6; k++) colsum[j][k] += x.v.e[j][k];
        dfs(depth + 1, pool, lists, ver);
        for (int j = 0; j < n; j++) for (int k = 0; k < 6; k++) colsum[j][k] -= x.v.e[j][k];
        if (x.m >= 0) mcnt[x.m]--;
        if (x.nn >= 0) ncnt[x.nn - 3]--;
        nChosen--;
    }
    rowDone[r] = false;
    lists[r].swap(saved); ver[r] = savedVer;
}

// 行 r の、自己条件を満たす候補 (v, d の類ごと)。戻り値: (Vec, その v で許される (m,n) の一覧)
static vector<pair<Vec, vector<pair<int, int>>>> fullCands(int r) {
    vector<pair<Vec, vector<pair<int, int>>>> out;
    int tau = tauOf(r);
    auto opts = mnOptions(r);
    // 突き合わせ: 単位元と omega の係数
    auto sig = [&](const Vec& t, int& s1, int& sw) { int c[6]; conv(t, t, c); s1 = c[0]; sw = c[1]; };
    map<pair<int, int>, vector<int>> byU;
    for (size_t k = 0; k < TU[r].size(); k++) { int s1, sw; sig(TU[r][k], s1, sw); byU[{ s1, sw }].push_back(k); }
    set<pair<int, int>> targets; // (T[0], T[1]) の可能な値
    for (auto& o : opts) { int T[6]; selfTarget(tau, (o.first >= 0 && o.second >= 0) ? mulb[o.first][invb[o.second]] : 0, T); targets.insert({ T[0], T[1] }); }
    for (auto& tm : TM[r]) {
        int s1, sw; sig(tm, s1, sw);
        for (auto& tg : targets) {
            auto f = byU.find({ tg.first - s1, tg.second - sw });
            if (f == byU.end()) continue;
            for (int k : f->second) {
                Vec v; const Vec& tu = TU[r][k];
                for (int j = 0; j < n; j++) for (int x = 0; x < 3; x++) { v.e[j][x] = tm.e[j][x]; v.e[j][3 + x] = tu.e[j][3 + x]; }
                v.pack();
                vector<pair<int, int>> ok;
                for (auto& o : opts) if (selfOK(v, tau, o.first, o.second)) ok.push_back(o);
                if (!ok.empty()) out.push_back({ v, ok });
            }
        }
    }
    return out;
}

// 基点の取り替え (g, h in M) と Aut(x -> -x) による像: e'[j][k] = e[j][phi(g^{-1} k h)]
static bool isCanon(const Vec& v) {
    for (int inv = 0; inv < 2; inv++) for (int g = 0; g < 3; g++) for (int h = 0; h < 3; h++) {
        if (!inv && !g && !h) continue;
        int cmp = 0;
        for (int j = 0; j < n && !cmp; j++) for (int k = 0; k < 6; k++) {
            int k2 = mulb[mulb[invb[g]][k]][h];
            if (inv) k2 = (k2 / 3) * 3 + (3 - k2 % 3) % 3;
            int a = v.e[j][k2], b = v.e[j][k];
            if (a != b) { cmp = a < b ? -1 : 1; break; }
        }
        if (cmp < 0) return false;
    }
    return true;
}

static void processRecord() {
    for (int r = 0; r < n; r++) { TM[r] = tables(Am[r], 0); TU[r] = tables(Bm[r], 1); rowDone[r] = false; }
    memset(colsum, 0, sizeof colsum); memset(mcnt, 0, sizeof mcnt); memset(ncnt, 0, sizeof ncnt);
    // r0 = |TM| * |TU| が最小の行
    int r0 = fixR0;
    if (r0 < 0) { double best = 1e300; for (int r = 0; r < n; r++) { double s = (double)TM[r].size() * TU[r].size(); if (s < best) { best = s; r0 = r; } } }
    auto C0 = fullCands(r0);
    depthCnt[NMAX] = C0.size();
    if (getenv("PROG")) { fprintf(stderr, "r0 %d cands %zu; tables:", r0, C0.size()); for (int r = 0; r < n; r++) fprintf(stderr, " %zux%zu", TM[r].size(), TU[r].size()); fprintf(stderr, "\n"); }
    long nR = 0;
    rowDone[r0] = true;
    // 外側の半分の表のハッシュは R ごとに作り直す
    for (auto& cr : C0) {
        const Vec& R = cr.first;
        // 標準形: 行 r0 の tau = 0 のときだけ(tau != 0 の行では M と外の役割が固定なので同じ変換が使える)
        // x -> -x の自己同型は m, n の値も写すが、全部の選択肢を試すので問題ない。
        if (useSym && !isCanon(R)) continue;
        bool cap = true;
        for (int j = 0; j < n && cap; j++) for (int k = 0; k < 6; k++) if (R.e[j][k] > zc) cap = false;
        if (!cap) continue;
        // 各行: 半分ごとの conv
        vector<vector<pair<Vec, array<int, 6>>>> partial(n); // r0 と両立しうる (v, conv(v, R))
        for (int r = 0; r < n; r++) {
            if (r == r0) continue;
            // 外側の半分を conv の値で整列し、開番地のハッシュで引く
            size_t nu = TU[r].size();
            vector<pair<u64, int>> su(nu);
            for (size_t k = 0; k < nu; k++) { int c[6]; conv(TU[r][k], R, c); su[k] = { key6(c), (int)k }; }
            sort(su.begin(), su.end());
            size_t hs = 16; while (hs < 4 * nu) hs <<= 1;
            static vector<int> hstart, hcnt; static vector<u64> hkey;
            hstart.assign(hs, -1); hcnt.assign(hs, 0); hkey.assign(hs, 0);
            for (size_t k = 0; k < nu;) {
                size_t k2 = k; while (k2 < nu && su[k2].first == su[k].first) k2++;
                size_t h = (su[k].first * 0x9E3779B97F4A7C15ull) >> 20 & (hs - 1);
                while (hstart[h] >= 0) h = (h + 1) & (hs - 1);
                hstart[h] = k; hcnt[h] = k2 - k; hkey[h] = su[k].first;
                k = k2;
            }
            // 可能な目標の集合
            set<array<int, 6>> Ts;
            for (auto& o0 : cr.second) for (auto& o : mnOptions(r)) { array<int, 6> T; pairTarget(tauOf(r), o.first, o.second, tauOf(r0), o0.first, o0.second, T.data()); Ts.insert(T); }
            vector<array<int, 6>> Tv(Ts.begin(), Ts.end());
            for (auto& tm : TM[r]) {
                int cM[6]; conv(tm, R, cM);
                for (auto& T : Tv) {
                    int need[6]; bool neg = false;
                    for (int u = 0; u < 6; u++) { need[u] = T[u] - cM[u]; if (need[u] < 0) neg = true; }
                    if (neg) continue;
                    u64 key = key6(need);
                    size_t h = (key * 0x9E3779B97F4A7C15ull) >> 20 & (hs - 1);
                    while (hstart[h] >= 0 && hkey[h] != key) h = (h + 1) & (hs - 1);
                    if (hstart[h] < 0) continue;
                    for (int q = hstart[h]; q < hstart[h] + hcnt[h]; q++) {
                        const Vec& tu = TU[r][su[q].second];
                        Vec v; bool ok = true;
                        for (int j = 0; j < n && ok; j++) for (int x = 0; x < 3; x++) {
                            v.e[j][x] = tm.e[j][x]; v.e[j][3 + x] = tu.e[j][3 + x];
                            if (v.e[j][x] + R.e[j][x] > zc || v.e[j][3 + x] + R.e[j][3 + x] > zc) { ok = false; break; }
                        }
                        if (!ok) continue;
                        for (int u = 0; u < 6; u++) { v.lo[u] = tm.lo[u] | tu.lo[u]; v.hi[u] = tm.hi[u] | tu.hi[u]; }
                        partial[r].push_back({ v, T });
                    }
                }
            }
        }
        // 各候補の自己 conv を 1 回だけ計算
        vector<vector<array<int, 6>>> selfc(n);
        for (int r = 0; r < n; r++) { selfc[r].resize(partial[r].size()); for (size_t k = 0; k < partial[r].size(); k++) conv(partial[r][k].first, partial[r][k].first, selfc[r][k].data()); }
        for (auto& o0 : cr.second) {
            vector<vector<Ext>> lists(n);
            bool ok = true;
            for (int r = 0; r < n && ok; r++) {
                if (r == r0) continue;
                auto opts = mnOptions(r);
                vector<array<int, 6>> pT(opts.size()), sT(opts.size());
                for (size_t q = 0; q < opts.size(); q++) {
                    pairTarget(tauOf(r), opts[q].first, opts[q].second, tauOf(r0), o0.first, o0.second, pT[q].data());
                    selfTarget(tauOf(r), (opts[q].first >= 0 && opts[q].second >= 0) ? mulb[opts[q].first][invb[opts[q].second]] : 0, sT[q].data());
                }
                for (size_t k = 0; k < partial[r].size(); k++) for (size_t q = 0; q < opts.size(); q++) {
                    if (pT[q] != partial[r][k].second) continue;
                    if (sT[q] != selfc[r][k]) continue;
                    lists[r].push_back({ partial[r][k].first, opts[q].first, opts[q].second });
                }
                if (lists[r].empty()) ok = false;
            }
            nodes++;
            if (!ok) continue;
            depthCnt[0]++;
            chosen[r0] = { R, o0.first, o0.second };
            if (o0.first >= 0) mcnt[o0.first]++;
            if (o0.second >= 0) ncnt[o0.second - 3]++;
            for (int j = 0; j < n; j++) for (int k = 0; k < 6; k++) colsum[j][k] += R.e[j][k];
            { vector<vector<int>> il(n); for (int r = 0; r < n; r++) { il[r].resize(lists[r].size()); iota(il[r].begin(), il[r].end(), 0); } int ver[NMAX]; for (int r = 0; r < n; r++) ver[r] = 1; chosenOrder[0] = r0; nChosen = 1; dfs(1, lists, il, ver); nChosen = 0; }
            for (int j = 0; j < n; j++) for (int k = 0; k < 6; k++) colsum[j][k] -= R.e[j][k];
            if (o0.first >= 0) mcnt[o0.first]--;
            if (o0.second >= 0) ncnt[o0.second - 3]--;
        }
    }
    rowDone[r0] = false;
}

int main(int argc, char** argv) {
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
#endif
    if (argc < 4) { fprintf(stderr, "usage: orbc2 s first last [file]\n"); return 1; }
    sgn = atoi(argv[1]);
    long first = atol(argv[2]), last = atol(argv[3]);
    const char* fn = argc > 4 ? argv[4] : "orbb_u.txt";
    if (getenv("NOSYM")) useSym = false;
    if (getenv("NLEV")) n = atoi(getenv("NLEV"));
    if (getenv("ZC")) zc = atoi(getenv("ZC"));
    if (getenv("R0")) fixR0 = atoi(getenv("R0"));
    for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) {
        int x = a % 3, e = a / 3, x2 = b % 3, e2 = b / 3;
        int x3 = ((x + (e && sgn < 0 ? 3 - x2 : x2)) % 3);
        mulb[a][b] = (e ^ e2) * 3 + x3;
    }
    for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) if (mulb[a][b] == 0) invb[a] = b;
    for (int a = 0; a < 6; a++) for (int b = 0; b < 6; b++) for (int c = 0; c < 6; c++) if (mulb[mulb[a][b]][c] != mulb[a][mulb[b][c]]) { fprintf(stderr, "assoc\n"); return 1; }
    char name[200];
    string tag = string(sgn > 0 ? "z6" : "s3") + (getenv("TAG") ? getenv("TAG") : "");
    sprintf(name, "orbc2_%s.log", tag.c_str());
    set<long> done;
    if (FILE* fi = fopen(name, "r")) { char line[1000]; while (fgets(line, sizeof line, fi)) { long id; if (sscanf(line, "rec %ld", &id) == 1 && strstr(line, "END")) done.insert(id); } fclose(fi); }
    // SKIP=ファイル: 飛ばす記録の番号(転置の相手を別に調べる場合)
    if (getenv("SKIP")) { if (FILE* fs = fopen(getenv("SKIP"), "r")) { long id; while (fscanf(fs, "%ld", &id) == 1) done.insert(id); fclose(fs); } }
    FILE* lg = fopen(name, "a");
    sprintf(name, "orbc2_%s.sol", tag.c_str());
    solf = fopen(name, "a");
    FILE* fi = fopen(fn, "r");
    if (!fi) { fprintf(stderr, "no input\n"); return 1; }
    char line[1000]; long id = -1;
    while (fgets(line, sizeof line, fi)) {
        if (line[0] != 'S') continue;
        id++;
        int Sm[NMAX][NMAX], Dm[NMAX][NMAX];
        for (int i = 0; i < n; i++) {
            fgets(line, sizeof line, fi);
            char* p = line;
            for (int j = 0; j < n; j++) Sm[i][j] = strtol(p, &p, 10);
            while (*p == ' ' || *p == '|') p++;
            for (int j = 0; j < n; j++) Dm[i][j] = strtol(p, &p, 10);
            for (int j = 0; j < n; j++) { Am[i][j] = (Sm[i][j] + Dm[i][j]) / 2; Bm[i][j] = (Sm[i][j] - Dm[i][j]) / 2; }
        }
        if (id < first || id >= last || done.count(id)) continue;
        recId = id;
        for (int d = 0; d <= n; d++) depthCnt[d] = 0;
        nodes = 0; u64 s0 = nsol;
        double t0 = cpuSec();
        processRecord();
        fprintf(lg, "rec %ld r0cands %llu depth", id, depthCnt[NMAX]);
        for (int d = 0; d < n; d++) fprintf(lg, " %llu", depthCnt[d]);
        fprintf(lg, " nodes %llu sols %llu sec %.2f END\n", nodes, nsol - s0, cpuSec() - t0);
        fflush(lg);
    }
    fclose(lg);
    return 0;
}

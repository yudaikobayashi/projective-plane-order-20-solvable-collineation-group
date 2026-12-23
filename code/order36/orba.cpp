// orba.cpp — 段 A: K(位数 18)の軌道行列 S = (|D_ij|)、水準 10 行 × Y 列 10 本。LOG.md §3。
//   行 0 は phi1、行 1 は phi2 に乗る水準。列 0 は psi1、列 1 は psi2 に乗る直線類。
//   行和・列和 18。行 i >= 2: c_i0 + c_i1 = 4、ノルム 50。行 0,1: c_i0 + c_i1 = 2、ノルム 44。
//   内積: (行 0, 行 1) = 24、(特別, 普通) = 32、(普通, 普通) = 30。列も同じ(双対)。
//   対称性: 行 2..9 の並べ替え、列 2..9 の並べ替え → 行も列も辞書式に非増加。
// 出力: orba.txt に全部の S。
#include <bits/stdc++.h>
using namespace std;
const int n = 10;
typedef array<int, n> V;
vector<V> candS, candN; // 特別な行、普通の行
int S[n][n];
int colsum[n], colsq[n], colip[n][n];
long long cnt = 0, nodes = 0;
FILE* fo;

static int ipT(int a, int b) { // 行(または列)a, b の内積の目標
    bool sa = a < 2, sb = b < 2;
    if (sa && sb) return 24;
    if (sa || sb) return 32;
    return 30;
}
static int sqT(int a) { return a < 2 ? 44 : 50; }

static void gen(vector<V>& out, int first2, int norm) {
    V v;
    function<void(int, int, int)> rec = [&](int k, int sum, int sq) {
        if (k == n) { if (sum == 18 && sq == norm) out.push_back(v); return; }
        for (int x = 0; x <= 9; x++) {
            if (sum + x > 18 || sq + x * x > norm) break;
            v[k] = x;
            if (k == 1 && v[0] + v[1] != first2) continue;
            rec(k + 1, sum + x, sq + x * x);
        }
    };
    rec(0, 0, 0);
}

static void rec(int r) {
    nodes++;
    if (r == n) {
        for (int j = 0; j < n; j++) if (colsum[j] != 18 || colsq[j] != sqT(j)) return;
        for (int j = 0; j < n; j++) for (int k = j + 1; k < n; k++) if (colip[j][k] != ipT(j, k)) return;
        cnt++;
        for (int i = 0; i < n; i++) { for (int j = 0; j < n; j++) fprintf(fo, "%d ", S[i][j]); fprintf(fo, "\n"); }
        fprintf(fo, "\n");
        return;
    }
    const vector<V>& cand = r < 2 ? candS : candN;
    for (const V& v : cand) {
        // 行の辞書式順(行 2 以降は非増加)
        if (r >= 3) { bool ok = true; for (int j = 0; j < n; j++) { if (v[j] < S[r - 1][j]) break; if (v[j] > S[r - 1][j]) { ok = false; break; } } if (!ok) continue; }
        bool ok = true;
        for (int i = 0; i < r && ok; i++) { int s = 0; for (int j = 0; j < n; j++) s += v[j] * S[i][j]; if (s != ipT(i, r)) ok = false; }
        if (!ok) continue;
        int rem = n - 1 - r;
        for (int j = 0; j < n && ok; j++) {
            int cs = colsum[j] + v[j], cq = colsq[j] + v[j] * v[j];
            if (cs > 18 || cq > sqT(j) || cs + 9 * rem < 18) ok = false;
            if (rem == 0 && (cs != 18 || cq != sqT(j))) ok = false;
        }
        if (!ok) continue;
        // 行 0,1 と列 2.. の関係: c_0j + c_1j = 4 (j >= 2)、= 2 (j < 2)
        if (r == 1) { for (int j = 0; j < n; j++) if (S[0][j] + v[j] != (j < 2 ? 2 : 4)) ok = false; }
        if (!ok) continue;
        for (int j = 0; j < n && ok; j++) for (int k = j + 1; k < n; k++) if (colip[j][k] + v[j] * v[k] > ipT(j, k)) { ok = false; break; }
        if (!ok) continue;
        // 列 2..9 の辞書式順(上の行までが等しい隣の列は非増加)
        for (int j = 2; j + 1 < n && ok; j++) {
            bool eq = true;
            for (int i = 0; i < r; i++) if (S[i][j] != S[i][j + 1]) { eq = false; break; }
            if (eq && v[j] < v[j + 1]) ok = false;
        }
        if (!ok) continue;
        for (int j = 0; j < n; j++) { S[r][j] = v[j]; colsum[j] += v[j]; colsq[j] += v[j] * v[j]; }
        for (int j = 0; j < n; j++) for (int k = j + 1; k < n; k++) colip[j][k] += v[j] * v[k];
        rec(r + 1);
        for (int j = 0; j < n; j++) { colsum[j] -= v[j]; colsq[j] -= v[j] * v[j]; }
        for (int j = 0; j < n; j++) for (int k = j + 1; k < n; k++) colip[j][k] -= v[j] * v[k];
    }
}

int main() {
    gen(candS, 2, 44);
    gen(candN, 4, 50);
    fprintf(stderr, "candidates: special %zu, normal %zu\n", candS.size(), candN.size());
    fo = fopen("orba.txt", "w");
    rec(0);
    fclose(fo);
    printf("orbit matrices S: %lld (nodes %lld)\n", cnt, nodes);
}

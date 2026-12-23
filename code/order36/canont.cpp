// canonb.cpp — orbb.txt の (S, D) を対称性で割る。
//   行 2..9 の並べ替え、列 2..9 の並べ替え、(行 0 と 1 の入れ替え + D → -D)、(列 0 と 1 の入れ替え + D → -D)。
//   標準形 = 行の順列 8! 通り × 4 について、列 2..9 を整列した符号列の最小。出力 orbb_u.txt(各類の最初の記録)。
#include <bits/stdc++.h>
using namespace std;
const int n = 10;
typedef array<unsigned char, 100> Enc;
int S[n][n], D[n][n];
static Enc canon() {
    Enc best; best.fill(255);
    for (int sr = 0; sr < 2; sr++) for (int sc = 0; sc < 2; sc++) {
        int sg = (sr ^ sc) ? -1 : 1;
        int M[n][n];
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            int ii = (sr && i < 2) ? 1 - i : i, jj = (sc && j < 2) ? 1 - j : j;
            M[i][j] = S[ii][jj] * 16 + (sg * D[ii][jj] + 8);
        }
        int p[8] = { 2, 3, 4, 5, 6, 7, 8, 9 };
        do {
            array<unsigned char, 10> cols[n];
            for (int j = 0; j < n; j++) { cols[j][0] = M[0][j]; cols[j][1] = M[1][j]; for (int k = 0; k < 8; k++) cols[j][2 + k] = M[p[k]][j]; }
            sort(cols + 2, cols + n);
            Enc e;
            for (int j = 0; j < n; j++) for (int i = 0; i < n; i++) e[j * 10 + i] = cols[j][i];
            if (e < best) best = e;
        } while (next_permutation(p, p + 8));
    }
    return best;
}
int main() {
    // canont: orbb_u.txt の各類の転置(S^T, D^T)がまた類の中にあるか(双対で閉じているか)を調べる。
    FILE* fi = fopen("orbb_u.txt", "r");
    char line[1000]; set<Enc> seen; vector<array<int,200>> recs;
    while (fgets(line, sizeof line, fi)) {
        if (line[0] != 'S') continue;
        array<int,200> r;
        for (int i = 0; i < n; i++) {
            fgets(line, sizeof line, fi);
            char* p = line;
            for (int j = 0; j < n; j++) S[i][j] = strtol(p, &p, 10);
            while (*p == ' ' || *p == '|') p++;
            for (int j = 0; j < n; j++) D[i][j] = strtol(p, &p, 10);
        }
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { r[i*10+j] = S[i][j]; r[100+i*10+j] = D[i][j]; }
        recs.push_back(r);
        seen.insert(canon());
    }
    int closed = 0, selfdual = 0; map<Enc,int> idx; { int q = 0; for (auto& r : recs) { for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { S[i][j] = r[i*10+j]; D[i][j] = r[100+i*10+j]; } idx[canon()] = q++; } } FILE* fm = fopen("transpose_map.txt", "w"); int q = 0;
    for (auto& r : recs) {
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { S[i][j] = r[i*10+j]; D[i][j] = r[100+i*10+j]; }
        Enc c0 = canon();
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) { S[i][j] = r[j*10+i]; D[i][j] = r[100+j*10+i]; }
        Enc c = canon();
        if (seen.count(c)) closed++;
        fprintf(fm, "%d %d\n", q++, idx.count(c) ? idx[c] : -1);
        if (c == c0) selfdual++;
    }
    fclose(fm);
    printf("classes %zu, transpose in the list: %d, self-dual: %d\n", recs.size(), closed, selfdual);
}

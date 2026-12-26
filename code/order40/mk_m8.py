# Makes s8_m8.cpp from the repo's s8.cpp: the same program with m = 8 columns/rows (n = 16, lambda = 4), as a positive control
# of the real search path (row list, classes, clique search). In PG(2,16) such arrays exist.
import sys
src=open(sys.argv[1],encoding='utf-8').read()
def rep(a,b,cnt=None):
    global src
    n=src.count(a)
    assert n>0 and (cnt is None or n==cnt),(a,n)
    src=src.replace(a,b)
rep("int TG[10][10][8];","int TG[8][8][8];",1)
rep("int row[10][10];","int row[8][8];",1)
rep("for (int i = 0; i < 10; i++) for (int j = i; j < 10; j++) for (int g = 0; g < 8; g++) TG[i][j][g] = (i == j) ? ((g == 0) ? 20 : (g % 2 ? 5 : 0)) : 5;",
    "for (int i = 0; i < 8; i++) for (int j = i; j < 8; j++) for (int g = 0; g < 8; g++) TG[i][j][g] = (i == j) ? ((g == 0) ? 16 : (g % 2 ? 4 : 0)) : 4;",1)
rep("for (int j = 0; j < 10; j++) row[0][j] = (j < 5) ? repA : repB;","for (int j = 0; j < 8; j++) row[0][j] = (j < 4) ? repA : repB;",1)
rep("int c[5];\n        for (int idx = 0; idx < 1048576; idx++) { int t = idx; for (int k = 0; k < 5; k++) { c[k] = t & 15; t >>= 4; }",
    "int c[4];\n        for (int idx = 0; idx < 65536; idx++) { int t = idx; for (int k = 0; k < 4; k++) { c[k] = t & 15; t >>= 4; }",1)
rep("for (int k = 0; k < 5; k++) for (int g = 0; g < 8; g++) { cr[g] += PV[row[0][base+k]][c[k]][g]; se[g] += PV[c[k]][c[k]][g]; }",
    "for (int k = 0; k < 4; k++) for (int g = 0; g < 8; g++) { cr[g] += PV[row[0][base+k]][c[k]][g]; se[g] += PV[c[k]][c[k]][g]; }",1)
rep("halves(0, !plantMode, L, r0); halves(5, false, Rr, r0);","halves(0, !plantMode, L, r0); halves(4, false, Rr, r0);",1)
rep("R.push_back((u64)h.cells | ((u64)rc << 20));","R.push_back((u64)h.cells | ((u64)rc << 16));",1)
rep("int v[8] = {0}; for (int k = 0; k < 10; k++) { const int *p = PV[a[k]][b[k]];","int v[8] = {0}; for (int k = 0; k < 8; k++) { const int *p = PV[a[k]][b[k]];",1)
rep("auto unpack = [&](u64 x, int *c) { for (int k = 0; k < 10; k++) { c[k] = x & 15; x >>= 4; } };","auto unpack = [&](u64 x, int *c) { for (int k = 0; k < 8; k++) { c[k] = x & 15; x >>= 4; } };",1)
# canon
rep("for (int k = 0; k < 10; k++) { int x = autCell[a][c[k]]; x = shiftCell[k < 5 ? colShiftA[a] : colShiftB[a]][x]; x = shiftCell[r][x]; d[k] = x; }",
    "for (int k = 0; k < 8; k++) { int x = autCell[a][c[k]]; x = shiftCell[k < 4 ? colShiftA[a] : colShiftB[a]][x]; x = shiftCell[r][x]; d[k] = x; }",1)
rep("if (swapBlk[a]) for (int k = 0; k < 5; k++) swap(d[k], d[5+k]);\n            sort(d, d+5); sort(d+5, d+10);\n            u64 v = 0; for (int k = 0; k < 10; k++) v = (v << 4) | d[k];",
    "if (swapBlk[a]) for (int k = 0; k < 4; k++) swap(d[k], d[4+k]);\n            sort(d, d+4); sort(d+4, d+8);\n            u64 v = 0; for (int k = 0; k < 8; k++) v = (v << 4) | d[k];",1)
rep("{ u64 y = cv; for (int k = 9; k >= 0; k--) { r2[k] = y & 15; y >>= 4; } }","{ u64 y = cv; for (int k = 7; k >= 0; k--) { r2[k] = y & 15; y >>= 4; } }",1)
rep("static vector<u64> vL(1048576), vR(1048576);\n            for (int idx = 0; idx < 1048576; idx++) { int t = idx; u64 a = 0, b = 0;\n                for (int k = 0; k < 5; k++) { int cc = t & 15; t >>= 4; const int *p = PV[r2[k]][cc], *q = PV[r2[5+k]][cc];",
    "static vector<u64> vL(65536), vR(65536);\n            for (int idx = 0; idx < 65536; idx++) { int t = idx; u64 a = 0, b = 0;\n                for (int k = 0; k < 4; k++) { int cc = t & 15; t >>= 4; const int *p = PV[r2[k]][cc], *q = PV[r2[4+k]][cc];",1)
rep("const u64 T5 = 0x0505050505050505ULL;","const u64 T5 = 0x0404040404040404ULL;",1)
rep("if (vL[x & 0xFFFFF] + vR[x >> 20] == T5)","if (vL[x & 0xFFFF] + vR[x >> 16] == T5)",1)
rep("if (best >= 8) return;","if (best >= 6) return;")
rep("for (int j = 0; j < 10; j++) v += PVp[a[j]][b[j]]; if (v == 0x0505050505050505ULL)","for (int j = 0; j < 8; j++) v += PVp[a[j]][b[j]]; if (v == 0x0404040404040404ULL)",1)
rep("if (best >= 8) nfull++;","if (best >= 6) nfull++;",1)
rep("for (int k = 0; k < 10; k++) fprintf(lg, \" %d\", r2[k]);","for (int k = 0; k < 8; k++) fprintf(lg, \" %d\", r2[k]);",1)
rep("(10 needed), classes reaching 10","(8 needed), classes reaching 8",1)
rep("int r2[10];","int r2[8];",1)
rep("int c[10]; unpack(x, c);","int c[8]; unpack(x, c);")
rep("cand.push_back(vector<int>(c, c+10));","cand.push_back(vector<int>(c, c+8));",1)
rep("int d[10];","int d[8];",1)
rep('fopen("s8_classes.log", "w")','fopen("s8_m8_classes.log", "w")',1)
open(sys.argv[2],'w',encoding='utf-8').write(src)

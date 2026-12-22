/* arr25.c  --- order-100 (Z10xZ10) array model over Q = Z5^2.
 *
 * Cells D_ij (i,j=1..4) are 5-subsets of Q = Z5^2, D_ij a transversal of U_i.
 *   row:   sum_j D_ij^{-1}D_ij = 20*1 + 4*(Q - U_i)
 *   cross: sum_j D_ij^{-1}D_i'j = 4*Q        (i != i')
 *
 * modes:
 *   rows           : enumerate normalized rows for U_0 and classify them under
 *                    (per-cell rebasing) x (column perms) x (GL(2,5)-stab U_0).
 *   pair k2 t1 t2 t3 t4
 *                  : row 1 = those 4 transversals of U_0 (indices 0..3124),
 *                    find all rows 2 over subgroup U_k2 compatible with it.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int elem_of(int a, int b) { return 5*(((a%5)+5)%5) + (((b%5)+5)%5); }
static int ea(int e) { return e/5; }
static int eb(int e) { return e%5; }
static int esub(int x, int y) { return elem_of(ea(x)-ea(y), eb(x)-eb(y)); }

static int inU[6][25], cosetlab[6][25], outIdx[6][20];
static void init_groups(void) {
    for (int k = 0; k < 6; k++) {
        for (int e = 0; e < 25; e++) {
            int a = ea(e), b = eb(e);
            if (k == 0) { cosetlab[k][e] = a; }
            else { int c = k-1; cosetlab[k][e] = (((b - c*a)%5)+5)%5; }
            inU[k][e] = (cosetlab[k][e] == 0);
        }
        int m = 0; for (int e = 1; e < 25; e++) if (!inU[k][e]) outIdx[k][m++] = e;
    }
}
static void trans_elems(int k, int t, int *out) {
    for (int L = 0; L < 5; L++) {
        int d = t % 5; t /= 5;
        if (k == 0) out[L] = elem_of(L, d);
        else { int c = k-1; out[L] = elem_of(d, L + c*d); }
    }
}
/* inverse of trans_elems: element set -> index (or -1) */
static int trans_index(int k, const int *D) {
    int dig[5]; for (int L = 0; L < 5; L++) dig[L] = -1;
    for (int i = 0; i < 5; i++) {
        int e = D[i], L = cosetlab[k][e];
        if (dig[L] >= 0) return -1;
        dig[L] = (k == 0) ? eb(e) : ea(e);
    }
    int t = 0, p = 1;
    for (int L = 0; L < 5; L++) { t += dig[L]*p; p *= 5; }
    return t;
}
static void diffcnt(const int *D, int *cnt) {
    memset(cnt, 0, 25*sizeof(int));
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) cnt[esub(D[j], D[i])]++;
}
static void crosscnt(const int *A, const int *B, int *cnt) {   /* b - a over a in A, b in B */
    memset(cnt, 0, 25*sizeof(int));
    for (int i = 0; i < 5; i++) for (int j = 0; j < 5; j++) cnt[esub(B[j], A[i])]++;
}
static int pack20(int k, const int *cnt, uint64_t *key) {
    uint64_t v = 0;
    for (int i = 0; i < 20; i++) { int c = cnt[outIdx[k][i]]; if (c > 4) return 0; v |= ((uint64_t)c) << (3*i); }
    *key = v; return 1;
}
static int pack25(const int *cnt, uint64_t *k1, uint64_t *k2) {  /* all 25 counts, each <=4 -> 2 words */
    uint64_t a = 0, b = 0;
    for (int e = 0; e < 25; e++) { int c = cnt[e]; if (c > 4) return 0;
        if (e < 13) a |= ((uint64_t)c) << (3*e); else b |= ((uint64_t)c) << (3*(e-13)); }
    *k1 = a; *k2 = b; return 1;
}

typedef struct { uint64_t key; int i, j; } Pair;
static int cmpPair(const void *x, const void *y) {
    const Pair *a = x, *b = y; return (a->key < b->key) ? -1 : (a->key > b->key);
}
static int cmp_u64(const void *x, const void *y) {
    uint64_t a = *(const uint64_t*)x, b = *(const uint64_t*)y;
    return (a < b) ? -1 : (a > b);
}

static int nrmT[625], nrmE[625][5], nrmCnt[625][25];
static uint64_t nrmKey[625];
static int nrmpos[3125];

/* ---------- mode pair: MITM over columns (1,2) vs (3,4) ---------- */
typedef struct { uint64_t a, b, c; int t1, t2; } Rec;   /* a,b: cross counts; c: own diff counts */
static int cmpRec(const void *x, const void *y) {
    const Rec *p = x, *q = y;
    if (p->a != q->a) return p->a < q->a ? -1 : 1;
    if (p->b != q->b) return p->b < q->b ? -1 : 1;
    if (p->c != q->c) return p->c < q->c ? -1 : 1;
    return 0;
}

int main(int argc, char **argv) {
    init_groups();
    if (argc < 2) { fprintf(stderr, "mode?\n"); return 1; }

    if (!strcmp(argv[1], "rows")) {
        int nn = 0;
        for (int t = 0; t < 3125; t++) {
            if (t % 5 != 0) continue;                 /* digit d_0 = 0  <=> contains (0,0) */
            nrmT[nn] = t; trans_elems(0, t, nrmE[nn]);
            diffcnt(nrmE[nn], nrmCnt[nn]);
            if (!pack20(0, nrmCnt[nn], &nrmKey[nn])) nrmKey[nn] = ~0ULL;
            nn++;
        }
        fprintf(stderr, "normalized transversals: %d\n", nn);
        for (int i = 0; i < 3125; i++) nrmpos[i] = -1;
        for (int i = 0; i < nn; i++) nrmpos[nrmT[i]] = i;

        Pair *P = malloc(sizeof(Pair)*(size_t)nn*nn); int np = 0;
        for (int i = 0; i < nn; i++) for (int j = 0; j < nn; j++) {
            int c[25]; for (int e = 0; e < 25; e++) c[e] = nrmCnt[i][e] + nrmCnt[j][e];
            uint64_t key; if (!pack20(0, c, &key)) continue;
            P[np].key = key; P[np].i = i; P[np].j = j; np++;
        }
        fprintf(stderr, "pairs with counts<=4: %d\n", np);
        qsort(P, np, sizeof(Pair), cmpPair);

        size_t cap = 1ULL<<26, nrows = 0;
        uint64_t *rows = malloc(cap*sizeof(uint64_t));
        for (int s = 0; s < np; ) {
            int e = s; while (e < np && P[e].key == P[s].key) e++;
            uint64_t comp = 0;
            for (int f = 0; f < 20; f++) { int c = (int)((P[s].key >> (3*f)) & 7); comp |= ((uint64_t)(4-c)) << (3*f); }
            int lo = 0, hi = np-1, found = -1;
            while (lo <= hi) { int mid = (lo+hi)/2; if (P[mid].key < comp) lo = mid+1; else if (P[mid].key > comp) hi = mid-1; else { found = mid; break; } }
            if (found >= 0) {
                int a = found; while (a > 0 && P[a-1].key == comp) a--;
                int b = found; while (b+1 < np && P[b+1].key == comp) b++;
                for (int x = s; x < e; x++) for (int y = a; y <= b; y++) {
                    if (nrows == cap) { cap *= 2; rows = realloc(rows, cap*sizeof(uint64_t)); }
                    rows[nrows++] = (uint64_t)P[x].i | ((uint64_t)P[x].j<<10) | ((uint64_t)P[y].i<<20) | ((uint64_t)P[y].j<<30);
                }
            }
            s = e;
        }
        free(P);
        fprintf(stderr, "normalized rows: %zu\n", nrows);
        qsort(rows, nrows, sizeof(uint64_t), cmp_u64);

        unsigned char *vis = calloc(nrows, 1);
        size_t *stack = malloc(sizeof(size_t)*nrows);
        int nclass = 0;
        for (size_t idx = 0; idx < nrows; idx++) {
            if (vis[idx]) continue;
            nclass++;
            uint64_t rep = rows[idx];
            size_t sp = 0; stack[sp++] = idx; vis[idx] = 1; size_t osize = 1;
            while (sp) {
                uint64_t cur = rows[stack[--sp]];
                int cp[4]; for (int c = 0; c < 4; c++) cp[c] = (int)((cur >> (10*c)) & 1023);
                int cellE[4][5];
                for (int c = 0; c < 4; c++) memcpy(cellE[c], nrmE[cp[c]], sizeof(int)*5);
                for (int gen = 0; gen < 9; gen++) {
                    int newE[4][5];
                    for (int c = 0; c < 4; c++) memcpy(newE[c], cellE[c], sizeof(int)*5);
                    if (gen < 4) {
                        int d = -1; for (int i = 0; i < 5; i++) if (ea(cellE[gen][i]) == 1) d = cellE[gen][i];
                        for (int i = 0; i < 5; i++) newE[gen][i] = esub(cellE[gen][i], d);
                    } else if (gen == 4) {
                        memcpy(newE[0], cellE[1], sizeof(int)*5); memcpy(newE[1], cellE[0], sizeof(int)*5);
                    } else if (gen == 5) {
                        memcpy(newE[0], cellE[1], sizeof(int)*5); memcpy(newE[1], cellE[2], sizeof(int)*5);
                        memcpy(newE[2], cellE[3], sizeof(int)*5); memcpy(newE[3], cellE[0], sizeof(int)*5);
                    } else {
                        int g = gen - 6;
                        for (int c = 0; c < 4; c++) for (int i = 0; i < 5; i++) {
                            int A = ea(cellE[c][i]), B = eb(cellE[c][i]);
                            if (g == 0) newE[c][i] = elem_of(2*A, B);
                            else if (g == 1) newE[c][i] = elem_of(A, 2*B);
                            else newE[c][i] = elem_of(A, A+B);
                        }
                    }
                    uint64_t v = 0; int bad = 0;
                    for (int c = 0; c < 4; c++) {
                        int t = trans_index(0, newE[c]);
                        if (t < 0 || t % 5 != 0) { bad = 1; break; }
                        v |= ((uint64_t)nrmpos[t]) << (10*c);
                    }
                    if (bad) { fprintf(stderr, "ERROR bad image gen %d\n", gen); return 2; }
                    size_t lo = 0, hi = nrows-1; long long f = -1;
                    while (lo <= hi) { size_t mid = lo + (hi-lo)/2;
                        if (rows[mid] < v) lo = mid+1;
                        else if (rows[mid] > v) { if (mid == 0) break; hi = mid-1; }
                        else { f = (long long)mid; break; } }
                    if (f < 0) { fprintf(stderr, "ERROR image not a row (gen %d)\n", gen); return 2; }
                    if (!vis[f]) { vis[f] = 1; stack[sp++] = (size_t)f; osize++; }
                }
            }
            printf("CLASS %d  orbit %zu  rep %d %d %d %d\n", nclass, osize,
                   nrmT[(int)(rep&1023)], nrmT[(int)((rep>>10)&1023)],
                   nrmT[(int)((rep>>20)&1023)], nrmT[(int)((rep>>30)&1023)]);
            fflush(stdout);
        }
        fprintf(stderr, "classes: %d\n", nclass);
        return 0;
    }

    if (!strcmp(argv[1], "pair")) {
        if (argc < 7) { fprintf(stderr, "pair k2 t1 t2 t3 t4\n"); return 1; }
        int k2 = atoi(argv[2]);
        int R1[4][5];
        for (int j = 0; j < 4; j++) trans_elems(0, atoi(argv[3+j]), R1[j]);
        /* sanity: row 1 satisfies the row condition */
        { int c[25]; memset(c,0,sizeof(c));
          for (int j = 0; j < 4; j++) { int d[25]; diffcnt(R1[j], d); for (int e=0;e<25;e++) c[e]+=d[e]; }
          int ok = (c[0] == 20);
          for (int e = 1; e < 25; e++) { int want = inU[0][e] ? 0 : 4; if (c[e] != want) ok = 0; }
          if (!ok) { fprintf(stderr, "row 1 does NOT satisfy the row condition\n"); return 3; } }

        /* all transversals of U_k2 */
        static int TE[3125][5], TC[3125][25];
        for (int t = 0; t < 3125; t++) { trans_elems(k2, t, TE[t]); diffcnt(TE[t], TC[t]); }

        /* columns 1,2 : record (cross counts, own counts) ; row2 cell in col j */
        size_t cap = 1ULL<<22, n12 = 0;
        Rec *A = malloc(cap*sizeof(Rec));
        for (int t1 = 0; t1 < 3125; t1++) for (int t2 = 0; t2 < 3125; t2++) {
            int cr[25], ow[25];
            int x1[25], x2[25];
            crosscnt(R1[0], TE[t1], x1); crosscnt(R1[1], TE[t2], x2);
            int bad = 0;
            for (int e = 0; e < 25; e++) { cr[e] = x1[e]+x2[e]; if (cr[e] > 4) { bad = 1; break; } }
            if (bad) continue;
            for (int e = 0; e < 25; e++) { ow[e] = TC[t1][e]+TC[t2][e]; }
            uint64_t a, b, c;
            if (!pack25(cr, &a, &b)) continue;
            if (!pack20(k2, ow, &c)) continue;
            if (n12 == cap) { cap *= 2; A = realloc(A, cap*sizeof(Rec)); }
            A[n12].a = a; A[n12].b = b; A[n12].c = c; A[n12].t1 = t1; A[n12].t2 = t2; n12++;
        }
        fprintf(stderr, "col(1,2) candidates: %zu\n", n12);
        qsort(A, n12, sizeof(Rec), cmpRec);

        /* columns 3,4 : look up complement */
        uint64_t FA, FB, FC;
        { int full[25]; for (int e = 0; e < 25; e++) full[e] = 4; pack25(full, &FA, &FB);
          int ow[25]; for (int e = 0; e < 25; e++) ow[e] = 4; pack20(k2, ow, &FC); }
        long long nsol = 0;
        for (int t3 = 0; t3 < 3125; t3++) for (int t4 = 0; t4 < 3125; t4++) {
            int cr[25], ow[25], x1[25], x2[25];
            crosscnt(R1[2], TE[t3], x1); crosscnt(R1[3], TE[t4], x2);
            int bad = 0;
            for (int e = 0; e < 25; e++) { cr[e] = x1[e]+x2[e]; if (cr[e] > 4) { bad = 1; break; } }
            if (bad) continue;
            for (int e = 0; e < 25; e++) ow[e] = TC[t3][e]+TC[t4][e];
            /* need complement */
            int crc[25], owc[25];
            for (int e = 0; e < 25; e++) { crc[e] = 4 - cr[e]; if (crc[e] < 0) { bad = 1; break; } }
            if (bad) continue;
            for (int i = 0; i < 20; i++) { int e = outIdx[k2][i]; owc[e] = 4 - ow[e]; if (owc[e] < 0) { bad = 1; break; } }
            if (bad) continue;
            /* identity of own counts: each cell contributes 5 ; 4 cells -> 20 automatically */
            Rec key; uint64_t a, b, c;
            if (!pack25(crc, &a, &b)) continue;
            if (!pack20(k2, owc, &c)) continue;
            key.a = a; key.b = b; key.c = c; key.t1 = key.t2 = 0;
            Rec *hit = bsearch(&key, A, n12, sizeof(Rec), cmpRec);
            if (hit) {
                /* count all records with this key */
                size_t p = hit - A; while (p > 0 && cmpRec(&A[p-1], &key) == 0) p--;
                while (p < n12 && cmpRec(&A[p], &key) == 0) {
                    nsol++;
                    if (nsol <= 5) printf("SOL row2 = %d %d %d %d (k2=%d)\n", A[p].t1, A[p].t2, t3, t4, k2);
                    p++;
                }
            }
        }
        printf("compatible rows 2: %lld  (k2 = %d)\n", nsol, k2);
        return 0;
    }

    if (!strcmp(argv[1], "full")) {
        if (argc < 6) { fprintf(stderr, "full t1 t2 t3 t4\n"); return 1; }
        int R1[4][5];
        for (int j = 0; j < 4; j++) trans_elems(0, atoi(argv[2+j]), R1[j]);
        { int c[25]; memset(c,0,sizeof(c));
          for (int j = 0; j < 4; j++) { int d[25]; diffcnt(R1[j], d); for (int e=0;e<25;e++) c[e]+=d[e]; }
          int ok = (c[0] == 20);
          for (int e = 1; e < 25; e++) { int want = inU[0][e] ? 0 : 4; if (c[e] != want) ok = 0; }
          if (!ok) { fprintf(stderr, "row 1 invalid\n"); return 3; } }

        /* candidate rows compatible with row 1, over every subgroup k */
        int capC = 1 << 16, nC = 0;
        int (*cand)[5] = malloc(sizeof(int)*5*capC);   /* k, t1..t4 */
        static int TE[3125][5], TC[3125][25];
        uint64_t FA, FB, FC;
        { int full[25]; for (int e = 0; e < 25; e++) full[e] = 4; pack25(full, &FA, &FB); (void)FC; }
        for (int k2 = 0; k2 < 6; k2++) {
            for (int t = 0; t < 3125; t++) { trans_elems(k2, t, TE[t]); diffcnt(TE[t], TC[t]); }
            size_t cap = 1ULL<<22, n12 = 0;
            Rec *A = malloc(cap*sizeof(Rec));
            for (int t1 = 0; t1 < 3125; t1++) for (int t2 = 0; t2 < 3125; t2++) {
                int cr[25], ow[25], x1[25], x2[25], bad = 0;
                crosscnt(R1[0], TE[t1], x1); crosscnt(R1[1], TE[t2], x2);
                for (int e = 0; e < 25; e++) { cr[e] = x1[e]+x2[e]; if (cr[e] > 4) { bad = 1; break; } }
                if (bad) continue;
                for (int e = 0; e < 25; e++) ow[e] = TC[t1][e]+TC[t2][e];
                uint64_t a, b, c;
                if (!pack25(cr, &a, &b)) continue;
                if (!pack20(k2, ow, &c)) continue;
                if (n12 == cap) { cap *= 2; A = realloc(A, cap*sizeof(Rec)); }
                A[n12].a = a; A[n12].b = b; A[n12].c = c; A[n12].t1 = t1; A[n12].t2 = t2; n12++;
            }
            qsort(A, n12, sizeof(Rec), cmpRec);
            long long nsol = 0;
            for (int t3 = 0; t3 < 3125; t3++) for (int t4 = 0; t4 < 3125; t4++) {
                int cr[25], ow[25], x1[25], x2[25], bad = 0;
                crosscnt(R1[2], TE[t3], x1); crosscnt(R1[3], TE[t4], x2);
                for (int e = 0; e < 25; e++) { cr[e] = x1[e]+x2[e]; if (cr[e] > 4) { bad = 1; break; } }
                if (bad) continue;
                for (int e = 0; e < 25; e++) ow[e] = TC[t3][e]+TC[t4][e];
                int crc[25], owc[25];
                for (int e = 0; e < 25; e++) { crc[e] = 4 - cr[e]; if (crc[e] < 0) { bad = 1; break; } }
                if (bad) continue;
                for (int i = 0; i < 20; i++) { int e = outIdx[k2][i]; owc[e] = 4 - ow[e]; if (owc[e] < 0) { bad = 1; break; } }
                if (bad) continue;
                Rec key; uint64_t a, b, c;
                if (!pack25(crc, &a, &b)) continue;
                if (!pack20(k2, owc, &c)) continue;
                key.a = a; key.b = b; key.c = c; key.t1 = key.t2 = 0;
                Rec *hit = bsearch(&key, A, n12, sizeof(Rec), cmpRec);
                if (!hit) continue;
                size_t p = hit - A; while (p > 0 && cmpRec(&A[p-1], &key) == 0) p--;
                while (p < n12 && cmpRec(&A[p], &key) == 0) {
                    if (nC == capC) { capC *= 2; cand = realloc(cand, sizeof(int)*5*capC); }
                    cand[nC][0] = k2; cand[nC][1] = A[p].t1; cand[nC][2] = A[p].t2;
                    cand[nC][3] = t3; cand[nC][4] = t4; nC++;
                    nsol++; p++;
                }
            }
            free(A);
            fprintf(stderr, "  k=%d : %lld compatible rows\n", k2, nsol);
        }
        printf("candidates: %d\n", nC);
        /* pairwise compatibility among candidates */
        int ncl2 = 0, best = 1, found4 = 0;
        unsigned char *adj = calloc((size_t)nC*nC, 1);
        int CE[6][3125][5];
        for (int k = 0; k < 6; k++) for (int t = 0; t < 3125; t++) trans_elems(k, t, CE[k][t]);
        for (int x = 0; x < nC; x++) for (int y = x+1; y < nC; y++) {
            int cr[25]; memset(cr, 0, sizeof(cr));
            int ok = 1;
            for (int j = 0; j < 4; j++) {
                int t[25]; crosscnt(CE[cand[x][0]][cand[x][1+j]], CE[cand[y][0]][cand[y][1+j]], t);
                for (int e = 0; e < 25; e++) { cr[e] += t[e]; if (cr[e] > 4) { ok = 0; } }
                if (!ok) break;
            }
            if (ok) for (int e = 0; e < 25; e++) if (cr[e] != 4) { ok = 0; break; }
            if (ok) { adj[(size_t)x*nC+y] = adj[(size_t)y*nC+x] = 1; ncl2++; }
        }
        printf("compatible candidate pairs: %d\n", ncl2);
        if (nC > 0) best = 2;
        int listall = (getenv("ARR25_ALL") != NULL);
        for (int x = 0; x < nC && (listall || !found4); x++)
          for (int y = x+1; y < nC && (listall || !found4); y++) {
            if (!adj[(size_t)x*nC+y]) continue;
            if (best < 3) best = 3;
            for (int z = y+1; z < nC; z++) {
                if (adj[(size_t)x*nC+z] && adj[(size_t)y*nC+z]) {
                    printf("FOUR ROWS: k=(0,%d,%d,%d) rows %d %d %d %d | %d %d %d %d | %d %d %d %d\n",
                        cand[x][0], cand[y][0], cand[z][0],
                        cand[x][1],cand[x][2],cand[x][3],cand[x][4],
                        cand[y][1],cand[y][2],cand[y][3],cand[y][4],
                        cand[z][1],cand[z][2],cand[z][3],cand[z][4]);
                    best = 4; found4++; if (!listall) break;
                }
            }
        }
        printf("MAXROWS %d  (4-row arrays listed: %d)\n", best, found4);
        return 0;
    }
    fprintf(stderr, "unknown mode\n");
    return 1;
}

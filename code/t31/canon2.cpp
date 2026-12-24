// canon2.cpp — canonical form of a D_00 seed (4 walks, S-block) under
//   class relabelling (S4), x -> r x, position shift, position scaling, class translations AND walk translations.
// Normal form of a labelled seed: walks ordered by their class at position 0; translations fixed by a spanning tree of the
// bipartite graph classes-walks built in the fixed order (walk 0..3, position 0..4).  Canonical = minimum over the 1920 relabellings.
// usage: canon2 in.txt out.txt   (one canonical 20-tuple per input line)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <array>
#include <algorithm>
#include <windows.h>
using namespace std;
typedef array<signed char, 20> T;
int main(int argc, char **argv) { SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    FILE *in = fopen(argv[1], "r"), *out = fopen(argv[2], "w"); char line[1024];
    int perm[24][4]; { int p[4] = {0, 1, 2, 3}, k = 0; do { memcpy(perm[k++], p, sizeof p); } while (next_permutation(p, p + 4)); }
    while (fgets(line, sizeof line, in)) { char *bar = strchr(line, '|'); if (!bar) continue; int g[4][5]; char *q = bar + 1; for (int j = 0; j < 4; j++) for (int s = 0; s < 5; s++) g[j][s] = strtol(q, &q, 10);
        T best; bool first = true;
        for (int pi = 0; pi < 24; pi++) for (int rx = 1; rx < 5; rx++) for (int k = 0; k < 5; k++) for (int qs = 1; qs < 5; qs++) {
            int h[4][5];
            for (int j = 0; j < 4; j++) { int tmp[5]; for (int s = 0; s < 5; s++) { int p = g[j][(qs * s + k) % 5]; tmp[s] = perm[pi][p / 5] * 5 + (rx * (p % 5)) % 5; } int b = tmp[0] / 5; memcpy(h[b], tmp, sizeof tmp); }
            // nodes 0..3 classes, 4..7 walks; potential pot[]: new x = x + pot[class] + pot[4+walk]
            int comp[8], pot[8]; for (int i = 0; i < 8; i++) { comp[i] = i; pot[i] = 0; }
            for (int j = 0; j < 4; j++) for (int s = 0; s < 5; s++) { int e = h[j][s] / 5, x = h[j][s] % 5; if (comp[e] != comp[4 + j]) { int d = ((-(x + pot[e] + pot[4 + j])) % 5 + 5) % 5; int cb = comp[4 + j], ca = comp[e];
                // shift the whole component of the walk j by d (walk nodes +d, class nodes -d keeps internal edges)  -- components are trees glued: shift all walk nodes of cb by d and all class nodes of cb by -d
                for (int z = 0; z < 8; z++) if (comp[z] == cb) { pot[z] = (pot[z] + (z >= 4 ? d : 5 - d)) % 5; comp[z] = ca; } } }
            T t; for (int j = 0; j < 4; j++) for (int s = 0; s < 5; s++) { int e = h[j][s] / 5, x = h[j][s] % 5; t[j * 5 + s] = e * 5 + (x + pot[e] + pot[4 + j]) % 5; }
            if (first || t < best) { best = t; first = false; } }
        for (int i = 0; i < 20; i++) fprintf(out, " %d", best[i]); fprintf(out, "\n"); }
    fclose(out); return 0; }

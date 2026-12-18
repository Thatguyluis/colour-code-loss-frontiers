/* d3enum.c — exhaustive enumeration of all valid depth-6 two-ancilla schedules of the
 * d=3 triangular colour code (faces F0={1,2,3,4}, F1={0,1,3,5}, F2={3,4,5,6}) with the
 * exact weight-2 check of d3_all.py (patterns A and B) for both memories.
 *
 * Validity: each ancilla (X_f, Z_f) maps its 4 qubits injectively to layers 0..5; no qubit
 * is used twice in one layer; for every (X_f, Z_g) pair with shared qubits S the number of
 * q in S with x_f(q) < z_g(q) is even (f = g included).
 *
 * Usage: d3enum [-t threads] [-k sampleK] [-o both3.txt] [-s sample.txt]
 *   both3.txt : one line per schedule with no weight-2 logical in both memories: 24 layer
 *               values in the order X0(q1 q2 q3 q4) Z0(..) X1(q0 q1 q3 q5) Z1 X2(q3 q4 q5 q6) Z2
 *   sample.txt: every schedule whose hash % sampleK == 0, same 24 values + " Zw2 Xw2"
 *               (1 = a weight-2 undetectable logical exists in that memory).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <omp.h>

#define NQ 7
#define NF 3
#define D 6
static const int FACES[NF][4] = {{1,2,3,4},{0,1,3,5},{3,4,5,6}};
static const int LINES[7][3] = {{0,1,2},{0,3,4},{0,5,6},{1,3,6},{1,4,5},{2,3,5},{2,4,6}};
static int third[NQ][NQ];
static int perms[360][4];
static int nperm = 0;

/* schedule: lay[kind][face][qubit] = layer, -1 if qubit not in face; kind 0 = X, 1 = Z */
typedef struct { int lay[2][NF][NQ]; } Sched;

typedef struct { int q; int t; } Ins;      /* time doubled: gate at 12r+2l, after gate +1, input -2, final 100 */

/* Exact port of d3_all.evaluate(): C = check kind whose outcomes are detectors.
 * flips: bitmask bit (g*2+r). Returns 1 iff all detectors zero and logical flipped. */
static inline int evaluate(const Sched *S, int C, const Ins *ins, int nins, int flips) {
    int finpar[NQ] = {0};
    for (int i = 0; i < nins; i++) finpar[ins[i].q] ^= 1;
    int logical = 0;
    for (int q = 0; q < NQ; q++) logical ^= finpar[q];
    if (!logical) return 0;
    for (int g = 0; g < NF; g++) {
        int par[2] = {0, 0}, fin = 0;
        for (int k = 0; k < 4; k++) {
            int q = FACES[g][k];
            fin ^= finpar[q];
            for (int r = 0; r < 2; r++) {
                int t = 12 * r + 2 * S->lay[C][g][q];
                for (int i = 0; i < nins; i++)
                    if (ins[i].q == q && ins[i].t < t) par[r] ^= 1;
            }
        }
        int fl0 = (flips >> (g * 2)) & 1, fl1 = (flips >> (g * 2 + 1)) & 1;
        int d0 = par[0] ^ fl0;
        int d1 = par[0] ^ fl0 ^ par[1] ^ fl1;
        int d2 = par[1] ^ fl1 ^ fin;
        if (d0 | d1 | d2) return 0;
    }
    return 1;
}

/* Exact port of d3_all.has_w2(layers, basis). basis 0 = 'Z' memory (H = X ancillas, C = Z checks),
 * basis 1 = 'X' memory (dual). */
static int has_w2(const Sched *S, int basis) {
    int H = basis == 0 ? 0 : 1;
    int C = basis == 0 ? 1 : 0;
    int order[NF][4];
    for (int f = 0; f < NF; f++) {
        /* sort face qubits by layer of (H, f, q) */
        int qs[4]; for (int k = 0; k < 4; k++) qs[k] = FACES[f][k];
        for (int a = 0; a < 4; a++) for (int b = a + 1; b < 4; b++)
            if (S->lay[H][f][qs[b]] < S->lay[H][f][qs[a]]) { int tmp = qs[a]; qs[a] = qs[b]; qs[b] = tmp; }
        for (int k = 0; k < 4; k++) order[f][k] = qs[k];
    }
    Ins ins[8];
    for (int f = 0; f < NF; f++) {
        int c = order[f][2], dd = order[f][3], e = third[c][dd];
        for (int r = 0; r < 2; r++) {
            ins[0].q = c;  ins[0].t = 12 * r + 2 * S->lay[H][f][c] + 1;
            ins[1].q = dd; ins[1].t = 12 * r + 2 * S->lay[H][f][dd] + 1;
            /* pattern A: single error on e */
            ins[2].q = e; ins[2].t = -2;  if (evaluate(S, C, ins, 3, 0)) return 1;
            ins[2].q = e; ins[2].t = 100; if (evaluate(S, C, ins, 3, 0)) return 1;
            for (int k = 0; k < 2; k++) for (int g = 0; g < NF; g++) {
                int l = S->lay[k][g][e];
                if (l < 0) continue;
                for (int rr = 0; rr < 2; rr++) {
                    ins[2].q = e; ins[2].t = 12 * rr + 2 * l + 1;
                    if (evaluate(S, C, ins, 3, 0)) return 1;
                    if (k == C && evaluate(S, C, ins, 3, 1 << (g * 2 + rr))) return 1;
                }
            }
            /* pattern B: + length-3 suffix of another H ancilla g */
            for (int g = 0; g < NF; g++) {
                if (g == f) continue;
                for (int r2 = 0; r2 < 2; r2++) {
                    for (int k = 1; k < 4; k++) {
                        int q = order[g][k];
                        ins[1 + k].q = q; ins[1 + k].t = 12 * r2 + 2 * S->lay[H][g][q] + 1;
                    }
                    if (evaluate(S, C, ins, 5, 0)) return 1;
                }
            }
        }
    }
    return 0;
}

/* ---------- enumeration ---------- */
/* ancilla order: a = 0..5 -> (kind = a&1, face = a>>1): X0 Z0 X1 Z1 X2 Z2 */
static inline int parity_ok(const Sched *S, int xf, int zg) {
    int cnt = 0;
    for (int k = 0; k < 4; k++) {
        int q = FACES[xf][k];
        int zl = S->lay[1][zg][q];
        if (zl < 0) continue;
        if (S->lay[0][xf][q] < zl) cnt++;
    }
    return (cnt & 1) == 0;
}

static uint64_t splitmix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31);
}
static uint64_t sched_hash(const Sched *S) {
    uint64_t h = 1469598103934665603ULL;
    for (int a = 0; a < 6; a++) for (int k = 0; k < 4; k++) {
        h = splitmix(h ^ (uint64_t)S->lay[a & 1][a >> 1][FACES[a >> 1][k]]);
    }
    return h;
}

typedef struct { uint64_t total, z3, x3, both; } Counts;

static long sampleK = 0;
static FILE *fboth = NULL, *fsample = NULL;

static void print_sched(FILE *fp, const Sched *S) {
    for (int a = 0; a < 6; a++) for (int k = 0; k < 4; k++)
        fprintf(fp, "%d%s", S->lay[a & 1][a >> 1][FACES[a >> 1][k]], (a == 5 && k == 3) ? "" : " ");
}

static FILE *fall = NULL;
static void leaf(Sched *S, Counts *c) {
    c->total++;
    if (fall) {
        #pragma omp critical(all)
        { print_sched(fall, S); fputc('\n', fall); }
    }
    int wz0 = 0;(void)wz0;
    int wz = has_w2(S, 0), wx = has_w2(S, 1);
    if (!wz) c->z3++;
    if (!wx) c->x3++;
    if (!wz && !wx) {
        c->both++;
        if (fboth) {
            #pragma omp critical(both)
            { print_sched(fboth, S); fputc('\n', fboth); }
        }
    }
    if (sampleK && fsample && sched_hash(S) % (uint64_t)sampleK == 0) {
        #pragma omp critical(sample)
        { print_sched(fsample, S); fprintf(fsample, " %d %d\n", wz, wx); }
    }
}

/* used[q] bitmask of layers used on qubit q */
static void rec(int a, Sched *S, int used[NQ], Counts *c) {
    if (a == 6) { leaf(S, c); return; }
    int kind = a & 1, f = a >> 1;
    for (int p = 0; p < nperm; p++) {
        int ok = 1;
        for (int k = 0; k < 4; k++) {
            int q = FACES[f][k];
            if (used[q] & (1 << perms[p][k])) { ok = 0; break; }
        }
        if (!ok) continue;
        for (int k = 0; k < 4; k++) { int q = FACES[f][k]; S->lay[kind][f][q] = perms[p][k]; used[q] |= 1 << perms[p][k]; }
        ok = 1;
        if (kind == 0) { /* X_f vs earlier Z_g (g < f) */
            for (int g = 0; g < f && ok; g++) ok = parity_ok(S, f, g);
        } else {         /* Z_f vs X_g (g <= f) */
            for (int g = 0; g <= f && ok; g++) ok = parity_ok(S, g, f);
        }
        if (ok) rec(a + 1, S, used, c);
        for (int k = 0; k < 4; k++) { int q = FACES[f][k]; used[q] &= ~(1 << perms[p][k]); S->lay[kind][f][q] = -1; }
    }
}

int main(int argc, char **argv) {
    int nthreads = 2; const char *bothpath = NULL, *samplepath = NULL; int p0 = 0, p1 = 360;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-t")) nthreads = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-k")) sampleK = atol(argv[++i]);
        else if (!strcmp(argv[i], "-o")) bothpath = argv[++i];
        else if (!strcmp(argv[i], "-s")) samplepath = argv[++i];
        else if (!strcmp(argv[i], "-A")) fall = fopen(argv[++i], "w");
        else if (!strcmp(argv[i], "-P")) { sscanf(argv[++i], "%d:%d", &p0, &p1); }
        else if (!strcmp(argv[i], "-c")) { /* check mode: read 24 values per line from stdin, print verdicts */
            Sched S; int v[24];
            while (1) {
                for (int j = 0; j < 24; j++) if (scanf("%d", &v[j]) != 1) return 0;
                memset(S.lay, -1, sizeof S.lay);
                for (int a = 0; a < 6; a++) for (int k = 0; k < 4; k++) S.lay[a & 1][a >> 1][FACES[a >> 1][k]] = v[a * 4 + k];
                /* fill third table lazily */
                for (int i2 = 0; i2 < 7; i2++) { int x = LINES[i2][0], y = LINES[i2][1], z = LINES[i2][2];
                    third[x][y] = third[y][x] = z; third[x][z] = third[z][x] = y; third[y][z] = third[z][y] = x; }
                printf("%d %d\n", has_w2(&S, 0), has_w2(&S, 1));
            }
        }
    }
    for (int i = 0; i < 7; i++) { int x = LINES[i][0], y = LINES[i][1], z = LINES[i][2];
        third[x][y] = third[y][x] = z; third[x][z] = third[z][x] = y; third[y][z] = third[z][y] = x; }
    /* all injective maps of 4 qubits into 6 layers */
    for (int a = 0; a < D; a++) for (int b = 0; b < D; b++) for (int c = 0; c < D; c++) for (int d = 0; d < D; d++) {
        if (a == b || a == c || a == d || b == c || b == d || c == d) continue;
        perms[nperm][0] = a; perms[nperm][1] = b; perms[nperm][2] = c; perms[nperm][3] = d; nperm++;
    }
    if (bothpath) fboth = fopen(bothpath, "w");
    if (samplepath) fsample = fopen(samplepath, "w");
    Counts tot = {0, 0, 0, 0};
    double t0 = omp_get_wtime();
    /* parallel over the first ancilla's (X0) permutation index */
    #pragma omp parallel num_threads(nthreads)
    {
        Counts c = {0, 0, 0, 0};
        #pragma omp for schedule(dynamic, 1)
        for (int p = p0; p < p1; p++) {
            Sched S; int used[NQ] = {0};
            memset(S.lay, -1, sizeof S.lay);
            for (int k = 0; k < 4; k++) { int q = FACES[0][k]; S.lay[0][0][q] = perms[p][k]; used[q] |= 1 << perms[p][k]; }
            rec(1, &S, used, &c);
        }
        #pragma omp critical(reduce)
        { tot.total += c.total; tot.z3 += c.z3; tot.x3 += c.x3; tot.both += c.both; }
    }
    double t1 = omp_get_wtime();
    if (fboth) fclose(fboth);
    if (fall) fclose(fall);
    if (fsample) fclose(fsample);
    printf("total %llu Zge3 %llu Xge3 %llu both %llu time %.1fs threads %d\n",
           (unsigned long long)tot.total, (unsigned long long)tot.z3, (unsigned long long)tot.x3,
           (unsigned long long)tot.both, t1 - t0, nthreads);
    return 0;
}

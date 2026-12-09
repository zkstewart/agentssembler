/* This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
 * If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
 *
 * order_kernel.c: hic_order.py's total() and one round of climb()'s scan, in C, giving bit-identical results.
 * Built by order_kernel.py with: cc -O2 -ffp-contract=off -fno-fast-math -shared -fPIC
 *
 * Identity with the Python code rests on:
 *  - every score an integer in millionths (pair terms rounded once, by pair_score; bonuses likewise), summed in int64: integer
 *    sums are exact, so the order of addition does not matter; the total is then (s + t) / 1e6 in one division, as in Python;
 *  - integer separations (bp), and the memo bin round(between / 5000.0) done in integers, half to even as Python rounds;
 *  - every pair score computed by hic_order.py's own pair_score (numpy) through a callback, memoised here by (pair, orientations,
 *    bin); a pair seen from its other end (j before i, both flipped) gives the same value, so both share one entry;
 *  - the same candidate order and acceptance test (s > cur + 1e-6) in scan(), skipping only the identity move and, outside
 *    only_low, the second of the two ways to write a swap of two adjacent blocks (each such swap is reached once either way).
 * The memo is bounded: two tables, the current one and the previous one. When the current one is full it becomes the previous one,
 * and the old previous one is cleared. A value found only in the previous table is copied forward. Values are a pure function of
 * the key, so dropping one only costs a recomputation: the scores are unchanged.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define OK_ABI 4                  /* order_kernel.py checks this; change it whenever an exported signature changes */
typedef int64_t (*miss_cb_t)(int lo, int olo, int hi, int ohi, int64_t bin);

static int N = 0;                 /* chains in the .fai, ids in sorted-name order */
static int64_t *LEN = NULL;       /* length per chain id */
static int64_t GAP = 0;
static int32_t *GID = NULL, *LOC = NULL;   /* per chain: its group (-1: none) and its index within the group */
static int32_t *GN = NULL;        /* chains per group */
static int64_t *GOFF = NULL;      /* group g's gn x gn table starts at PT + GOFF[g] */
static int32_t *PT = NULL;        /* pair index (row of A in hic_order.py) or -1 */
static uint8_t *LOW = NULL;       /* low-information chain: no pairs in stage 1 */
static uint8_t *HASNB[2] = {NULL, NULL};  /* [stage][i]: chain i has a partner with pairs in that stage (NB[stage][i]) */
static int64_t *BS = NULL;        /* end-link bonuses, by oriented end u = 2i + o: partners BW[BS[u]..BS[u+1]), values BV */
static int32_t *BW = NULL; static int64_t *BV = NULL;   /* scores in millionths */
static uint8_t *TELL = NULL, *TELR = NULL;   /* [2i+o]: the left (right) end of oriented chain i is telomeric */
static int64_t TELBONUS = 0;
static miss_cb_t CB = NULL;

/* ---- memo: open addressing, key -> score (int64, millionths), two generations ---- */
typedef struct { uint64_t *k; int64_t *v; uint64_t cap, n; } tab_t;
static tab_t CUR = {0}, OLD = {0};
static uint64_t MAXCAP = 0, NLOOK = 0, NMISS = 0, NROT = 0;
#define EMPTY UINT64_MAX

static inline uint64_t mix(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL; x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL; return x ^ (x >> 31);
}
static int talloc(tab_t *t, uint64_t cap) {
    uint64_t *k = malloc(cap * sizeof *k); int64_t *v = malloc(cap * sizeof *v);
    if (!k || !v) { free(k); free(v); return -1; }
    for (uint64_t i = 0; i < cap; i++) k[i] = EMPTY;
    t->k = k; t->v = v; t->cap = cap; t->n = 0; return 0;
}
static void tfree(tab_t *t) { free(t->k); free(t->v); t->k = NULL; t->v = NULL; t->cap = t->n = 0; }
static void tput_nogrow(tab_t *t, uint64_t key, int64_t val) {
    uint64_t m = t->cap - 1, i = mix(key) & m;
    while (t->k[i] != EMPTY && t->k[i] != key) i = (i + 1) & m;
    if (t->k[i] == EMPTY) { t->k[i] = key; t->n++; }
    t->v[i] = val;
}
static inline int tget(const tab_t *t, uint64_t key, int64_t *val) {
    if (!t->n) return 0;
    uint64_t m = t->cap - 1, i = mix(key) & m;
    while (t->k[i] != EMPTY) { if (t->k[i] == key) { *val = t->v[i]; return 1; } i = (i + 1) & m; }
    return 0;
}
/* room for one more entry in CUR at load <= 0.5: double it while under MAXCAP, else retire it to OLD */
static int room(void) {
    if ((CUR.n + 1) * 2 <= CUR.cap) return 0;
    if (CUR.cap < MAXCAP) {
        tab_t nt; if (talloc(&nt, CUR.cap * 2)) return -1;
        for (uint64_t i = 0; i < CUR.cap; i++) if (CUR.k[i] != EMPTY) tput_nogrow(&nt, CUR.k[i], CUR.v[i]);
        tfree(&CUR); CUR = nt; return 0;
    }
    tab_t t = OLD; OLD = CUR;
    if (t.cap != CUR.cap) { tfree(&t); if (talloc(&t, OLD.cap)) return -1; }
    else { for (uint64_t i = 0; i < t.cap; i++) t.k[i] = EMPTY; t.n = 0; }
    CUR = t; NROT++; return 0;
}
static int hput(uint64_t key, int64_t val) { if (room()) return -1; tput_nogrow(&CUR, key, val); return 0; }

/* round(between / 5000.0) as Python rounds it, half to even, with floor division so negative separations (a negative --gap) agree */
static inline int64_t bin5k(int64_t between) {
    int64_t q = between / 5000, r = between % 5000;
    if (r < 0) { r += 5000; q -= 1; }
    return q + ((r > 2500 || (r == 2500 && (q & 1))) ? 1 : 0);
}

static int ERR = 0;
/* the score of chain i (orientation oi) before chain j (oj), `between` bp apart, as hic_order.py's ps() returns it */
static inline int64_t ps(int i, int oi, int j, int oj, int32_t p, int64_t between) {
    int lo, olo, hi, ohi;
    if (i < j) { lo = i; olo = oi; hi = j; ohi = oj; } else { lo = j; olo = oj ^ 1; hi = i; ohi = oi ^ 1; }
    int64_t b = bin5k(between);
    uint64_t key = (((uint64_t)p * 4 + (uint64_t)(olo * 2 + ohi)) << 32) | (uint64_t)(uint32_t)(int32_t)b;
    int64_t v; NLOOK++;
    if (tget(&CUR, key, &v)) return v;
    if (tget(&OLD, key, &v)) { if (hput(key, v)) ERR = 1; return v; }
    NMISS++;
    v = CB(lo, olo, hi, ohi, b);
    if (hput(key, v)) ERR = 1;
    return v;
}

int ok_abi(void) { return OK_ABI; }

int ok_setup(int n, const int64_t *len, int64_t gap, int ng, const int32_t *gid, const int32_t *loc, const int32_t *gn,
             const int64_t *goff, const int32_t *pt, int64_t ptlen, const uint8_t *low, const int64_t *bs, const int32_t *bw,
             const int64_t *bv, const uint8_t *hasnb0, const uint8_t *hasnb1, const uint8_t *tell, const uint8_t *telr, int64_t telbonus,
             miss_cb_t cb, uint64_t maxcap) {
    N = n; GAP = gap; TELBONUS = telbonus; CB = cb;
    int64_t nb = bs[2 * (int64_t)n];
    LEN = malloc(n * sizeof *LEN); GID = malloc(n * sizeof *GID); LOC = malloc(n * sizeof *LOC);
    GN = malloc((ng + 1) * sizeof *GN); GOFF = malloc((ng + 1) * sizeof *GOFF); PT = malloc((ptlen + 1) * sizeof *PT);
    LOW = malloc(n + 1); HASNB[0] = calloc(n + 1, 1); HASNB[1] = calloc(n + 1, 1);
    BS = malloc((2 * (int64_t)n + 1) * sizeof *BS); BW = malloc((nb + 1) * sizeof *BW); BV = malloc((nb + 1) * sizeof *BV);
    TELL = malloc(2 * (int64_t)n + 1); TELR = malloc(2 * (int64_t)n + 1);
    if (!LEN || !GID || !LOC || !GN || !GOFF || !PT || !LOW || !HASNB[0] || !HASNB[1] || !BS || !BW || !BV || !TELL || !TELR) return -1;
    memcpy(LEN, len, n * sizeof *LEN); memcpy(GID, gid, n * sizeof *GID); memcpy(LOC, loc, n * sizeof *LOC);
    memcpy(GN, gn, ng * sizeof *GN); memcpy(GOFF, goff, ng * sizeof *GOFF); memcpy(PT, pt, ptlen * sizeof *PT);
    memcpy(LOW, low, n); memcpy(BS, bs, (2 * (int64_t)n + 1) * sizeof *BS); memcpy(BW, bw, nb * sizeof *BW); memcpy(BV, bv, nb * sizeof *BV);
    memcpy(TELL, tell, 2 * (int64_t)n); memcpy(TELR, telr, 2 * (int64_t)n);
    memcpy(HASNB[0], hasnb0, n); memcpy(HASNB[1], hasnb1, n);
    MAXCAP = 64; while (MAXCAP < maxcap) MAXCAP *= 2;
    return talloc(&CUR, 64);
}

/* total(): ch[m] chain ids, ori[m] 0 for '+', 1 for '-'; stage 0 is the first search (low-information chains have no pairs) */
static double total_(int n, const int *ch, const int *ori, int stage, int64_t *st) {
    int64_t s = 0, pos = 0;
    for (int m = 0; m < n; m++) { st[m] = pos; pos += LEN[ch[m]] + GAP; }
    const uint8_t *H = HASNB[stage];
    for (int m = 0; m < n; m++) {
        int i = ch[m], oi = ori[m];
        if (H[i]) {
            int g = GID[i]; int64_t sm = st[m] + LEN[i];
            const int32_t *row = PT + GOFF[g] + (int64_t)LOC[i] * GN[g];
            for (int q = m + 1; q < n; q++) {
                int j = ch[q];
                if (GID[j] != g || (!stage && LOW[j])) continue;
                int32_t p = row[LOC[j]];
                if (p >= 0) s += ps(i, oi, j, ori[q], p, st[q] - sm);
            }
        }
        if (m + 1 < n) {
            /* bonus.get(frozenset(((i, oi), (j, flip(oj)))), 0.0) */
            int u = 2 * i + oi, w = 2 * ch[m + 1] + (ori[m + 1] ^ 1); int64_t b = 0;
            for (int64_t k = BS[u]; k < BS[u + 1]; k++) if (BW[k] == w) { b = BV[k]; break; }
            s += b;
        }
    }
    int64_t t = 0;
    if (n > 0) {
        if (TELL[2 * ch[0] + ori[0]]) t += TELBONUS;
        if (TELR[2 * ch[n - 1] + ori[n - 1]]) t += TELBONUS;
    }
    return (double)(s + t) / 1e6;   /* as Python's (s + t) / 1e6: the integer to the nearest double, then one division */
}

static int64_t *STBUF = NULL; static int STCAP = 0;
static int ensure(int n) {
    if (n <= STCAP) return 0;
    int64_t *b = realloc(STBUF, (size_t)(n + 16) * sizeof *b); if (!b) return -1;
    STBUF = b; STCAP = n + 16; return 0;
}

double ok_total(int n, const int *ch, const int *ori, int stage, int *err) {
    if (ensure(n)) { *err = 2; return 0.0; }
    double v = total_(n, ch, ori, stage, STBUF); *err = ERR; return v;
}

/* One round of climb(): returns 1 and the first accepted move, 0 if none, < 0 on error.
 * out[0..3] = size, x, pos, reversed; *sout = its score, or with no move the best score of all the candidates
 * that count for the margin (-inf if none): the climb's margin. Not counted: reversing the whole order (the same scaffold),
 * and in stage 1 blocks made only of low-information chains (no pairs there, so their moves can tie; stage 2 places them). low[m] = 1 if order[m] is a low-information chain. */
int ok_scan(int n, const int *ch, const int *ori, int stage, int only_low, const uint8_t *low, double cur, int *out, double *sout) {
    if (ensure(n)) return -2;
    int *tc = malloc((n + 1) * sizeof *tc), *to = malloc((n + 1) * sizeof *to);
    if (!tc || !to) { free(tc); free(to); return -2; }
    int found = 0; double best = -INFINITY;
    for (int size = 1; size <= n && !found; size++) {
        for (int x = 0; x + size <= n && !found; x++) {
            int alllow = 1; for (int k = x; k < x + size; k++) if (!low[k]) { alllow = 0; break; }
            if (only_low && !alllow) continue;
            int inmargin = size < n && (stage || !alllow);   /* not the whole order (the same scaffold), not stage 1's free low-information blocks */
            int nb = n - size;                       /* len(base) */
            for (int pos = 0; pos <= nb && !found; pos++) {
                for (int which = 0; which < 2 && !found; which++) {
                    if (which == 0) {
                        if (pos == x) continue;      /* t == order */
                        if (!only_low && ((pos < x && x - pos <= size) || (pos > x && pos - x < size))) continue;  /* the swap's second form */
                    }
                    /* t = base[:pos] + sg + base[pos:], base = order[:x] + order[x+size:] */
                    int k = 0;
                    for (int b = 0; b < pos; b++) { int src = b < x ? b : b + size; tc[k] = ch[src]; to[k] = ori[src]; k++; }
                    if (which == 0) for (int u = 0; u < size; u++) { tc[k] = ch[x + u]; to[k] = ori[x + u]; k++; }
                    else for (int u = size - 1; u >= 0; u--) { tc[k] = ch[x + u]; to[k] = ori[x + u] ^ 1; k++; }
                    for (int b = pos; b < nb; b++) { int src = b < x ? b : b + size; tc[k] = ch[src]; to[k] = ori[src]; k++; }
                    double s = total_(n, tc, to, stage, STBUF);
                    if (ERR) { free(tc); free(to); return -1; }
                    if (s > cur + 1e-6) { out[0] = size; out[1] = x; out[2] = pos; out[3] = which; *sout = s; found = 1; }
                    else if (inmargin && s > best) best = s;
                }
            }
        }
    }
    free(tc); free(to);
    if (!found) *sout = best;
    return found;
}

/* The double in-place reversal (escape after convergence): order[:i] + rev(order[i:j]) + rev(order[j:k]) + order[k:] for
 * bounds b[0..nb-1] (run starts and n), i < j < k taken from b in loop order. Returns 1 and the first that scores above
 * cur + 1e-6 (out[0..2] = i, j, k; *sout its score), 0 if none, < 0 on error. */
int ok_dbl(int n, const int *ch, const int *ori, int stage, int nb, const int *b, double cur, int *out, double *sout) {
    if (ensure(n)) return -2;
    int *tc = malloc((n + 1) * sizeof *tc), *to = malloc((n + 1) * sizeof *to);
    if (!tc || !to) { free(tc); free(to); return -2; }
    int found = 0;
    for (int ai = 0; ai + 2 < nb && !found; ai++)
        for (int bi = ai + 1; bi + 1 < nb && !found; bi++)
            for (int ci = bi + 1; ci < nb && !found; ci++) {
                int i = b[ai], j = b[bi], k = b[ci], q = 0;
                for (int m = 0; m < i; m++) { tc[q] = ch[m]; to[q] = ori[m]; q++; }
                for (int m = j - 1; m >= i; m--) { tc[q] = ch[m]; to[q] = ori[m] ^ 1; q++; }
                for (int m = k - 1; m >= j; m--) { tc[q] = ch[m]; to[q] = ori[m] ^ 1; q++; }
                for (int m = k; m < n; m++) { tc[q] = ch[m]; to[q] = ori[m]; q++; }
                double s = total_(n, tc, to, stage, STBUF);
                if (ERR) { free(tc); free(to); return -1; }
                if (s > cur + 1e-6) { out[0] = i; out[1] = j; out[2] = k; *sout = s; found = 1; }
            }
    free(tc); free(to);
    return found;
}

/* lookups, misses (pair_score calls), entries now held, slots allocated, generations retired */
void ok_stats(uint64_t *o) { o[0] = NLOOK; o[1] = NMISS; o[2] = CUR.n + OLD.n; o[3] = CUR.cap + OLD.cap; o[4] = NROT; }

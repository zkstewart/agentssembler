/* This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
 * If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
 *
 * order_kernel.c: hic_order.py's total() and one round of climb()'s scan, in C, giving bit-identical results.
 * Built by order_kernel.py with: cc -O2 -ffp-contract=off -fno-fast-math -shared -fPIC
 *
 * Identity with the Python code rests on:
 *  - every score an integer in millionths (pair terms rounded once, by pair_row; bonuses likewise), summed in int64: integer
 *    sums are exact, so the order of addition does not matter; the total is then (s + t) / 1e6 in one division, as in Python;
 *  - integer separations (bp), and pair terms read from score tables by integer interpolation, as hic_order.py's ps() does: one
 *    table per (pair, orientations), the score at fixed separations (knots), filled on first use by hic_order.py's own pair_row
 *    (numpy) through a callback; a pair seen from its other end (j before i, both flipped) shares the table;
 *  - the same candidate order and acceptance test (s > cur + 1e-6) in scan(), skipping only the identity move and, outside
 *    only_low, the second of the two ways to write a swap of two adjacent blocks (each such swap is reached once either way).
 * Tables are freed all at once when they would exceed a bound, and by ok_drop() between groups. They are a pure function of the
 * key, so that only costs refilling: the scores are unchanged.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#define OK_ABI 5                  /* order_kernel.py checks this; change it whenever an exported signature changes */
typedef int (*fill_cb_t)(int lo, int olo, int hi, int ohi, int64_t *table);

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
static fill_cb_t CB = NULL;

/* ---- score tables: TAB[pair * 4 + olo * 2 + ohi], KN scores (millionths) at hic_order.py's knots; NULL until first used ---- */
static int64_t **TAB = NULL, *USED = NULL;   /* USED: the filled rows of TAB, NTAB of them */
static int64_t NTAB = 0, MAXTAB = 0, XMAX = 0; static int KN = 0;
static uint64_t NLOOK = 0, NFILL = 0, NEMPTY = 0;
#define TSTEP 11                  /* hic_order.py's TSTEP, TBITS: knots every 2^TSTEP bp at first, then 2^TBITS per doubling */
#define TBITS 6
#define TOFF (1LL << (TSTEP + TBITS))

void ok_drop(void) { for (int64_t k = 0; k < NTAB; k++) { free(TAB[USED[k]]); TAB[USED[k]] = NULL; } NTAB = 0; }

static int ERR = 0;
/* the score of chain i (orientation oi) before chain j (oj), `between` bp apart, as hic_order.py's ps() returns it */
static inline int64_t ps(int i, int oi, int j, int oj, int32_t p, int64_t between) {
    int lo, olo, hi, ohi;
    if (i < j) { lo = i; olo = oi; hi = j; ohi = oj; } else { lo = j; olo = oj ^ 1; hi = i; ohi = oi ^ 1; }
    int64_t at = (int64_t)p * 4 + olo * 2 + ohi, *t = TAB[at]; NLOOK++;
    if (!t) {
        if (NTAB >= MAXTAB) { ok_drop(); NEMPTY++; }
        t = malloc(KN * sizeof *t); if (!t) { ERR = 1; return 0; }
        CB(lo, olo, hi, ohi, t); TAB[at] = t; USED[NTAB++] = at; NFILL++;
    }
    int64_t x = between + TOFF; if (x < 0) x = 0; if (x > XMAX) x = XMAX;
    int sh = TSTEP; if (x >= TOFF) sh = 63 - __builtin_clzll((uint64_t)x) - TBITS;
    int64_t k = ((int64_t)(sh - TSTEP) << TBITS) + (x >> sh), r = x & ((1LL << sh) - 1);
    return t[k] + (((t[k + 1] - t[k]) * r) >> sh);   /* >> of a negative rounds down, as Python's does */
}

int ok_abi(void) { return OK_ABI; }

int ok_setup(int n, const int64_t *len, int64_t gap, int ng, const int32_t *gid, const int32_t *loc, const int32_t *gn,
             const int64_t *goff, const int32_t *pt, int64_t ptlen, const uint8_t *low, const int64_t *bs, const int32_t *bw,
             const int64_t *bv, const uint8_t *hasnb0, const uint8_t *hasnb1, const uint8_t *tell, const uint8_t *telr, int64_t telbonus,
             fill_cb_t cb, int kn, int64_t xmax, int64_t maxtab) {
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
    int64_t np = 0; for (int64_t k = 0; k < ptlen; k++) if (pt[k] >= np) np = (int64_t)pt[k] + 1;
    KN = kn; XMAX = xmax; MAXTAB = maxtab < 1 ? 1 : maxtab;
    TAB = calloc(np * 4 + 1, sizeof *TAB); USED = malloc((np * 4 + 1) * sizeof *USED);
    return TAB && USED ? 0 : -1;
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

/* lookups, tables filled (pair_row calls), tables held, bytes they take, times emptied at the bound */
void ok_stats(uint64_t *o) { o[0] = NLOOK; o[1] = NFILL; o[2] = NTAB; o[3] = NTAB * KN * sizeof(int64_t); o[4] = NEMPTY; }

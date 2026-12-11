/* This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
 * If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
 *
 * order_kernel.c: hic_order.py's total(), one round of climb()'s scan and its other all-candidate loops, in C, giving bit-identical
 * results. A move is scored by the pairs it changes (below, "scoring a move"), not by summing all pairs again.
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
static int64_t total_(int n, const int *ch, const int *ori, int stage, int64_t *st) {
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
    return s + t;   /* in millionths; Python's score is this / 1e6: the integer to the nearest double, then one division */
}

static int64_t *STBUF = NULL; static int STCAP = 0;
static int ensure(int n) {
    if (n <= STCAP) return 0;
    int64_t *b = realloc(STBUF, (size_t)(n + 16) * sizeof *b); if (!b) return -1;
    STBUF = b; STCAP = n + 16; return 0;
}

double ok_total(int n, const int *ch, const int *ori, int stage, int *err) {
    if (ensure(n)) { *err = 2; return 0.0; }
    double v = (double)total_(n, ch, ori, stage, STBUF) / 1e6; *err = ERR; return v;
}

/* ---- scoring a move from the current order ----
 * A move rearranges the segments of the order: L [0,i), U [i,j), V [j,k), R [k,n), where L and R stay put. Pairs inside a segment keep
 * their separation, also when it is reversed (both chains turn, and the pair reads the same from its other end), so a move's score is
 * the current one, less the pairs between the segments it moves (a rectangle of CS, the prefix sums of the current pair scores), plus
 * the same pairs at their new separations, plus the change in links and telomeres. Scores being integers, this is exact.
 * The sums at new separations are not redone for every move: each is a table that the next block size extends by one chain (the
 * separations in it do not depend on the index that grows), so a move costs about n pair lookups, not n^2 / 2. */
static int on = 0;                /* the order being scored: on chains, och, oo */
static const int *och, *oo;
static int32_t *PX = NULL;        /* on x on: the pair index of two positions, -1 without pairs in this stage */
static int64_t *PP = NULL, *CS = NULL;     /* start of each position (PP[on]: the end and one gap); (on+1)^2 prefix sums */
static int64_t SCUR = 0;          /* the order's score */
#define ST(m) (PP[m])             /* start of position m */
#define LN(m) (LEN[och[m]])
#define EN(m) (PP[m] + LN(m))     /* its end */

static void free_order(void) { free(PX); free(PP); free(CS); PX = NULL; PP = NULL; CS = NULL; }

/* the pair of positions a and b (a's chain first, each turned if fa, fb), `between` bp apart */
static inline int64_t F(int a, int fa, int b, int fb, int64_t between) {
    int32_t p = PX[(int64_t)a * on + b];
    return p < 0 ? 0 : ps(och[a], oo[a] ^ fa, och[b], oo[b] ^ fb, p, between);
}

static int set_order(int n, const int *ch, const int *ori, int stage) {
    on = n; och = ch; oo = ori; int64_t w = n + 1;
    PX = malloc((int64_t)n * n * sizeof *PX + 1); PP = malloc(w * sizeof *PP); CS = calloc(w * w, sizeof *CS);
    if (!PX || !PP || !CS) { free_order(); return -1; }
    SCUR = total_(n, ch, ori, stage, PP);
    PP[n] = n ? PP[n - 1] + LEN[ch[n - 1]] + GAP : 0;
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++) {
        int i = ch[a], j = ch[b], g = GID[i];
        PX[(int64_t)a * n + b] = a == b || g < 0 || GID[j] != g || (!stage && (LOW[i] || LOW[j])) ? -1 : PT[GOFF[g] + (int64_t)LOC[i] * GN[g] + LOC[j]];
    }
    for (int a = 0; a < n; a++) for (int b = 0; b < n; b++)
        CS[(a + 1) * w + b + 1] = CS[a * w + b + 1] + CS[(a + 1) * w + b] - CS[a * w + b] + (a < b ? F(a, 0, b, 0, ST(b) - EN(a)) : 0);
    return 0;
}
/* the current score of the pairs of positions [a0,a1) with [b0,b1), a1 <= b0 */
static inline int64_t rect(int a0, int a1, int b0, int b1) {
    int64_t w = on + 1; return CS[a1 * w + b1] - CS[a0 * w + b1] - CS[a1 * w + b0] + CS[a0 * w + b0];
}
static inline int64_t bonus_(int i, int oi, int j, int oj) {    /* chain i (oi) then chain j (oj) */
    int u = 2 * i + oi, w = 2 * j + (oj ^ 1);
    for (int64_t k = BS[u]; k < BS[u + 1]; k++) if (BW[k] == w) return BV[k];
    return 0;
}
static inline int64_t lnk(int a, int fa, int b, int fb) { return bonus_(och[a], oo[a] ^ fa, och[b], oo[b] ^ fb); }
static inline int64_t tell(int a, int fa) { return TELL[2 * och[a] + (oo[a] ^ fa)] ? TELBONUS : 0; }
static inline int64_t telr(int a, int fa) { return TELR[2 * och[a] + (oo[a] ^ fa)] ? TELBONUS : 0; }
/* the change in links and telomeres when [i,k) becomes X then Y (X0..X1 and Y0..Y1 their first and last positions as they now read,
 * turned if fx, fy); j < 0: X alone */
static int64_t ends(int i, int j, int k, int X0, int X1, int fx, int Y0, int Y1, int fy) {
    int l1 = j < 0 ? X1 : Y1, fl = j < 0 ? fx : fy; int64_t d = 0;
    if (j >= 0) d += lnk(X1, fx, Y0, fy) - lnk(j - 1, 0, j, 0);
    if (i > 0) d += lnk(i - 1, 0, X0, fx) - lnk(i - 1, 0, i, 0); else d += tell(X0, fx) - tell(0, 0);
    if (k < on) d += lnk(l1, fl, k, 0) - lnk(k - 1, 0, k, 0); else d += telr(l1, fl) - telr(on - 1, 0);
    return d;
}

/* pair terms at new separations. U and V swapped (V first), neither turned: */
static inline int64_t t_lu(int a, int u, int j, int k) { return F(a, 0, u, 0, ST(u) + PP[k] - PP[j] - EN(a)); }             /* L, U */
static inline int64_t t_lv(int a, int v, int i, int j) { return F(a, 0, v, 0, ST(v) - PP[j] + PP[i] - EN(a)); }             /* L, V */
static inline int64_t t_ur(int u, int r, int j, int k) { return F(u, 0, r, 0, ST(r) - EN(u) - PP[k] + PP[j]); }             /* U, R */
static inline int64_t t_vr(int v, int r, int i, int j) { return F(v, 0, r, 0, ST(r) - EN(v) + PP[j] - PP[i]); }             /* V, R */
static inline int64_t t_vu(int v, int u, int i, int k) { return F(v, 0, u, 0, ST(u) - PP[i] + PP[k] - EN(v)); }             /* V, U */
/* position m of [i,k) turned in place with the whole of [i,k); also U turned after V, and V turned before U: */
static inline int64_t t_lm(int a, int m, int i, int k) { return F(a, 0, m, 1, PP[i] + PP[k] - PP[m + 1] - EN(a)); }         /* L, m */
static inline int64_t t_mr(int m, int r, int i, int k) { return F(m, 1, r, 0, ST(r) - PP[i] - PP[k] + PP[m + 1] - LN(m)); } /* m, R */
static inline int64_t t_wu(int v, int u, int i, int j) { return F(v, 1, u, 0, ST(u) - PP[j] - PP[i] + PP[v + 1] - LN(v)); } /* V turned, U */
static inline int64_t t_vw(int v, int u, int j, int k) { return F(v, 0, u, 1, PP[k] - PP[u + 1] - EN(v) + PP[j]); }         /* V, U turned */

/* the score of an accepted move, checked against total_() of the order it gives: 0 if they agree */
static int verify(const int *pos, const int *turn, int64_t s, int stage) {
    int *tc = malloc((on + 1) * sizeof *tc), *to = malloc((on + 1) * sizeof *to);
    if (!tc || !to || ensure(on)) { free(tc); free(to); return -2; }
    for (int m = 0; m < on; m++) { tc[m] = och[pos[m]]; to[m] = oo[pos[m]] ^ turn[m]; }
    int r = total_(on, tc, to, stage, STBUF) == s ? 0 : -3;
    free(tc); free(to); return r;
}
static int put(int *pos, int *turn, int m, int a, int b, int f) {   /* [a,b) at m, turned if f; the next m */
    for (int q = 0; q < b - a; q++, m++) { pos[m] = f ? b - 1 - q : a + q; turn[m] = f; }
    return m;
}

/* One round of climb(): returns 1 and the first accepted move, 0 if none, < 0 on error.
 * Candidates, in order: every block [x, x + size) by size then x; every place pos for it in the order without it; as it is, then
 * turned. out[0..3] = size, x, pos, reversed; *sout = its score, or with no move the best score of all the candidates
 * that count for the margin (-inf if none): the climb's margin. Not counted: reversing the whole order (the same scaffold),
 * and in stage 1 any order in which the informative chains read the same, either way round: only low-information chains have moved,
 * which have no pairs there, so such moves tie; stage 2 places them. low[m] = 1 if order[m] is a low-information chain.
 * llr, if given: instead, the best score of each chain moved alone, llr[2x], and turned in place, llr[2x + 1]; nothing is accepted. */
static int scan(int n, const int *ch, const int *ori, int stage, int only_low, const uint8_t *low, double cur, int *out, double *sout, double *llr) {
    if (set_order(n, ch, ori, stage)) return -2;
    int64_t N2 = (int64_t)n * (n + 1);
    /* sums carried from one block size to the next. Block V moved left over U (block k - j): by (i,j), by (i,k); block U moved right
     * over V (block j - i): by (j,k), by (i,k). _s: for the plain swap, _t: for the block turned. T1, T3: this block's, by i. */
    int64_t *mem = calloc(8 * N2 + 3 * (int64_t)(n + 1), sizeof *mem);
    int *np_ = malloc(2 * (int64_t)(n + 1) * sizeof *np_);
    if (!mem || !np_) { free(mem); free(np_); free_order(); return -2; }
    int64_t *Lij_s = mem, *Lij_t = mem + N2, *Lik_s = mem + 2 * N2, *Lik_t = mem + 3 * N2,
            *Rjk_s = mem + 4 * N2, *Rjk_t = mem + 5 * N2, *Rik_s = mem + 6 * N2, *Rik_t = mem + 7 * N2, *T1 = mem + 8 * N2, *T3 = T1 + n + 1;
    int64_t *NL = T3 + n + 1;   /* informative chains before each position */
    for (int m = 0; m < n; m++) NL[m + 1] = NL[m] + !low[m];
#define AT(i, k) ((int64_t)(i) * (n + 1) + (k))
    int found = 0, rc = 0; double best = -INFINITY; int64_t sfound = 0;
#define TRY(delta, pos_, which_, inmargin) do { \
        int64_t sc_ = SCUR + (delta); double s_ = (double)sc_ / 1e6; \
        if (llr) { double *l_ = llr + 2 * x + ((pos_) == x); if (s_ > *l_) *l_ = s_; } \
        else if (s_ > cur + 1e-6) { out[0] = size; out[1] = x; out[2] = (pos_); out[3] = (which_); *sout = s_; sfound = sc_; found = 1; } \
        else if (s_ > best && (inmargin)) best = s_; } while (0)
#define SWAP(i, j, k) (stage || (NL[j] > NL[i] && NL[k] > NL[j]))   /* informative chains change places */
    for (int size = 1; size <= (llr ? 1 : n) && !found && !ERR; size++) {
        for (int x = 0; x + size <= n && !found && !ERR; x++) {
            int alllow = 1; for (int m = x; m < x + size; m++) if (!low[m]) { alllow = 0; break; }
            /* a block passed over here leaves its sums behind, but then so is every block that would extend it */
            if (only_low && !alllow) continue;
            int turned = stage ? size < n : NL[x + size] > NL[x] && NL[x + size] - NL[x] < NL[n];   /* some informative chains turn and others do not */
            /* the block is V = [j,k), moved left to i = pos */
            {
                int j = x, k = x + size;
                T1[0] = 0; T3[j] = 0;
                for (int i = 0; i < j; i++) {
                    int64_t s = T1[i];
                    for (int a = 0; a < i; a++) s -= t_lu(a, i, j, k);
                    for (int u = i + 1; u < j; u++) s += t_lu(i, u, j, k);
                    T1[i + 1] = s;
                }
                for (int i = j - 1; i >= 0; i--) { int64_t s = T3[i + 1]; for (int r = k; r < n; r++) s += t_ur(i, r, j, k); T3[i] = s; }
                for (int i = 0; i < j && !found; i++) {
                    int plain = llr || only_low || j - i > size;    /* else the swap's other form stands for it, at this size and every larger one */
                    int64_t s;
                    s = 0; for (int u = i; u < j; u++) s += t_wu(k - 1, u, i, j);
                    Lij_t[AT(i, j)] += s;
                    s = 0; for (int a = 0; a < i; a++) s += t_lm(a, j, i, k);
                    for (int r = k; r < n; r++) s += t_mr(j, r, i, k);
                    Lik_t[AT(i, k)] += s;
                    int64_t old = rect(0, i, i, k) + rect(i, k, k, n) + rect(i, j, j, k);
                    if (plain) {
                        s = 0; for (int a = 0; a < i; a++) s += t_lv(a, k - 1, i, j);
                        for (int v = j; v < k - 1; v++) s -= t_vr(v, k - 1, i, j);
                        for (int r = k; r < n; r++) s += t_vr(k - 1, r, i, j);
                        Lij_s[AT(i, j)] += s;
                        s = 0; for (int v = j + 1; v < k; v++) s -= t_vu(v, j, i, k);
                        for (int u = i; u < j; u++) s += t_vu(j, u, i, k);
                        Lik_s[AT(i, k)] += s;
                        TRY(T1[i] + T3[i] + Lij_s[AT(i, j)] + Lik_s[AT(i, k)] - old + ends(i, j, k, j, k - 1, 0, i, j - 1, 0), i, 0, SWAP(i, j, k));
                        if (found) break;
                    }
                    TRY(T1[i] + T3[i] + Lij_t[AT(i, j)] + Lik_t[AT(i, k)] - old + ends(i, j, k, k - 1, j, 1, i, j - 1, 0), i, 1, turned);
                }
            }
            if (found) break;
            /* turned in place */
            {
                int i = x, k = x + size; int64_t s = 0;
                for (int a = 0; a < i; a++) s += t_lm(a, i, i, k);
                for (int r = k; r < n; r++) s += t_mr(i, r, i, k);
                Lik_t[AT(i, k)] += s;
                TRY(Lik_t[AT(i, k)] - rect(0, i, i, k) - rect(i, k, k, n) + ends(i, -1, k, k - 1, i, 1, 0, 0, 0), x, 1, turned);
            }
            /* the block is U = [i,j), moved right to pos = k - size */
            {
                int i = x, j = x + size; int64_t lv = 0, vr = 0;
                for (int k = j + 1; k <= n && !found; k++) {
                    int plain = llr || only_low || k - j >= size; int64_t s;
                    for (int a = 0; a < i; a++) lv += t_lv(a, k - 1, i, j);
                    for (int v = j; v < k - 1; v++) vr -= t_vr(v, k - 1, i, j);
                    for (int r = k; r < n; r++) vr += t_vr(k - 1, r, i, j);
                    s = 0; for (int v = j; v < k; v++) s += t_vw(v, i, j, k);
                    Rjk_t[AT(j, k)] += s;
                    s = 0; for (int a = 0; a < i; a++) s += t_lm(a, j - 1, i, k);
                    for (int r = k; r < n; r++) s += t_mr(j - 1, r, i, k);
                    Rik_t[AT(i, k)] += s;
                    int64_t old = rect(0, i, i, k) + rect(i, k, k, n) + rect(i, j, j, k);
                    if (plain) {
                        s = 0; for (int u = i + 1; u < j; u++) s -= t_lu(i, u, j, k);
                        for (int a = 0; a < i; a++) s += t_lu(a, i, j, k);
                        for (int r = k; r < n; r++) s += t_ur(i, r, j, k);
                        Rjk_s[AT(j, k)] += s;
                        s = 0; for (int u = i; u < j - 1; u++) s -= t_vu(j - 1, u, i, k);
                        for (int v = j; v < k; v++) s += t_vu(v, j - 1, i, k);
                        Rik_s[AT(i, k)] += s;
                        TRY(Rjk_s[AT(j, k)] + Rik_s[AT(i, k)] + lv + vr - old + ends(i, j, k, j, k - 1, 0, i, j - 1, 0), k - size, 0, SWAP(i, j, k));
                        if (found) break;
                    }
                    TRY(Rjk_t[AT(j, k)] + Rik_t[AT(i, k)] + lv + vr - old + ends(i, j, k, j, k - 1, 0, j - 1, i, 1), k - size, 1, turned);
                }
            }
        }
    }
    if (ERR) rc = -1;
    else if (found) {
        int size = out[0], x = out[1], p = out[2], f = out[3], m, *pos = np_, *turn = np_ + n + 1;
        if (p <= x) { m = put(pos, turn, 0, 0, p, 0); m = put(pos, turn, m, x, x + size, f); m = put(pos, turn, m, p, x, 0); put(pos, turn, m, x + size, n, 0); }
        else { m = put(pos, turn, 0, 0, x, 0); m = put(pos, turn, m, x + size, p + size, 0); m = put(pos, turn, m, x, x + size, f); put(pos, turn, m, p + size, n, 0); }
        rc = verify(pos, turn, sfound, stage); if (!rc) rc = 1;
    } else *sout = best;
    free(mem); free(np_); free_order();
    return rc;
#undef TRY
#undef SWAP
#undef AT
}

int ok_scan(int n, const int *ch, const int *ori, int stage, int only_low, const uint8_t *low, double cur, int *out, double *sout) {
    return scan(n, ch, ori, stage, only_low, low, cur, out, sout, NULL);
}

/* each chain's best alternatives: llr[2x] with it moved anywhere else, either way round (-inf if there is nowhere), llr[2x + 1] turned in place */
int ok_llr(int n, const int *ch, const int *ori, int stage, double *llr) {
    uint8_t *low = calloc(n + 1, 1); int out[4]; double s;
    if (!low) return -2;
    for (int x = 0; x < 2 * n; x++) llr[x] = -INFINITY;
    int r = scan(n, ch, ori, stage, 0, low, INFINITY, out, &s, llr);
    free(low); return r;
}

/* the last chain of the order put at every place, as it is and then turned: the first best as out[0] = place, out[1] = turned, *sout its score */
int ok_insert(int n, const int *ch, const int *ori, int stage, int *out, double *sout) {
    if (set_order(n, ch, ori, stage)) return -2;
    int j = n - 1; int64_t lu = 0, best = INT64_MIN;                /* the last chain is V = [j,n); no R */
    for (int i = 0; i <= j && !ERR; i++) {
        int64_t sc[2], lv = 0, vu = 0, lt = 0, tu = 0;
        for (int a = 0; a < i; a++) { lv += t_lv(a, j, i, j); lt += t_lm(a, j, i, n); }
        for (int u = i; u < j; u++) { vu += t_vu(j, u, i, n); tu += t_wu(j, u, i, j); }
        if (i < j) {
            int64_t old = rect(0, i, i, n) + rect(i, j, j, n);
            sc[0] = SCUR + lu + lv + vu - old + ends(i, j, n, j, j, 0, i, j - 1, 0);
            sc[1] = SCUR + lu + lt + tu - old + ends(i, j, n, j, j, 1, i, j - 1, 0);
            for (int a = 0; a < i; a++) lu -= t_lu(a, i, j, n);      /* position i leaves U for L */
            for (int u = i + 1; u < j; u++) lu += t_lu(i, u, j, n);
        } else { sc[0] = SCUR; sc[1] = SCUR + lt - rect(0, j, j, n) + ends(j, -1, n, j, j, 1, 0, 0, 0); }
        for (int f = 0; f < 2; f++) if (sc[f] > best) { best = sc[f]; out[0] = i; out[1] = f; }
    }
    *sout = (double)best / 1e6;
    int rc = 0;
    if (ERR) rc = -1;
    else {
        int *pos = malloc(2 * (int64_t)n * sizeof *pos);
        if (!pos) rc = -2;
        else {
            int m = put(pos, pos + n, 0, 0, out[0], 0); m = put(pos, pos + n, m, j, n, out[1]); put(pos, pos + n, m, out[0], j, 0);
            rc = verify(pos, pos + n, best, stage); free(pos);
        }
    }
    free_order();
    return rc;
}

/* The double in-place reversal (escape after convergence): order[:i] + rev(order[i:j]) + rev(order[j:k]) + order[k:] for
 * bounds b[0..nb-1] (increasing, 0 to n), i < j < k taken from b in loop order. Returns 1 and the first that scores above
 * cur + 1e-6 (out[0..2] = i, j, k; *sout its score), 0 if none, < 0 on error. */
int ok_dbl(int n, const int *ch, const int *ori, int stage, int nb, const int *b, double cur, int *out, double *sout) {
    if (nb < 3) return 0;
    if (set_order(n, ch, ori, stage)) return -2;
    int64_t w = n + 1; int found = 0, rc = 0, ip = 0; int64_t sfound = 0;
    uint8_t *isb = calloc(w, 1);
    /* by [j,k): V turned in place against R, against L (so far [0,ip)), U and V against each other (this i); by j (this i): U against L; by (j,k): U against R */
    int64_t *mem = calloc(4 * w * w + w, sizeof *mem), *VR = mem, *VL = mem + w * w, *UV = mem + 2 * w * w, *UR = mem + 3 * w * w, *UL = mem + 4 * w * w;
    int *np_ = malloc(2 * w * sizeof *np_);
    if (!mem || !np_ || !isb) { free(mem); free(np_); free(isb); free_order(); return -2; }
    for (int q = 0; q < nb; q++) isb[b[q]] = 1;
    for (int q = 0; q < nb && !ERR; q++) for (int c = q + 1; c < nb; c++) {
        int j = b[q], k = b[c]; int64_t s = 0;
        for (int v = j; v < k; v++) for (int r = k; r < n; r++) s += t_mr(v, r, j, k);
        VR[j * w + k] = s;
    }
    for (int ai = 0; ai + 2 < nb && !found && !ERR; ai++) {
        int i = b[ai];
        for (int q = ai + 1; q < nb; q++) for (int c = q + 1; c < nb; c++) {   /* L grows to [0,i) */
            int j = b[q], k = b[c]; int64_t s = 0;
            for (int a = ip; a < i; a++) for (int v = j; v < k; v++) s += t_lm(a, v, j, k);
            VL[j * w + k] += s;
        }
        ip = i;
        for (int q = ai + 1; q + 1 < nb; q++) {                                  /* U turned against L, and against R from each k on */
            int j = b[q]; int64_t s = 0;
            for (int a = 0; a < i; a++) for (int u = i; u < j; u++) s += t_lm(a, u, i, j);
            UL[j] = s; s = 0;
            for (int r = n - 1; r > j; r--) { for (int u = i; u < j; u++) s += t_mr(u, r, i, j); UR[j * w + r] = s; }
            UR[j * w + n] = 0;
        }
        for (int c = ai + 2; c < nb; c++) {                                      /* U against V, for each k, as j grows */
            int k = b[c]; int64_t s = 0;
#define UVT(u, v) F(u, 1, v, 1, PP[k] - PP[(v) + 1] + PP[u] + GAP - PP[i])
            for (int j = i + 1; j < k; j++) {                                    /* position j - 1 leaves V for U */
                for (int u = i; u < j - 1; u++) s -= UVT(u, j - 1);
                for (int v = j; v < k; v++) s += UVT(j - 1, v);
                if (isb[j]) UV[j * w + k] = s;
            }
#undef UVT
        }
        if (ERR) break;
        for (int bi = ai + 1; bi + 1 < nb && !found; bi++)
            for (int ci = bi + 1; ci < nb && !found; ci++) {
                int j = b[bi], k = b[ci];
                int64_t sc = SCUR + UL[j] + UR[j * w + k] + VL[j * w + k] + VR[j * w + k] + UV[j * w + k]
                             - rect(0, i, i, k) - rect(i, k, k, n) - rect(i, j, j, k) + ends(i, j, k, j - 1, i, 1, k - 1, j, 1);
                double s = (double)sc / 1e6;
                if (s > cur + 1e-6) { out[0] = i; out[1] = j; out[2] = k; *sout = s; sfound = sc; found = 1; }
            }
    }
    if (ERR) rc = -1;
    else if (found) {
        int m = put(np_, np_ + w, 0, 0, out[0], 0); m = put(np_, np_ + w, m, out[0], out[1], 1);
        m = put(np_, np_ + w, m, out[1], out[2], 1); put(np_, np_ + w, m, out[2], n, 0);
        rc = verify(np_, np_ + w, sfound, stage); if (!rc) rc = 1;
    }
    free(mem); free(np_); free(isb); free_order();
    return rc;
}

/* lookups, tables filled (pair_row calls), tables held, bytes they take, times emptied at the bound */
void ok_stats(uint64_t *o) { o[0] = NLOOK; o[1] = NFILL; o[2] = NTAB; o[3] = NTAB * KN * sizeof(int64_t); o[4] = NEMPTY; }

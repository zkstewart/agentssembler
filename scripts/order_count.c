/* This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
 * If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/. */
/* The search of order_count.py. A scaffold is a list of rigid units, each either way round. Every pair of unit sides (2u: left end as
 * read forwards, 2u+1: right end) has a table of scores against the separation of those two sides, filled by order_count.py. The score
 * of an order is the sum over all unit pairs, plus TB[side] for the two sides that face out of the scaffold (telomeres).
 *
 * One scan tries every way to cut the order at i < j < k into L A B R and put A and B back: A turned in place, and (both turned in
 * place), (B A), (turned B, A), (B, turned A). That is every block move and every reversal, with the double reversal. Each candidate
 * costs about 3 n table reads, not n^2 / 2, because the sums over block pairs are carried from one cut to the next. */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define ABI 1
#define OFF 65536
#define OFFBITS 16
#define NBBITS 4
#define NB 16                       /* knots per doubling of sep + OFF, plus 2 so that three points always lie in one doubling */
#define ROW (NB + 2)
static int KN; static const float *T; static const int64_t *LEN; static const double *TB; static int64_t GAP; static double INV[40];
int oc_abi(void) { return ABI; }
void oc_setup(int kn, const float *tab, const int64_t *len, const double *tb, int64_t gap) { KN = kn; T = tab; LEN = len; TB = tb; GAP = gap;
    for (int o = 0; o < 40; o++) INV[o] = 1.0 / (double)((uint64_t)1 << (OFFBITS + o - NBBITS)); }
static inline const float *row(int p, int q) { return p < q ? T + ((int64_t)q * (q - 1) / 2 + p) * KN : T + ((int64_t)p * (p - 1) / 2 + q) * KN; }
static inline double at(const float *t, int64_t sep) {   /* the score at sep, by the parabola through the three knots from the one below it */
    if (sep < 0) sep = 0;
    uint64_t x = (uint64_t)sep + OFF; int o = 63 - __builtin_clzll(x) - OFFBITS;
    if ((o + 1) * ROW > KN) return t[KN - 1];
    uint64_t m = x - ((uint64_t)OFF << o); int s = OFFBITS + o - NBBITS; int k = (int)(m >> s);   /* knot, and how far past it */
    double r = (double)(int64_t)(m & (((uint64_t)1 << s) - 1)) * INV[o]; t += o * ROW + k;
    return t[0] + r * (t[1] - t[0]) + 0.5 * r * (r - 1) * (t[2] - 2 * t[1] + t[0]);
}
static inline double f(int p, int q, int64_t sep) { return at(row(p, q), sep); }   /* sides p and q face each other, sep bp apart */
typedef struct { double gain; int type, i, j, k; } cand;
/* state of one scan */
static int n; static int *ls, *rs; static int64_t *P, *ln; static double *F0;      /* F0: (n+1)^2 prefix sums of the present pair scores */
#define R0(a0, a1, b0, b1) (F0[(a1) * (n + 1) + (b1)] - F0[(a0) * (n + 1) + (b1)] - F0[(a1) * (n + 1) + (b0)] + F0[(a0) * (n + 1) + (b0)])
static int set(int n_, const int *u, const int *o) {
    n = n_; free(ls); free(rs); free(P); free(ln); free(F0);
    ls = malloc((n + 1) * sizeof(int)); rs = malloc((n + 1) * sizeof(int)); P = malloc((n + 1) * 8); ln = malloc((n + 1) * 8);
    F0 = calloc((size_t)(n + 1) * (n + 1), 8);
    if (!ls || !rs || !P || !ln || !F0) return -1;
    int64_t p = 0;
    for (int m = 0; m < n; m++) { ls[m] = 2 * u[m] + (o[m] ? 1 : 0); rs[m] = 2 * u[m] + (o[m] ? 0 : 1); P[m] = p; ln[m] = LEN[u[m]]; p += ln[m] + GAP; }
    P[n] = p;
    for (int a = 0; a < n; a++) { double s = 0;
        for (int b = 0; b < n; b++) { if (b > a) s += f(rs[a], ls[b], P[b] - P[a] - ln[a]); F0[(a + 1) * (n + 1) + b + 1] = F0[a * (n + 1) + b + 1] + s; } }
    return 0;
}
double oc_total(int n_, const int *u, const int *o) {
    double s = 0; int64_t pa = 0;
    for (int a = 0; a < n_; a++) {
        int64_t pb = pa + LEN[u[a]] + GAP; int ra = 2 * u[a] + (o[a] ? 0 : 1);
        for (int b = a + 1; b < n_; b++) { s += f(ra, 2 * u[b] + (o[b] ? 1 : 0), pb - pa - LEN[u[a]]); pb += LEN[u[b]] + GAP; }
        pa += LEN[u[a]] + GAP;
    }
    if (n_) s += TB[2 * u[0] + (o[0] ? 1 : 0)] + TB[2 * u[n_ - 1] + (o[n_ - 1] ? 0 : 1)];
    return s;
}
/* Unit v, not in the order, put before place p (0 to n). own[2 p + t]: its own score there, turned if t. shift[p]: what the units on either
 * side of p gain or lose among themselves by standing its length and a gap further apart. */
void oc_place(int n_, const int *u, const int *o, int v, double *own, double *shift) {
    int64_t w = LEN[v] + GAP, pv = 0;
    for (int p = 0; p <= n_; p++) {
        double s[2] = {0, 0}, d = 0; int64_t pa = 0;
        for (int a = 0; a < p; a++) {
            int ra = 2 * u[a] + (o[a] ? 0 : 1); int64_t ea = pa + LEN[u[a]], pb = pv;
            for (int t = 0; t < 2; t++) s[t] += f(ra, 2 * v + t, pv - ea);
            for (int b = p; b < n_; b++) { int lb = 2 * u[b] + (o[b] ? 1 : 0); d += f(ra, lb, pb - ea + w) - f(ra, lb, pb - ea); pb += LEN[u[b]] + GAP; }
            pa = ea + GAP;
        }
        int64_t pb = pv;
        for (int b = p; b < n_; b++) { for (int t = 0; t < 2; t++) s[t] += f(2 * v + 1 - t, 2 * u[b] + (o[b] ? 1 : 0), pb - pv + GAP); pb += LEN[u[b]] + GAP; }
        own[2 * p] = s[0]; own[2 * p + 1] = s[1]; shift[p] = d;
        if (p < n_) pv += LEN[u[p]] + GAP;
    }
}
/* types: 0 A turned in place (k unused: j); 1 both turned in place; 2 B A; 3 turned B, A; 4 B, turned A */
static void apply(int *u, int *o, const cand *c) {
    int w = c->k - c->i, *tu = malloc(w * sizeof(int)), *to = malloc(w * sizeof(int)), m = 0;
    #define PUT(a, b, turn) for (int x_ = 0; x_ < (b) - (a); x_++) { int y_ = (turn) ? (b) - 1 - x_ : (a) + x_; tu[m] = u[y_]; to[m++] = (turn) ? !o[y_] : o[y_]; }
    int i = c->i, j = c->j, k = c->k;
    switch (c->type) {
        case 0: PUT(i, j, 1) PUT(j, k, 0) break;
        case 1: PUT(i, j, 1) PUT(j, k, 1) break;
        case 2: PUT(j, k, 0) PUT(i, j, 0) break;
        case 3: PUT(j, k, 1) PUT(i, j, 0) break;
        case 4: PUT(j, k, 0) PUT(i, j, 1) break;
    }
    memcpy(u + i, tu, w * sizeof(int)); memcpy(o + i, to, w * sizeof(int)); free(tu); free(to);
}
void oc_apply(int *u, int *o, int type, int i, int j, int k) { cand c = {0, type, i, j, k}; apply(u, o, &c); }
/* best[i]: the best candidate whose first cut is i. With jl (n + 1 places): the least loss of any candidate that breaks the junction
 * before place m, and jc, that candidate; ul (2 n places): the least loss with the unit at m turned in place, and moved elsewhere.
 * alt/nalt: up to capalt candidates that lose less than thr.
 * km < n: only candidates whose B is at most km units, and not those that turn A (but A alone turned in place, always). */
static int scan(int km, cand *best, double *jl, cand *jc, double *ul, double thr, cand *alt, int capalt, int *nalt) {
    int full = km >= n;
    #define KTOP(j) ((j) + km < n ? (j) + km : n)           /* the last k for this j */
    #define JLOW(i, k) ((i) + 1 > (k) - km ? (i) + 1 : (k) - km)   /* the first j for this k */
    int W = n + 2; size_t N = (size_t)W * W; int rc = -1; enum { NX = 14 };
    double *X[NX] = {0}; for (int m = 0; m < NX; m++) if (!(X[m] = calloc(N, 8))) goto out;
    /* carried from i + 1 to i, by j and k */
    double *T1 = X[0], *T2 = X[1], *T3 = X[2], *T5 = X[3], *T14 = X[4];
    /* for this i: by j and k, or by k and x */
    double *LB = X[5], *BR = X[6], *BA = X[7], *SL = X[8], *SR = X[9], *T12 = X[10], *T13 = X[11], *AR = X[12], *LA = X[13];
    #define AT(X, a, b) X[(size_t)(a) * W + (b)]
    if (jl) for (int m = 0; m <= n; m++) jl[m] = INFINITY;
    if (ul) for (int m = 0; m < 2 * n; m++) ul[m] = INFINITY;
    if (nalt) *nalt = 0;
    double tl0 = n ? TB[ls[0]] : 0, tr0 = n ? TB[rs[n - 1]] : 0;
    /* In every sum the pair of units is the outer loop and the cuts are the inner ones: a table is then read many times in a row, and
     * stays in the processor's cache. This is most of the speed on large groups. */
    if (full) for (int b = 1; b < n; b++) for (int r = b + 1; r < n; r++) { const float *t = row(ls[b], ls[r]); int64_t q = P[r] - ln[b] + P[b + 1];  /* B turned in place against R */
        for (int j = 1; j <= b; j++) for (int k = b + 1; k <= r; k++) AT(T14, j, k) += at(t, q - P[j] - P[k]); }
    for (int i = n - 1; i >= 0; i--) {
        cand B = {-INFINITY, 0, i, i + 1, i + 1};
        for (int m = 5; m < NX; m++) memset(X[m], 0, N * 8);
        /* A = i..j turned in place against L and R (by j; by j and r, then summed over r >= k) */
        for (int a = i; a < n; a++) {
            for (int l = 0; l < i; l++) { const float *t = row(rs[l], rs[a]); int64_t q = P[i] - P[a + 1] - P[l] - ln[l];
                for (int j = a + 1; j <= n; j++) LA[j] += at(t, q + P[j]);
                for (int k = a + 1, e = KTOP(a); k <= e; k++) AT(SL, k, a) += at(t, q + P[k]); }
            for (int r = a + 1; r < n; r++) { const float *t = row(ls[a], ls[r]); int64_t q = P[r] - P[i] + P[a + 1] - ln[a];
                for (int j = a + 1; j <= r; j++) { double v = at(t, q - P[j]); AT(AR, j, r) += v; AT(SR, j, a) += v; } }   /* AT(SR, k, a), k = j */
        }
        for (int j = i + 1; j <= n; j++) for (int r = n - 1; r >= j; r--) AT(AR, j, r) += AT(AR, j, r + 1);
        for (int k = i + 1; k <= n; k++) for (int x = i + 1; x < k; x++) { AT(SL, k, x) += AT(SL, k, x - 1); AT(SR, k, x) += AT(SR, k, x - 1); }
        /* B moved left past A */
        for (int b = i + 1; b < n; b++) {
            for (int l = 0; l < i; l++) { const float *t = row(rs[l], ls[b]); int64_t q = P[b] + P[i] - P[l] - ln[l]; for (int j = JLOW(i, b + 1); j <= b; j++) AT(LB, j, b + 1) += at(t, q - P[j]); }
            for (int r = b + 1; r < n; r++) { const float *t = row(rs[b], ls[r]); int64_t q = P[r] - P[b] - P[i] - ln[b];
                for (int j = JLOW(i, b + 1); j <= b; j++) { double v = at(t, q + P[j]); AT(BR, j, b + 1) += v; AT(BR, j, r + 1) -= v; } }
            for (int a = i; a < b; a++) { const float *t = row(ls[b], ls[a]); int64_t q = P[a] - P[i] + P[b + 1] - ln[b]; for (int j = JLOW(a, b + 1); j <= b; j++) AT(BA, j, b + 1) += at(t, q - P[j]); }
        }
        for (int j = i + 1; j < n; j++) for (int k = j + 2; k <= n; k++) { AT(LB, j, k) += AT(LB, j, k - 1); AT(BR, j, k) += AT(BR, j, k - 1); AT(BA, j, k) += AT(BA, j, k - 1); }
        /* A against B, both turned in place, and B first: by k and j */
        for (int a = i; a < n; a++) for (int b = a + 1; b < n; b++) {
            const float *t = row(ls[a], rs[b]), *t2 = row(rs[b], ls[a]); int64_t q = P[a + 1] - ln[a] - P[b + 1] - P[i], q2 = P[a] - P[b] - P[i] - ln[b];
            if (!full) { for (int k = b + 1, e = KTOP(b); k <= e; k++) { double w = at(t2, q2 + P[k]); AT(T13, k, a + 1) += w; AT(T13, k, b + 1) -= w; } continue; }
            for (int k = b + 1; k <= n; k++) { double v = at(t, q + P[k]), w = at(t2, q2 + P[k]); AT(T12, k, a + 1) += v; AT(T12, k, b + 1) -= v; AT(T13, k, a + 1) += w; AT(T13, k, b + 1) -= w; }
        }
        for (int k = i + 1; k <= n; k++) for (int j = i + 2; j < k; j++) { AT(T12, k, j) += AT(T12, k, j - 1); AT(T13, k, j) += AT(T13, k, j - 1); }
        /* carried: unit i joins A and leaves L */
        for (int l = 0; l < i; l++) { const float *t = row(rs[l], ls[i]); int64_t q = P[i] - P[l] - ln[l]; for (int j = i + 1; j < n; j++) for (int k = j + 1, e = KTOP(j); k <= e; k++) AT(T1, j, k) += at(t, q + P[k] - P[j]); }
        for (int a = i + 1; a < n; a++) { const float *t = row(rs[i], ls[a]); int64_t q = P[a] - P[i] - ln[i];
            for (int j = a + 1; j < n; j++) for (int k = j + 1, e = KTOP(j); k <= e; k++) AT(T1, j, k) -= at(t, q + P[k] - P[j]);
            for (int j = i + 1; j < a; j++) for (int k = j + 1, e = KTOP(j) < a ? KTOP(j) : a; k <= e; k++) AT(T3, j, k) += at(t, q - P[k] + P[j]); }
        /* (the pair i, a with a >= k also counts for k = a when j = a: no block B there, so nothing is lost by j < a) */
        if (full) for (int x = i + 1; x < n; x++) {
            const float *t = row(rs[i], rs[x]), *t2 = row(rs[x], rs[i]); int64_t q = -P[x + 1] - P[i] - ln[i], q2 = -P[i + 1] - P[x] - ln[x];
            for (int j = i + 1; j <= x; j++) for (int k = x + 1; k <= n; k++) { if (j > i + 1) AT(T2, j, k) -= at(t, q + P[j] + P[k]); AT(T5, j, k) += at(t2, q2 + P[k] + P[j]); }
            int j = i + 1;
            for (int l = 0; l < i; l++) { const float *t3 = row(rs[l], rs[x]); int64_t q3 = P[j] - P[x + 1] - P[l] - ln[l]; for (int k = x + 1; k <= n; k++) AT(T2, j, k) += at(t3, q3 + P[k]); }
        }
        #define TRY(g_, ty, i_, j_, k_, b1, b2, b3) do { double gn = (g_); cand c_ = {gn, ty, i_, j_, k_}; if (gn > B.gain) B = c_; \
            if (jl) { if (b1 > 0 && -gn < jl[b1]) { jl[b1] = -gn; jc[b1] = c_; } if (b2 < n && -gn < jl[b2]) { jl[b2] = -gn; jc[b2] = c_; } if (b3 < n && -gn < jl[b3]) { jl[b3] = -gn; jc[b3] = c_; } } \
            if (alt && -gn < thr && *nalt < capalt) alt[(*nalt)++] = c_; } while (0)
        for (int j = i + 1; j <= n; j++) {
            if (i == 0 && j == n) break;                                              /* the same scaffold, read the other way */
            double la = LA[j], g = la + AT(AR, j, j) - R0(0, i, i, j) - R0(i, j, j, n);
            if (i == 0) g += TB[rs[j - 1]] - tl0;
            if (j == n) g += TB[ls[i]] - tr0;
            if (ul && j == i + 1 && -g < ul[2 * i]) ul[2 * i] = -g;
            TRY(g, 0, i, j, j, i, j, n);
            for (int k = j + 1, e = KTOP(j); k <= e; k++) {
                double o0 = R0(0, i, i, k) + R0(i, j, j, k) + R0(i, k, k, n);
                double t1 = AT(T1, j, k), t2 = AT(T2, j, k), t3 = AT(T3, j, k), lbf = AT(LB, j, k), br = AT(BR, j, k);
                double laf = AT(SL, k, j - 1), lbF = AT(SL, k, k - 1) - laf, arf = AT(SR, k, j - 1), brf = AT(SR, k, k - 1) - arf;
                double g1 = !full ? 0 : la + t2 + AT(AR, j, k) + AT(T14, j, k) + AT(T12, k, j) - o0, g2 = t1 + lbf + t3 + br + AT(T13, k, j) - o0;
                double g3 = t1 + lbF + t3 + brf + AT(BA, j, k) - o0, g4 = !full ? 0 : laf + lbf + arf + br + AT(T5, j, k) - o0;
                if (i == 0) { g1 += TB[rs[j - 1]] - tl0; g2 += TB[ls[j]] - tl0; g3 += TB[rs[k - 1]] - tl0; g4 += TB[ls[j]] - tl0; }
                if (k == n) { g1 += TB[ls[j]] - tr0; g2 += TB[rs[j - 1]] - tr0; g3 += TB[rs[j - 1]] - tr0; g4 += TB[ls[i]] - tr0; }
                TRY(g2, 2, i, j, k, i, j, k); TRY(g3, 3, i, j, k, i, j, k);
                if (!full) continue;
                TRY(g1, 1, i, j, k, i, j, k); TRY(g4, 4, i, j, k, i, j, k);
                if (ul) {
                    int whole = i == 0 && k == n;      /* then (turned B, A) is the same scaffold as (turned A, B): a turn, not a move */
                    if (k == j + 1) { double v = -(whole || g2 > g3 ? g2 : g3); if (v < ul[2 * j + 1]) ul[2 * j + 1] = v; }
                    if (j == i + 1) { double v = -(whole || g2 > g4 ? g2 : g4); if (v < ul[2 * i + 1]) ul[2 * i + 1] = v; }
                }
            }
        }
        if (best) best[i] = B;
    }
    rc = 0;
out: for (int m = 0; m < NX; m++) free(X[m]);
    return rc;
}
static int cmp(const void *a, const void *b) {
    const cand *x = a, *y = b; if (x->gain != y->gain) return x->gain < y->gain ? 1 : -1; return x->i - y->i; }
/* Climb. Each scan makes its best moves that do not overlap, each checked against a full sum. Above SMALL units, scans with B of at most
 * KM units, of the order and of its mirror image, come first: they find nearly every move at a fraction of the cost. The climb ends when a
 * full scan finds no move, or after maxscan scans. Returns the number of scans (negative: no memory, or a move whose gain is not what
 * the scan said, which would be a bug); *done: whether the last full scan found none. */
#define SMALL 40
#define KM 4
static int step(int n_, int *u, int *o, double *cur, int km, cand *best, char *used) {
    if (set(n_, u, o) || scan(km, best, NULL, NULL, NULL, 0, NULL, 0, NULL)) return -1;
    qsort(best, n_, sizeof(cand), cmp); memset(used, 0, n_ + 1); int done = 0;
    int *u2 = malloc(n_ * sizeof(int)), *o2 = malloc(n_ * sizeof(int)); if (!u2 || !o2) { free(u2); free(o2); return -1; }
    for (int m = 0; m < n_ && best[m].gain > 1e-2; m++) {
        int clash = 0; for (int x = best[m].i; x < best[m].k; x++) clash |= used[x];
        if (clash) continue;
        memcpy(u2, u, n_ * sizeof(int)); memcpy(o2, o, n_ * sizeof(int)); apply(u2, o2, &best[m]);
        double t = oc_total(n_, u2, o2);
        if (!done && fabs(t - *cur - best[m].gain) > 1e-2 + 1e-6 * (fabs(t) + fabs(*cur))) { done = -3; break; }
        if (t > *cur + 1e-2) { memcpy(u, u2, n_ * sizeof(int)); memcpy(o, o2, n_ * sizeof(int)); *cur = t; done++; for (int x = best[m].i; x < best[m].k; x++) used[x] = 1; }
    }
    free(u2); free(o2); return done;
}
static void mirror(int n_, int *u, int *o) {
    for (int a = 0, b = n_ - 1; a <= b; a++, b--) { int t = u[a], s = o[a]; u[a] = u[b]; o[a] = !o[b]; u[b] = t; o[b] = !s; } }
int oc_climb(int n_, int *u, int *o, double *cur, int maxscan, int *done) {
    cand *best = malloc((n_ + 1) * sizeof(cand)); char *used = malloc(n_ + 1); int s = 0, rc = -1, quiet = 0;
    *done = 0; *cur = oc_total(n_, u, o);
    if (n_ < 2) { *done = 1; rc = 0; goto out; }
    if (!best || !used) goto out;
    while (s < maxscan) {
        int small = n_ > SMALL && quiet < 2, m = step(n_, u, o, cur, small ? KM : n_, best, used);
        if (m < 0) { rc = m; goto out; }
        s++;
        if (small) { mirror(n_, u, o); quiet = m ? 0 : quiet + 1; }
        else if (m) quiet = 0;
        else { *done = 1; break; }
    }
    rc = s;
out: free(best); free(used); return rc;
}
/* How settled an order is: see scan() */
int oc_losses(int n_, const int *u, const int *o, double *jl, double *jg, int *jt, double *ul, double thr, int capalt, double *ag, int *at) {
    cand *jc = calloc(n_ + 1, sizeof(cand)), *alt = malloc((capalt + 1) * sizeof(cand)); int m = 0;
    if (!jc || !alt || set(n_, u, o) || scan(n_, NULL, jl, jc, ul, thr, alt, capalt, &m)) { free(jc); free(alt); return -1; }
    for (int x = 0; x <= n_; x++) { jg[x] = jc[x].gain; jt[4 * x] = jc[x].type; jt[4 * x + 1] = jc[x].i; jt[4 * x + 2] = jc[x].j; jt[4 * x + 3] = jc[x].k; }
    for (int x = 0; x < m; x++) { ag[x] = alt[x].gain; at[4 * x] = alt[x].type; at[4 * x + 1] = alt[x].i; at[4 * x + 2] = alt[x].j; at[4 * x + 3] = alt[x].k; }
    free(jc); free(alt); return m;
}
/* r[m]: the score between the w units before place m and the w after it, over what it would be 20 Mb further apart, plus any bonus lost there */
void oc_rough(int n_, const int *u, const int *o, int w, double *r) {
    int64_t *q = malloc((n_ + 1) * 8), p = 0; if (!q) return;
    for (int a = 0; a < n_; a++) { q[a] = p; p += LEN[u[a]] + GAP; }
    for (int m = 1; m < n_; m++) { r[m] = 0;
        for (int a = m - w < 0 ? 0 : m - w; a < m; a++) for (int b = m; b < n_ && b < m + w; b++) {
            const float *t = row(2 * u[a] + (o[a] ? 0 : 1), 2 * u[b] + (o[b] ? 1 : 0)); int64_t d = q[b] - q[a] - LEN[u[a]]; r[m] += at(t, d) - at(t, d + 20000000); } }
    free(q);
}
/* Tables for a coarser problem: the order cut into m rigid lumps, lump x being places cut[x] to cut[x + 1] as they now stand. Each lump side
 * pair gets the sum over the unit pairs the two lumps hold, at every knot of the lumps' own separation, so that the same scan can be run on
 * the lumps. TT: rows as in T; LL: lumps' lengths; BB: their outward bonuses. */
int oc_lump(int n_, const int *u, const int *o, int m, const int *cut, float *TT, int64_t *LL, double *BB) {
    int64_t *q = malloc((n_ + 1) * 8); double *w = malloc(KN * sizeof(double)); int64_t *kn = malloc(KN * 8); if (!q || !w || !kn) { free(q); free(w); free(kn); return -1; }
    for (int x = 0; x < KN; x++) { int oc = x / ROW; kn[x] = ((((int64_t)NB + x % ROW) << (OFFBITS + oc - NBBITS))) - OFF; }
    for (int x = 0; x < m; x++) { int64_t p = 0; for (int a = cut[x]; a < cut[x + 1]; a++) { q[a] = p; p += LEN[u[a]] + GAP; } LL[x] = p - GAP;
        BB[2 * x] = TB[2 * u[cut[x]] + (o[cut[x]] ? 1 : 0)]; BB[2 * x + 1] = TB[2 * u[cut[x + 1] - 1] + (o[cut[x + 1] - 1] ? 0 : 1)]; }
    for (int y = 1; y < m; y++) for (int x = 0; x < y; x++) for (int sy = 0; sy < 2; sy++) for (int sx = 0; sx < 2; sx++) {
        int py = 2 * y + sy, px = 2 * x + sx; float *t = TT + ((int64_t)py * (py - 1) / 2 + px) * KN; memset(w, 0, KN * sizeof(double));
        for (int a = cut[x]; a < cut[x + 1]; a++) for (int b = cut[y]; b < cut[y + 1]; b++) {
            const float *r = row(2 * u[a] + (o[a] ? !sx : sx), 2 * u[b] + (o[b] ? !sy : sy));
            int64_t d = (sx ? LL[x] - q[a] - LEN[u[a]] : q[a]) + (sy ? LL[y] - q[b] - LEN[u[b]] : q[b]);
            if (d) for (int k = 0; k < KN; k++) w[k] += at(r, kn[k] + d); else for (int k = 0; k < KN; k++) w[k] += r[k];
        }
        for (int k = 0; k < KN; k++) t[k] = (float)w[k];
    }
    free(q); free(w); free(kn); return 0;
}
/* unit v put at its best place in an order of n_ units: place and orientation; returns the new score */
double oc_insert(int n_, const int *u, const int *o, int v, int *place, int *turn) {
    if (set(n_, u, o)) { *place = -1; return 0; }
    int64_t w = LEN[v] + GAP; double base = F0[n * (n + 1) + n], bs = -INFINITY, sh = 0, old = 0;
    for (int p = 0; p <= n; p++) {
        /* sh: pairs either side of place p, pushed w apart */
        if (p) { int m = p - 1;
            for (int l = 0; l < m; l++) { int64_t s = P[m] - P[l] - ln[l]; sh -= f(rs[l], ls[m], s + w); }
            for (int r = p; r < n; r++) { int64_t s = P[r] - P[m] - ln[m]; sh += f(rs[m], ls[r], s + w); }
            old = R0(0, p, p, n); }
        for (int t = 0; t < 2; t++) {
            int L = 2 * v + t, R = 2 * v + 1 - t; double s = base + sh - old;
            for (int l = 0; l < p; l++) s += f(rs[l], L, P[p] - P[l] - ln[l]);
            for (int r = p; r < n; r++) s += f(R, ls[r], P[r] - P[p] + GAP);
            s += TB[p ? ls[0] : L] + TB[p < n ? rs[n - 1] : R];
            if (s > bs + 1e-9) { bs = s; *place = p; *turn = t; }
        }
    }
    return bs;
}

#!/usr/bin/env python3
# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
"""Build and load order_kernel.c, the C scoring kernel of hic_order.py: the same orders, logs and scores, several times faster on large
groups. Stage 09 builds it once per work directory (12_shared/by_chrom/order_kernel.TAG.so; TAG is a hash of the source and compiler
flags, so a changed source is rebuilt, never reused). Without a C compiler, hic_order.py scores in Python with identical results.

Usage: order_kernel.py DIR   (build into DIR if absent; prints the library's path; exit 1 if it cannot be built)
"""
import ctypes, hashlib, os, shutil, subprocess, sys, tempfile
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "order_kernel.c")
# -ffp-contract=off: no fused multiply-add, so every double operation rounds as Python's does; -fno-fast-math: no reassociation
FLAGS = ["-O2", "-ffp-contract=off", "-fno-fast-math", "-shared", "-fPIC"]
ABI = 5   # must equal OK_ABI in order_kernel.c
ERRS = {-3: "a bug: a move's score is not the total of the order it gives; --noKernel avoids the kernel"}


def compiler():
    for c in (os.environ.get("CC"), "gcc", "cc"):
        if c and shutil.which(c): return c
    return None


def lib_path(d):
    cc = compiler() or "none"
    tag = hashlib.sha1(open(SRC, "rb").read() + " ".join([os.path.basename(cc)] + FLAGS).encode()).hexdigest()[:12]
    return os.path.join(d, f"order_kernel.{tag}.so")


def build(d):
    """the library's path in d, compiled there if absent; (None, reason) if it cannot be. Several processes may build at once: each
    compiles to its own file and renames it into place."""
    cc = compiler()
    if not cc: return None, "no C compiler (gcc, cc or $CC)"
    os.makedirs(d, exist_ok=True); p = lib_path(d)
    if os.path.exists(p): return p, None
    fd, tmp = tempfile.mkstemp(dir=d, suffix=".so.tmp"); os.close(fd)
    r = subprocess.run([cc, *FLAGS, "-o", tmp, SRC], capture_output=True, text=True)
    if r.returncode:
        os.unlink(tmp); return None, f"{cc} failed: {r.stderr.strip()[:500]}"
    os.chmod(tmp, 0o755)   # mkstemp made it private; others who share the work directory load it too
    os.replace(tmp, p)
    return p, None


def load(d=None):
    """(ctypes library, None) or (None, reason). d: a directory to build in and keep the library; None: a temporary one, removed."""
    tmpd = None
    try:
        if d is None: tmpd = d = tempfile.mkdtemp(prefix="order_kernel.")
        p, why = build(d)
        if not p: return None, why
        lib = ctypes.CDLL(p)
        lib.ok_abi.restype = ctypes.c_int
        if lib.ok_abi() != ABI: return None, f"{p}: interface {lib.ok_abi()}, expected {ABI}"
        return lib, None
    except OSError as e:
        return None, str(e)
    finally:
        if tmpd: shutil.rmtree(tmpd, ignore_errors=True)   # a loaded library stays mapped after its file is removed


class Kernel:
    """hic_order.py's total() and one round of climb()'s scan for the chains of one input. ids follow sorted names, so id order is
    string order, as pair_row's (i < j) is. Every score table is filled by pair_row itself, so every pair term is the Python value."""

    def __init__(self, lib, L, gap, groups, A, NB, lowinfo, bonus, tel, telBonus, pair_row, kn, xmax, max_tables):
        """bonus, telBonus and pair_row's values: integers, in millionths. pair_row(i, oi, j, oj), i < j: kn scores; separations are clamped to
        xmax (both as hic_order.py's ps() uses them); at most max_tables are held"""
        import numpy as np
        c_ = ctypes
        self.lib = lib
        names = sorted(L); self.names = names; self.id = {c: k for k, c in enumerate(names)}; n = len(names); ID = self.id
        self.ob = {"+": 0, "-": 1}
        length = np.array([L[c] for c in names], dtype=np.int64)
        # per group, a gn x gn table of pair indices (A's rows); pairs only ever join chains of one group
        gid = np.full(n, -1, dtype=np.int32); loc = np.zeros(n, dtype=np.int32); gn = []; goff = []; off = 0
        for g, cs in enumerate(groups):
            cs = sorted(c for c in cs if c in ID)
            for k, c in enumerate(cs): gid[ID[c]] = g; loc[ID[c]] = k
            gn.append(len(cs)); goff.append(off); off += len(cs) * len(cs)
        pt = np.full(max(off, 1), -1, dtype=np.int32)
        for p, (i, j) in enumerate(A):
            ii, jj = ID[i], ID[j]; g = gid[ii]
            if g < 0 or gid[jj] != g: raise ValueError(f"pair {i} {j} is not within one group")
            pt[goff[g] + loc[ii] * gn[g] + loc[jj]] = p; pt[goff[g] + loc[jj] * gn[g] + loc[ii]] = p
        low = np.array([c in lowinfo for c in names], dtype=np.uint8)
        hasnb = [np.array([bool(NB[s].get(c)) for c in names], dtype=np.uint8) for s in (0, 1)]
        # end-link bonuses by oriented end: one end may link to several others (bonus keys are frozensets of two ends, or of one)
        part = [[] for _ in range(2 * n)]
        for k, v in bonus.items():
            ends = list(k) * (2 // len(k))
            (c1, d1), (c2, d2) = ends
            if c1 not in ID or c2 not in ID: continue      # a chain outside the .fai is in no order
            u, w = 2 * ID[c1] + self.ob[d1], 2 * ID[c2] + self.ob[d2]
            part[u].append((w, v))
            if w != u: part[w].append((u, v))
        bs = np.zeros(2 * n + 1, dtype=np.int64); bw = []; bv = []
        for u in range(2 * n):
            for w, v in part[u]: bw.append(w); bv.append(v)
            bs[u + 1] = len(bw)
        bw = np.array(bw or [0], dtype=np.int32); bv = np.array(bv or [0], dtype=np.int64)   # millionths
        tl = np.zeros(2 * n, dtype=np.uint8); tr = np.zeros(2 * n, dtype=np.uint8)
        if tel:      # tel_score: the first chain's left end and the last chain's right end
            for c in names:
                call = tel.get(c, "--"); k = 2 * ID[c]
                tl[k] = call[0] == "T"; tl[k + 1] = call[1] == "T"
                tr[k] = call[1] == "T"; tr[k + 1] = call[0] == "T"
        CB = c_.CFUNCTYPE(c_.c_int, c_.c_int, c_.c_int, c_.c_int, c_.c_int, c_.c_void_p)
        def fill(lo, olo, hi, ohi, table):
            try:
                t = pair_row(names[lo], "+-"[olo], names[hi], "+-"[ohi])
                if t.dtype != np.int64 or t.shape != (kn,): raise ValueError(f"pair_row gave {t.dtype} {t.shape}")
                c_.memmove(table, t.ctypes.data, t.nbytes); return 0
            except BaseException:
                import traceback; traceback.print_exc(); sys.stderr.flush(); os._exit(70)   # an exception cannot cross C
        self.cb = CB(fill)
        P = lambda x: x.ctypes.data_as(c_.c_void_p)
        vp = c_.c_void_p
        lib.ok_setup.restype = c_.c_int
        lib.ok_setup.argtypes = [c_.c_int, vp, c_.c_int64, c_.c_int, vp, vp, vp, vp, vp, c_.c_int64, vp, vp, vp, vp, vp, vp, vp, vp,
                                 c_.c_int64, CB, c_.c_int, c_.c_int64, c_.c_int64]
        lib.ok_total.restype = c_.c_double
        lib.ok_total.argtypes = [c_.c_int, vp, vp, c_.c_int, c_.POINTER(c_.c_int)]
        lib.ok_scan.restype = c_.c_int
        lib.ok_scan.argtypes = [c_.c_int, vp, vp, c_.c_int, c_.c_int, vp, c_.c_double, c_.POINTER(c_.c_int), c_.POINTER(c_.c_double)]
        lib.ok_dbl.restype = c_.c_int
        lib.ok_dbl.argtypes = [c_.c_int, vp, vp, c_.c_int, c_.c_int, vp, c_.c_double, c_.POINTER(c_.c_int), c_.POINTER(c_.c_double)]
        lib.ok_llr.restype = c_.c_int
        lib.ok_llr.argtypes = [c_.c_int, vp, vp, c_.c_int, c_.POINTER(c_.c_double)]
        lib.ok_insert.restype = c_.c_int
        lib.ok_insert.argtypes = [c_.c_int, vp, vp, c_.c_int, c_.POINTER(c_.c_int), c_.POINTER(c_.c_double)]
        lib.ok_drop.restype = None; lib.ok_stats.restype = None
        lib.ok_stats.argtypes = [c_.POINTER(c_.c_uint64)]
        gn_ = np.array(gn or [0], dtype=np.int32); goff_ = np.array(goff or [0], dtype=np.int64)
        self.keep = (length, gid, loc, gn_, goff_, pt, low, bs, bw, bv, hasnb, tl, tr)
        if lib.ok_setup(n, P(length), int(gap), len(gn), P(gid), P(loc), P(gn_), P(goff_), P(pt), len(pt), P(low), P(bs), P(bw), P(bv),
                        P(hasnb[0]), P(hasnb[1]), P(tl), P(tr), int(telBonus), self.cb, kn, xmax, max_tables) != 0:
            raise MemoryError("order_kernel: setup failed (memory)")
        self.keep = None   # ok_setup copied everything

    def _arrays(self, order):
        n = len(order); ID = self.id; ob = self.ob
        return n, (ctypes.c_int * n)(*[ID[c] for c, _ in order]), (ctypes.c_int * n)(*[ob[o] for _, o in order])

    def total(self, order, stage2):
        n, ch, ori = self._arrays(order); err = ctypes.c_int(0)
        v = self.lib.ok_total(n, ch, ori, 1 if stage2 else 0, ctypes.byref(err))
        if err.value: sys.exit(f"order_kernel: error {err.value} (memory)")
        return v

    def scan(self, order, cur, stage2, only_low, lowinfo):
        """the first move one round of climb() accepts, as (size, x, pos, reversed, score), or with none (None, best score of
        all the candidates, -inf if there were none)"""
        n, ch, ori = self._arrays(order)
        low = (ctypes.c_uint8 * max(n, 1))(*[c in lowinfo for c, _ in order])
        out = (ctypes.c_int * 4)(); so = ctypes.c_double()
        r = self.lib.ok_scan(n, ch, ori, 1 if stage2 else 0, 1 if only_low else 0, low, cur, out, ctypes.byref(so))
        if r < 0: sys.exit(f"order_kernel: scan error {r} ({ERRS.get(r, 'memory')})")
        return (out[0], out[1], out[2], out[3], so.value) if r == 1 else (None, so.value)

    def llr(self, order, stage2):
        """per chain: (the best score with it moved anywhere else, either way round, -inf if nowhere; the score with it turned in place)"""
        n, ch, ori = self._arrays(order); o = (ctypes.c_double * max(2 * n, 1))()
        r = self.lib.ok_llr(n, ch, ori, 1 if stage2 else 0, o)
        if r < 0: sys.exit(f"order_kernel: LLR error {r} ({ERRS.get(r, 'memory')})")
        return [(o[2 * x], o[2 * x + 1]) for x in range(n)]

    def insert(self, order, c, stage2):
        """chain c at the best place in the order, the first of ties (by place, then + before -): (place, orientation, score)"""
        n, ch, ori = self._arrays(order + [(c, "+")]); out = (ctypes.c_int * 2)(); so = ctypes.c_double()
        r = self.lib.ok_insert(n, ch, ori, 1 if stage2 else 0, out, ctypes.byref(so))
        if r < 0: sys.exit(f"order_kernel: insertion error {r} ({ERRS.get(r, 'memory')})")
        return out[0], "+-"[out[1]], so.value

    def dbl(self, order, cur, stage2, bounds):
        """the first double in-place reversal at these bounds that scores above cur + 1e-6, as (i, j, k, score), or None"""
        n, ch, ori = self._arrays(order)
        b = (ctypes.c_int * max(len(bounds), 1))(*bounds)
        out = (ctypes.c_int * 3)(); so = ctypes.c_double()
        r = self.lib.ok_dbl(n, ch, ori, 1 if stage2 else 0, len(bounds), b, cur, out, ctypes.byref(so))
        if r < 0: sys.exit(f"order_kernel: double reversal error {r} ({ERRS.get(r, 'memory')})")
        return (out[0], out[1], out[2], so.value) if r == 1 else None

    def drop(self):
        """free the score tables (before the next group: its pairs are others)"""
        self.lib.ok_drop()

    def stats(self):
        """lookups, score tables filled (pair_row calls), tables held, bytes they take, times emptied at the bound"""
        o = (ctypes.c_uint64 * 5)(); self.lib.ok_stats(o); return list(o)


if __name__ == "__main__":
    if len(sys.argv) != 2 or sys.argv[1].startswith("-"): sys.exit(__doc__)
    p, why = build(sys.argv[1])
    if not p: sys.exit(f"order_kernel.py: {why}")
    lib, why = load(sys.argv[1])
    if not lib: sys.exit(f"order_kernel.py: {why}")
    print(p)

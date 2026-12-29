# This Source Code Form is subject to the terms of the Mozilla Public License, v. 2.0.
# If a copy of the MPL was not distributed with this file, You can obtain one at https://mozilla.org/MPL/2.0/.
'''Shared helpers for comparing sequence by exact 31-mers: stretches of an indexed FASTA, and their canonical k-mers as numbers.'''
import numpy as np
CODE = np.full(256, 4, np.uint8); CODE[list(b"ACGTacgt")] = [0, 1, 2, 3] * 2
class Fasta:
    '''bases x to y of a sequence, from a FASTA with its .fai'''
    def __init__(self, path):
        self.f = open(path, "rb"); self.x = {s[0]: tuple(map(int, s[1:5])) for s in (l.split("\t") for l in open(path + ".fai"))}; self.size = {c: v[0] for c, v in self.x.items()}
    def get(self, c, x, y):
        n, off, lb, lw = self.x[c]; x, y = max(0, x), min(n, y); at = lambda z: off + z // lb * lw + z % lb   # a scaffold can be one line of 200 Mb
        self.f.seek(at(x)); return self.f.read(max(0, at(y) - at(x))).replace(b"\n", b"").upper()
def kmers(s, K=31):
    '''canonical K-mers of s, whether each is its own forward strand, and whether it holds only ACGT'''
    v = CODE[np.frombuffer(s, np.uint8)]; bad = np.concatenate([[0], np.cumsum(v > 3)]); v = np.where(v > 3, 0, v).astype(np.uint64); n = max(0, len(v) - K + 1)
    if not n: return np.zeros(0, np.uint64), np.zeros(0, bool), np.zeros(0, bool)
    f, r, m = v, np.uint64(3) - v, 1; F = R = None; M = 0                 # words of m bases, doubled each round; F and R: the words of K's binary digits so far
    for i in range(K.bit_length()):
        if K >> i & 1:
            if F is None: F, R = f, r
            else: e = len(v) - M - m + 1; F, R = (F[:e] << np.uint64(2 * m)) | f[M:M + e], R[:e] | (r[M:M + e] << np.uint64(2 * M))
            M += m
        e = len(v) - 2 * m + 1
        if K >> i + 1: f, r = (f[:e] << np.uint64(2 * m)) | f[m:m + e], r[:e] | (r[m:m + e] << np.uint64(2 * m)); m *= 2
    return np.minimum(F, R), F < R, bad[K:K + n] == bad[:n]

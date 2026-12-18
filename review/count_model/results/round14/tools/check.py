"""Round 14 check: e4a0994's compare_reads.py output against main's stage 13 output on the same copy.
usage: check.py old_prefix new_prefix"""
import sys, statistics as st
old, new = sys.argv[1:]
def rows(p): return [l.rstrip('\n').split('\t') for l in open(p)]
o, n = rows(old + '.sites.tsv'), rows(new + '.sites.tsv')
print('sites rows', len(o), len(n), 'old cols', len(o[0]), 'new cols', len(n[0]))
same = [a == b[:19] for a, b in zip(o, n)]
print('first 19 columns equal, row by row:', all(same) and len(o) == len(n), 'differing rows', same.count(False))
for a, b in zip(o, n):
    if a != b[:19]: print('  old', a); print('  new', b[:19])
so, sn = rows(old + '.spanners.tsv'), rows(new + '.spanners.tsv')
print('spanners rows', len(so), len(sn), 'same header', so[0] == sn[0], 'same rows as sets', sorted(map(tuple, so[1:])) == sorted(map(tuple, sn[1:])),
      'same order', so == sn)
for t in ('by_length', 'by_q', 'taper'):
    try: print(t, 'identical', open(f'{old}.{t}.tsv').read() == open(f'{new}.{t}.tsv').read())
    except FileNotFoundError as e: print(t, 'missing', e.filename)
h = n[0]; R = [dict(zip(h, r)) for r in n[1:]]
print('\ngaps with a raw q20 read across them')
print('\t'.join(['t', 'gs', 'raw_spanq20', 'raw_spanq20_match', 'raw_match_med', 'corr_spanq20', 'corr_spanq20_match', 'corr_match_med']))
for r in R:
    if r['kind'] == 'gap' and int(r['raw_spanq20']) > 0:
        print('\t'.join(r[c] for c in ['t', 'gs', 'raw_spanq20', 'raw_spanq20_match', 'raw_match_med', 'corr_spanq20', 'corr_spanq20_match', 'corr_match_med']))
C = [r for r in R if r['kind'] == 'ctl']
print('\ncontrol sites', len(C))
for c in ('raw_match_med', 'corr_match_med'):
    v = sorted(float(r[c]) for r in C)
    q = lambda f: v[int(f * (len(v) - 1))]
    print(c, 'median', round(st.median(v), 3), 'min', v[0], '5%', q(.05), '25%', q(.25), '75%', q(.75), 'max', v[-1],
          'under 0.6:', sum(x < 0.6 for x in v), 'under 0.5:', sum(x < 0.5 for x in v), 'under 0.4:', sum(x < 0.4 for x in v))
both = sum(float(r['raw_match_med']) < 0.6 and float(r['corr_match_med']) < 0.6 for r in C)
print('controls with both under 0.6:', both)
G = [r for r in R if r['kind'] == 'gap']
print('gap sites', len(G))
for c in ('raw_match_med', 'corr_match_med'):
    v = [float(r[c]) for r in G]; print(' gaps', c, 'median', round(st.median(v), 3), 'under 0.6:', sum(x < 0.6 for x in v))

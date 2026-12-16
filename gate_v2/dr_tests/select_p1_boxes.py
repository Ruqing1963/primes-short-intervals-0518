# select_p1_boxes.py -- choose level-0 boxes of the Paper 1 per-box certificate run (ckpt_boxes_0.5200.txt holds every
# box of every level, bit-exact) for the regression test of bhp_gm_p3_v2_dr.exe with use_mid=0 use_dec=0.
# Fixed seed; writes idx_p1_0.5200.txt (level-0 indices) next to this file.
import os, random
HERE = os.path.dirname(os.path.abspath(__file__))
CK = os.path.join(HERE, '..', '..', '..', 'bhp_audit', 'release_bhp_0.5200', 'ckpt_boxes_0.5200.txt')
rec = []
for ln in open(CK):
    t = ln.split()
    if len(t) != 17 or t[0] != 'B' or t[1] != '0' or t[-1] != 'E': continue
    v = [float.fromhex(x) for x in t[3:10]]
    rec.append((int(t[2]), v[5], v[6], int(t[10]), [float.fromhex(x) for x in t[11:16]]))
rng = random.Random(20261212)
stop_only = [r for r in rec if not (r[2] < r[1])]
dec = [r for r in rec if r[2] < r[1]]
dec.sort(key=lambda r: r[3])
n = len(dec)
pick = rng.sample(stop_only, 30)
for a, b, k in ((0, n // 3, 40), (n // 3, 2 * n // 3, 40), (2 * n // 3, n, 20)):   # terciles of the number of alpha_3 cells
    pick += rng.sample(dec[a:b], k)
for j, name in ((1, 'four'), (2, 'six'), (3, 'rev'), (4, 'cross')):                  # make sure every term occurs
    c = [r for r in dec if r[4][j] > 0 and r[3] <= dec[2 * n // 3][3]]
    if c: pick += rng.sample(c, min(5, len(c)))
idx = sorted({r[0] for r in pick})
open(os.path.join(HERE, 'idx_p1_0.5200.txt'), 'w').write('\n'.join(map(str, idx)) + '\n')
print(len(rec), 'level-0 records;', len(stop_only), 'stop-carried,', len(dec), 'dec-carried; selected', len(idx))

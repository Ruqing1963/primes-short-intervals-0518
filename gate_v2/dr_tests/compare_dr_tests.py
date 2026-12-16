# compare_dr_tests.py -- evaluates the outputs of run_dr_tests.ps1; writes DR_TESTS_REPORT.txt.
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
REL = os.path.join(HERE, '..', '..', '..', 'bhp_audit', 'release_bhp_0.5200')
out = []


def say(s=''):
    out.append(s); print(s)


def P(name): return os.path.join(HERE, name)


def dtab(path, kind):
    b = open(path, 'rb').read()
    if kind == 'PROPD':
        i = b.index(b'\n') + 1
        return b[:i].decode().strip(), b[i:]
    i = b.index(b'\0') + 1                      # Paper 1 cache: header, NUL, table, 8-byte checksum
    return b[:i - 1].decode(), b[i:-8]


def dcmp(title, a, b):
    ha, ta = a; hb, tb = b
    n = sum(1 for x, y in zip(ta, tb) if x != y) if len(ta) == len(tb) else -1
    a_only = sum(1 for x, y in zip(ta, tb) if x and not y); b_only = sum(1 for x, y in zip(ta, tb) if y and not x)
    say(f'  {title}: {len(ta)} cells vs {len(tb)}; accepted {sum(ta)} vs {sum(tb)}; differing cells {n} (accepted only by the first {a_only}, only by the second {b_only})')
    return n


def dumpx(path):
    r = {}
    for ln in open(path):
        t = ln.split()
        r[int(t[0])] = dict(box=[float(x) for x in t[1:5]], W=float(t[5]), stop=float(t[6]), dec=float(t[7]), bd=t[8:13], reg=t[13])
    return r


ok_all = True
# ------------------------------------------------------------------ test 1
say('TEST 1  Paper 1 regression (theta = 0.5200, use_mid=0 use_dec=0)')
n = dcmp('Proposition D table, DR exe vs Paper 1 certificate run', dtab(P('D_0.5200_dr.bin'), 'PROPD'), dtab(os.path.join(REL, 'ckpt_propD_0.5200.bin'), 'P1'))
ok_all &= (n == 0)
ck = {}
for ln in open(os.path.join(REL, 'ckpt_boxes_0.5200.txt')):
    t = ln.split()
    if len(t) == 17 and t[0] == 'B' and t[1] == '0' and t[-1] == 'E':
        v = [float.fromhex(x) for x in t[3:10]]
        ck[int(t[2])] = dict(box=v[0:4], W=v[4], stop=v[5], dec=v[6], bd=[float.fromhex(x) for x in t[11:16]])
dr = dumpx(P('t1_dr_p1.dumpx')); fl = dumpx(P('t1_fl_p1.dumpx'))
nb = nw = ns = nd = nbd = 0; ndec = 0; worst = 0.0
for i, r in sorted(dr.items()):
    c = ck[i]
    nb += r['box'] != c['box']; nw += r['W'] != c['W']; ns += r['stop'] != c['stop']; nd += r['dec'] != c['dec']
    nbd += [('%.9g' % x) for x in c['bd'][1:5]] != r['bd'][0:4]
    ndec += r['dec'] < r['stop']
    for k in ('stop', 'dec'):
        if c[k] != r[k] and c[k] < 1e29: worst = max(worst, abs(r[k] / c[k] - 1))
say(f'  {len(dr)} level-0 boxes ({ndec} carried by the decomposition, {len(dr) - ndec} by the stop bound) against the bit-exact records of the')
say(f'  Paper 1 per-box certificate run (certdump_bhp_gm_fast_v5s_ia, total 0.92737): boxes differing {nb}, W differing {nw},')
say(f'  stop differing {ns}, dec differing {nd}, breakdown differing {nbd}; largest relative difference {worst:.3g}')
ok1 = (nb + nw + ns + nd + nbd == 0); ok_all &= ok1
say('  => ' + ('BIT-IDENTICAL to the Paper 1 directed program on every box' if ok1 else 'NOT identical'))
sd = sf = 0.0; lowW = lowU = 0; rmin, rmax = 9, 0
for i, r in dr.items():
    f = fl[i]; ud = min(r['stop'], r['dec']); uf = min(f['stop'], f['dec'])
    sd += r['W'] * ud; sf += f['W'] * uf; lowW += r['W'] < f['W']; lowU += r['W'] * ud < f['W'] * uf
    if uf > 0: rmin = min(rmin, r['W'] * ud / (f['W'] * uf)); rmax = max(rmax, r['W'] * ud / (f['W'] * uf))
say(f'  against the floating-point exe on the same boxes: sum W*U directed {sd:.9f}, float {sf:.9f} (ratio {sd / sf:.6f}; Paper 1 full run: 0.92737 / 0.92689 = {0.92737 / 0.92689:.6f});')
say(f'  per box W*U ratio in [{rmin:.6f}, {rmax:.6f}]; boxes with directed W < float W: {lowW}; boxes with directed W*U < float W*U: {lowU}')
say()
# ------------------------------------------------------------------ test 2
say('TEST 2  thread determinism (theta = 0.5180, level-0 boxes 870..879, Mid + Dec, threads = 1 vs 14)')
ok2 = True
for ext in ('dump', 'dumpx', 'dumpf'):
    a = open(P('t2_dr_th1.' + ext), 'rb').read(); b = open(P('t2_dr_th14.' + ext), 'rb').read()
    say(f'  .{ext}: {len(a)} bytes vs {len(b)} bytes: ' + ('byte-identical' if a == b else 'DIFFERENT')); ok2 &= (a == b)


def norm(s):
    s = re.sub(r'%\), \d+s, \d+ threads|, \d+s, \d+ threads', ', <t>s, <n> threads', s)
    s = re.sub(r'\((\d+), (\d+), ([0-9.]+), \d+\)', r'(\1, \2, \3, <t>)', s)
    return re.sub(r'table built in \d+s', 'table built in <t>s', s)


a = open(P('t2_dr_th1.out')).read(); b = open(P('t2_dr_th14.out')).read()
la, lb = norm(a).splitlines(), norm(b).splitlines()
diff = [(x, y) for x, y in zip(la, lb) if x != y]
say(f'  .out ({len(la)} lines, incl. totals in %a and all Mid/Dec counters), wall time and thread count masked: ' + ('identical' if not diff and len(la) == len(lb) else f'{len(diff)} lines differ'))
for x, y in diff[:6]: say('    1 : ' + x); say('    14: ' + y)
ok2 &= (not diff and len(la) == len(lb)); ok_all &= ok2
for ln in a.splitlines():
    if 'Mid calls' in ln or 'use_dec =' in ln or 'TOTAL with 12' in ln: say('  ' + ln.strip()[:230])
say('  => ' + ('threads=1 and threads=14 agree bit for bit' if ok2 else 'NOT deterministic'))
say()
# ------------------------------------------------------------------ test 3
say('TEST 3  inflation (same 10 boxes, directed exe vs floating-point exe bhp_gm_p3_v2_dumpf.exe, same Proposition D table)')
n = dcmp('Proposition D table 0.5180, DR exe vs floating-point exe (D_0.5180.bin)', dtab(P('../D_0.5180_dr.bin'), 'PROPD'), dtab(P('../D_0.5180.bin'), 'PROPD'))
dr = dumpx(P('t2_dr_th14.dumpx')); fl = dumpx(P('t3_fl.dumpx'))
say('  idx   W_dr/W_fl-1   stop_dr       stop_fl       stop rel.     dec_dr        dec_fl        dec rel.     W*U rel.   Mid part (dr)')
sd = sf = 0.0; low = []
for i in sorted(dr):
    r, f = dr[i], fl[i]; ud = min(r['stop'], r['dec']); uf = min(f['stop'], f['dec'])
    sd += r['W'] * ud; sf += f['W'] * uf
    rel = r['W'] * ud / (f['W'] * uf) - 1
    if rel < 0: low.append(i)
    say(f"  {i:4d}  {r['W'] / f['W'] - 1:+.3e}  {r['stop']:.9f}  {f['stop']:.9f}  {r['stop'] / f['stop'] - 1:+.3e}  {r['dec']:.9f}  {f['dec']:.9f}  {r['dec'] / f['dec'] - 1:+.3e}  {rel:+.3e}  {r['bd'][4]}")
say(f'  sum W*U over the 10 boxes: directed {sd:.12f}, float {sf:.12f}, relative inflation {sd / sf - 1:+.4%}')
say(f'  boxes where the directed bound is BELOW the float value: {low if low else "none"}')
say(f'  projected full total: 0.99079 * {sd / sf:.6f} = {0.99079 * sd / sf:.5f} (margin to 1: {1 - 0.99079 * sd / sf:.5f})')
say()
say('ALL TESTS PASS' if ok_all and not low else 'SEE ABOVE: not all criteria are met')
open(P('DR_TESTS_REPORT.txt'), 'w', encoding='utf8').write('\n'.join(out) + '\n')

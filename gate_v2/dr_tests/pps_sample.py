# pps_sample.py -- estimate of the level-0 inflation (directed / float) over the WHOLE domain at theta = 0.5180.
#   python pps_sample.py select   draws 100 level-0 boxes with probability proportional to their float contribution
#                                 W*min(stop,dec) (with replacement, fixed seed) from the float run's level-0 dumpx
#   python pps_sample.py eval     after the DR run on these boxes: the mean of the ratios over the draws is an
#                                 unbiased estimate of (directed level-0 total) / (float level-0 total = 1.20963)
import os, random, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
FL = os.path.join(HERE, '..', 'L2_0.5180_mid1_dec1_safe_dumpf.dumpx')


def load(p):
    r = {}
    for ln in open(p):
        t = ln.split(); r[int(t[0])] = (float(t[5]), float(t[6]), float(t[7]), [float(x) for x in t[8:13]])
    return r


fl = load(FL)
ids = sorted(fl); w = [fl[i][0] * min(fl[i][1], fl[i][2]) for i in ids]
rng = random.Random(5180); draws = rng.choices(ids, weights=w, k=100)
if sys.argv[1] == 'select':
    open(os.path.join(HERE, 'idx_pps_0.5180.txt'), 'w').write('\n'.join(map(str, sorted(set(draws)))) + '\n')
    print(len(set(draws)), 'distinct boxes; float level-0 total', sum(w))
else:
    dr = load(os.path.join(HERE, 'pps_dr.dumpx'))
    rat = []; names = ['four', 'six', 'rev', 'cross', 'mid']
    for i in draws:
        rat.append(dr[i][0] * min(dr[i][1], dr[i][2]) / (fl[i][0] * min(fl[i][1], fl[i][2])))
    m = sum(rat) / len(rat); sd = math.sqrt(sum((x - m) ** 2 for x in rat) / (len(rat) - 1)); se = sd / math.sqrt(len(rat))
    lines = [f'PPS sample, theta = 0.5180, level 0: {len(rat)} draws ({len(set(draws))} distinct boxes) proportional to the float contribution',
             f'  ratio directed/float per draw: mean {m:.6f}, std {sd:.6f}, min {min(rat):.6f}, max {max(rat):.6f}; standard error of the mean {se:.6f}',
             f'  estimated level-0 inflation {m - 1:+.4%} +- {se:.4%} (1 s.e.);  draws with ratio < 1: {sum(x < 1 for x in rat)}',
             f'  if the final inflation equals the level-0 inflation (Paper 1: +0.054% at level 0, +0.052% final): 0.99079 * {m:.6f} = {0.99079 * m:.5f}; with +2 s.e.: {0.99079 * (m + 2 * se):.5f}']
    S = set(draws)
    for k, nm in enumerate(names):
        a = sum(dr[i][0] * dr[i][3][k] for i in S if dr[i][2] < dr[i][1]); b = sum(fl[i][0] * fl[i][3][k] for i in S if fl[i][2] < fl[i][1])
        if b > 0: lines.append(f'  term {nm:5s} (distinct boxes, unweighted): directed {a:.6f}, float {b:.6f}, ratio {a / b:.5f}')
    a = sum(dr[i][0] * dr[i][1] for i in S if not dr[i][2] < dr[i][1]); b = sum(fl[i][0] * fl[i][1] for i in S if not fl[i][2] < fl[i][1])
    if b > 0: lines.append(f'  term stop  (distinct boxes, unweighted): directed {a:.6f}, float {b:.6f}, ratio {a / b:.5f}')
    print('\n'.join(lines)); open(os.path.join(HERE, 'PPS_REPORT.txt'), 'w').write('\n'.join(lines) + '\n')

# 04zj_eqcp_regression_compare.py
# Phase 4b step 8, common-profile control: compare the cp0 regression
# outputs (scripts/make_eqcp_steps.sh, results/04b_eqcp/regression) with the
# stored files, before any control data is generated (docs/decision_log.md,
# 2026-10-17). Plain Python 3, project root:
#   python3 analysis/checks/04zj_eqcp_regression_compare.py
# 1. Generator: 6 regenerated files md5-identical to the stored ones.
# 2. 04y guards seeds 1-2 (TAG=cp) vs the step-7 records (TAG=s7), R's
#    tempdir masked: cases 1, 3-20, 26-30, 32-36 identical (what, result,
#    pass); 24-25 pass (generator message text may differ: the layer list
#    now names eqcp_*); 2 FALSE (state-dependent: 18 rows); 21-23, 31
#    state-dependent; 37-42 pass.
# 3. 04z default mode (scratch OUT_DIR): q_own.rds md5-identical; added 28
#    and eq_null 24 CSVs identical to the stored rows except seconds.
# 4. eq_null null DE (scratch RES_DIR): runs, calls, failures, logfc_shift
#    CSVs byte-identical; summary.txt identical except its timestamp line
#    and "<n> s" line.
# 5. md5 list of data/intermediate/04_base + 04_sim unchanged
#    (md5_pre.txt vs md5_post.txt).
# Writes results/04b_eqcp/regression/compare.txt; exit 1 on any failure.
import csv, hashlib, os, re, sys

R = 'results/04b_eqcp/regression'
lines, bad = [], []
def say(ok, msg):
    lines.append(('PASS  ' if ok else 'FAIL  ') + msg)
    if not ok: bad.append(msg)
def md5(p):
    h = hashlib.md5()
    with open(p, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
    return h.hexdigest()
def rows(p):
    with open(p, newline='') as f: return list(csv.DictReader(f))

# 1
SIMD = 'data/intermediate/04_sim'
for new, old in [('planted_s1_16', f'{SIMD}/seed1/planted/sample16.rds'),
                 ('c6_f0.10_s1_33', f'{SIMD}/seed1/c6_f0.10/sample33.rds'),
                 ('eq_added_28', f'{SIMD}/eq_c6_f0.05/added_sample28.rds'),
                 ('eq_c6_f0.05_s3_24', f'{SIMD}/seed3/eq_c6_f0.05/sample24.rds'),
                 ('eq_null_28', f'{SIMD}/null/eq_null_c6_f0.05/sample28.rds'),
                 ('mm_w0.25_c6_f0.10_s4_24', f'{SIMD}/seed4/mm_w0.25_c6_f0.10/sample24.rds')]:
    p = f'{R}/regen/{new}.rds'
    say(os.path.exists(p) and md5(p) == md5(old), f'generator {new} md5-identical to {old}')

# 2
mask = lambda s: re.sub(r'/tmp/Rtmp[A-Za-z0-9]+', '/tmp/RtmpX', s)
G = 'results/checks/04b_refactor'
for k in (1, 2):
    new = {int(r['case']): r for r in rows(f'{G}/guards_seed{k}_cp.csv')}
    old = {int(r['case']): r for r in rows(f'{G}/guards_seed{k}_s7.csv')}
    same = [c for c in list(range(1, 21)) + list(range(26, 31)) + list(range(32, 37)) if c != 2]
    diff = [c for c in same if (mask(new[c]['what']), mask(new[c]['result']), new[c]['pass']) !=
                               (mask(old[c]['what']), mask(old[c]['result']), old[c]['pass'])]
    say(not diff, f'guards seed {k}: cases 1, 3-20, 26-30, 32-36 identical to s7' + (f' (differ: {diff})' if diff else ''))
    say(all(new[c]['pass'] == 'TRUE' for c in (24, 25)), f'guards seed {k}: cases 24-25 pass')
    say(new[2]['pass'] == 'FALSE', f'guards seed {k}: case 2 FALSE (state-dependent, 18 rows)')
    say(all(new[c]['pass'] == 'TRUE' for c in range(37, 43)) and max(new) == 42, f'guards seed {k}: cases 37-42 pass')

# 3
Z, ZS = f'{R}/04z_default', 'results/checks/04z_eq_checks'
say(md5(f'{Z}/q_own.rds') == md5(f'{ZS}/q_own.rds'), '04z q_own.rds md5-identical')
for f in ('added_sample28.csv', 'eq_null_sample24.csv'):
    a, b = rows(f'{Z}/{f}'), rows(f'{ZS}/{f}')
    strip = lambda rs: [{k: v for k, v in r.items() if k != 'seconds'} for r in rs]
    say(strip(a) == strip(b), f'04z {f} identical except seconds')

# 4
N, NS = f'{R}/null_eq', 'results/04b_null/eq_null_c6_f0.05'
for f in ('runs.csv', 'calls.csv', 'failures.csv', 'logfc_shift.csv'):
    say(md5(f'{N}/{f}') == md5(f'{NS}/{f}'), f'null DE eq_null {f} byte-identical')
sm = lambda p: [l for i, l in enumerate(open(p).read().splitlines()) if i > 0 and not re.fullmatch(r'\d+ s', l)]
say(sm(f'{N}/summary.txt') == sm(f'{NS}/summary.txt'), 'null DE eq_null summary.txt identical except timestamp and seconds')

# 5
pre, post = f'{R}/md5_pre.txt', f'{R}/md5_post.txt'
say(os.path.exists(post) and open(pre).read() == open(post).read(),
    f'04_base + 04_sim md5 list unchanged ({sum(1 for _ in open(pre))} files)')

lines.append('REGRESSION PASS' if not bad else f'REGRESSION FAIL: {len(bad)} problem(s)')
open(f'{R}/compare.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
sys.exit(1 if bad else 0)

# Phase 4b step 8.2: completeness and consistency of the step-8 DE outputs,
# before any statement is computed (no score is printed here).
# 1. Failures: for every set x seed x scenario x method, the expected tool
#    failure is derived from the per-unit CSVs (a method fails if any of
#    the 11 samples' units failed; a group A sample without its own unit at
#    f > 0 uses its f0 unit). The DE failures.csv must list exactly these.
# 2. Scores: every non-failed set x seed x scenario x method has 4 rows
#    (tested types) in scores_by_type.csv, and nothing else is there.
# 3. Consistency (identical values in the shared columns of
#    scores_by_type.csv): rows also scored elsewhere must be equal -
#    Phase 4 stored rows (results/04_methods) for every Phase 4 method x
#    primary scenario in the 4b sets (none in fastcar / datacl; the 7
#    methods at f0, c6_f0.05, c6_f0.10 in mm_anchor and mm_truth - truth
#    classes equal the plan's at w = 0.5; f0 in eq); FastCAR rows at f0,
#    c6_f0.05, c6_f0.10 in eq / mm sets equal the fastcar set's.
# 4. Nulls: failures.csv as expected from the seed-0 unit CSVs; 40 runs per
#    non-failed method; null_f0 regression line present (40 / 40).
#    WITH_CONTROL=1 (opt-in, 2026-10-17): also eqcp_null_c6_f0.05 (the
#    common-profile control); default unchanged.
# Prints EXPECTED FAILURES, a line per check and ALL CHECKS PASS or FAIL
# (exit 1). Plain Python 3; run from the project root:
#   python3 analysis/checks/04zf_step8_de_completeness.py > results/04b_de/completeness.txt
import csv, os, sys, collections as C

SEEDS = [1, 2, 3, 4, 5]
SAMPLES = [16, 17, 24, 25, 28, 29, 33, 34, 35, 36, 37]
TYPES = 4
P4 = ['none', 'osca_filter', 'osca_control', 'osca_subtract', 'soupx_auto', 'soupx_hb', 'decontx']
FC = ['fastcar_primary', 'fastcar_secondary', 'fastcar_recommended']
C6 = ['c6_f0.02', 'c6_f0.05', 'c6_f0.10', 'c6_f0.20']
GRID = ['f0', 'c1_f0.02', 'c1_f0.05', 'c1_f0.10'] + C6
MM = ['mm_w0.00_c6_f0.10', 'mm_w0.25_c6_f0.10', 'mm_w0.75_c6_f0.10', 'mm_w1.00_c6_f0.10', 'mm_w0.25_c6_f0.05', 'mm_w0.75_c6_f0.05']
SETS = {
    'fastcar': (GRID, ['none'] + FC, 'atlas'),
    'datacl': (GRID, ['none', 'soupx_auto', 'soupx_hb', 'decontx'], 'data'),
    'eq': (['f0', 'eq_c6_f0.05'], P4 + FC, 'atlas'),
    'mm_anchor': (['f0', 'c6_f0.05', 'c6_f0.10'] + MM, P4 + FC, 'atlas'),
    'mm_truth': (['f0', 'c6_f0.05', 'c6_f0.10'] + MM, P4 + FC, 'atlas'),
}
OKCOL = {'osca_filter': 'osca_ok', 'osca_control': 'osca_ok', 'osca_subtract': 'osca_ok', 'soupx_auto': 'soupx_ok',
         'soupx_hb': 'soupx_hb_ok', 'decontx': 'decontx_ok'}
problems = []
def bad(msg): problems.append(msg); print('  PROBLEM:', msg)
def rows(path):
    with open(path) as h: return list(csv.DictReader(h))
def unit(m, seed, sc, s, clusters):
    """ok flag of method m's unit for sample s (scenario file, else f0 file)."""
    if m in FC: root = f'results/04b_fastcar/{m.split("_")[1]}'
    elif clusters == 'data' and m in ('soupx_auto', 'soupx_hb', 'decontx'): root = 'results/04b_datacl'
    else: root = 'results/04_methods'
    for scx in (sc, 'f0'):
        f = f'{root}/seed{seed}/{scx}/sample{s}.csv'
        if os.path.exists(f):
            r = rows(f)[0]
            return (r['ok'] == 'TRUE', r.get('outcome', '')) if m in FC else (r[OKCOL[m]] == 'TRUE', '')
    raise SystemExit(f'no unit CSV for {m} seed {seed} {sc} sample {s}')
def expected_fail(m, seed, sc, clusters):
    if m == 'none': return False
    return any(not unit(m, seed, sc, s, clusters)[0] for s in SAMPLES)

# ---- 1-2: DE sets -------------------------------------------------------------
exp_list = []
for st, (scs, ms, cl) in SETS.items():
    for k in SEEDS:
        d = f'results/04b_de/{st}/seed{k}'
        if not os.path.isdir(d): bad(f'missing {d}'); continue
        fl = {(r['scenario'], r['method']) for r in rows(f'{d}/failures.csv')}
        bt = C.Counter((r['scenario'], r['method']) for r in rows(f'{d}/scores_by_type.csv'))
        for sc in scs:
            for m in ms:
                e = expected_fail(m, k, sc, cl)
                if e: exp_list.append(f'{st} s{k} {sc} {m}')
                if e != ((sc, m) in fl): bad(f'{st} s{k} {sc} {m}: expected failure {e}, DE failures.csv {(sc, m) in fl}')
                n = bt.get((sc, m), 0)
                if n != (0 if e else TYPES): bad(f'{st} s{k} {sc} {m}: {n} scored rows (expected {0 if e else TYPES})')
        extra = set(bt) - {(sc, m) for sc in scs for m in ms}
        if extra: bad(f'{st} s{k}: unexpected scored rows {sorted(extra)}')
print(f'1-2. DE sets: {len(SETS)} sets x {len(SEEDS)} seeds checked for failures and scored rows')
print('EXPECTED FAILURES (from the unit CSVs; matched by failures.csv unless a PROBLEM is listed):')
for x in exp_list: print('   ', x)

# ---- 3: consistency -----------------------------------------------------------
def bt_map(d):
    return {(r['scenario'], r['method'], r['celltype']): r for r in rows(f'{d}/scores_by_type.csv')}
def same(a, b, label):
    keys = set(a) & set(b)
    if not keys: bad(f'{label}: no shared rows'); return 0
    n = 0
    for key in keys:
        cols = (set(a[key]) & set(b[key])) - {'seed'}
        diff = [c for c in cols if a[key][c] != b[key][c]]
        if diff: bad(f'{label} {key}: differs in {sorted(diff)[:6]}')
        n += 1
    return n
cnt = C.Counter()
for k in SEEDS:
    p4 = bt_map(f'results/04_methods/seed{k}')
    sets = {st: bt_map(f'results/04b_de/{st}/seed{k}') for st in SETS}
    pick = lambda m, scs, mm: {x: y for x, y in m.items() if x[0] in scs and x[1] in mm}
    cnt['fastcar none = phase4'] += same(pick(sets['fastcar'], GRID, ['none']), pick(p4, GRID, ['none']), f's{k} fastcar none')
    cnt['datacl none = phase4'] += same(pick(sets['datacl'], GRID, ['none']), pick(p4, GRID, ['none']), f's{k} datacl none')
    cnt['eq f0 = phase4'] += same(pick(sets['eq'], ['f0'], P4), pick(p4, ['f0'], P4), f's{k} eq f0')
    for st in ('mm_anchor', 'mm_truth'):
        cnt[f'{st} f0/c6_f0.05/c6_f0.10 = phase4'] += same(pick(sets[st], ['f0', 'c6_f0.05', 'c6_f0.10'], P4),
                                                          pick(p4, ['f0', 'c6_f0.05', 'c6_f0.10'], P4), f's{k} {st}')
        cnt[f'{st} FastCAR = fastcar set'] += same(pick(sets[st], ['f0', 'c6_f0.05', 'c6_f0.10'], FC),
                                                   pick(sets['fastcar'], ['f0', 'c6_f0.05', 'c6_f0.10'], FC), f's{k} {st} FastCAR')
    cnt['eq FastCAR f0 = fastcar set'] += same(pick(sets['eq'], ['f0'], FC), pick(sets['fastcar'], ['f0'], FC), f's{k} eq FastCAR f0')
print('3. Consistency (rows compared, identical in shared columns unless a PROBLEM is listed):')
for x, n in cnt.items(): print(f'   {x}: {n} rows')

# ---- 4: nulls -----------------------------------------------------------------
for sc in ('null_f0', 'eq_null_c6_f0.05') + (('eqcp_null_c6_f0.05',) if os.environ.get('WITH_CONTROL') == '1' else ()):
    d = f'results/04b_null/{sc}'
    if not os.path.isdir(d): bad(f'missing {d}'); continue
    fl = {r['method'] for r in rows(f'{d}/failures.csv')}
    rn = C.Counter(r['method'] for r in rows(f'{d}/runs.csv'))
    exp = set()
    for m in P4 + FC:
        if m == 'none': continue
        for s in SAMPLES:
            if m in FC: f = f'results/04b_fastcar/{m.split("_")[1]}/seed0/{sc}/sample{s}.csv'; ok = rows(f)[0]['ok'] == 'TRUE'
            else: ok = rows(f'results/04_methods/seed0/{sc}/sample{s}.csv')[0][OKCOL[m]] == 'TRUE'
            if not ok: exp.add(m)
    if exp != fl: bad(f'{sc}: failures {sorted(fl)} vs expected {sorted(exp)}')
    for m in P4 + FC:
        if rn.get(m, 0) != (0 if m in exp else 40): bad(f'{sc} {m}: {rn.get(m, 0)} runs')
    if sc == 'null_f0':
        txt = open(f'{d}/summary.txt').read()
        if 'reproduces the stored 04_null.R tables in 40 / 40' not in txt: bad('null_f0: regression line missing')
    print(f'4. {sc}: expected failures {sorted(exp) or "none"}; runs per method {dict(rn)}')

print('ALL CHECKS PASS' if not problems else f'FAIL: {len(problems)} problem(s)')
sys.exit(1 if problems else 0)

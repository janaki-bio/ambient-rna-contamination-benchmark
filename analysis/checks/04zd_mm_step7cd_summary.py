# Phase 4b step 7c + 7d summary (composition mismatch, group B only: 7 atlas
# methods, 168 units; FastCAR 3 variants, 168 units each): per-unit CSVs +
# runner step summaries -> outcomes / failures / rho or genes corrected /
# time / memory, per mm scenario; output completeness; and the four
# predictions recorded before 7c + 7d (docs/decision_log.md, 2026-10-15), checked unit
# by unit against the anchor rows (same seed / sample in c6_f0.10 for w0.00,
# w0.25, w0.75, w1.00; c6_f0.05 for w0.25_f0.05, w0.75_f0.05).
# Descriptive only; scoring is step 8. FastCAR's gene SET (not only its
# size) is compared in R by 04ze_mm_fastcar_profile_identity.R.
# Plain Python 3 (standard library only; reads text files, no R).
# Run from the project root:
#   python3 analysis/checks/04zd_mm_step7cd_summary.py > results/04b_mm/step7cd_summary.txt
import csv, glob, os, re, statistics as st, collections as C

MM = ['mm_w0.00_c6_f0.10', 'mm_w0.25_c6_f0.10', 'mm_w0.75_c6_f0.10', 'mm_w1.00_c6_f0.10',
      'mm_w0.25_c6_f0.05', 'mm_w0.75_c6_f0.05']
VARS = ['primary', 'secondary', 'recommended']
def anchor(sc): return 'c6_' + sc.split('_c6_')[1]
def w_of(sc): return float(sc.split('_')[1][1:])

def read1(f):
    with open(f) as h:
        r = list(csv.DictReader(h)); assert len(r) == 1, f; return r[0]
def read_rows(pattern): return [read1(f) for f in sorted(glob.glob(pattern)) if not f.endswith('_profile.csv')]
def read_steps(path, prefix):
    steps, ends = {}, []
    for l in open(path):
        m = re.match(prefix + r'(\S+) exit=(\d+) peak_anon_GiB=([\d.]+) secs=(\d+)', l)
        if m: steps[m[1]] = (int(m[2]), float(m[3]), int(m[4]))
        elif l.startswith(('ALL STEPS DONE', 'STOPPED')) or 'MEMCAP' in l or 'skipped' in l: ends.append(l.strip())
    return steps, ends
def num(x): return None if x in ('NA', '') else float(x)
def rng(v, f='%.3f'):
    v = [x for x in v if x is not None]
    return f'{f % min(v)} / {f % st.median(v)} / {f % max(v)} (n {len(v)})' if v else '- (n 0)'
def tag(r): return f"s{r['seed']}_{r['scenario']}_{r['sample']}"
def anchor_path(root, r): return f"{root}/seed{r['seed']}/{anchor(r['scenario'])}/sample{r['sample']}.csv"

# ---- completeness -----------------------------------------------------------
print('=== Outputs ===')
expect = set()
for l in open('results/04b_mm/steps/7c_methods.txt'):
    m = re.search(r'SEED=(\d+) SCENARIO=(\S+) SAMPLE=(\d+)', l)
    if m: expect.add(m.groups())
print(f'7c step list units: {len(expect)}')
def have(pat, prof=False): return {re.search(r'seed(\d+)/(mm_\S+?)/sample(\d+)[._]', f).groups() for f in glob.glob(pat) if prof or not f.endswith('_profile.csv')}
checks = [('results/04_methods (csv)', 'results/04_methods/seed*/mm_*/sample*.csv'),
          ('data/intermediate/04_methods (rds)', 'data/intermediate/04_methods/seed*/mm_*/sample*.rds')]
for v in VARS:
    checks += [(f'FastCAR {v} csv', f'results/04b_fastcar/{v}/seed*/mm_*/sample*.csv'),
               (f'FastCAR {v} rds', f'data/intermediate/04b_fastcar/{v}/seed*/mm_*/sample*.rds')]
checks.append(('FastCAR recommended _profile.csv', 'results/04b_fastcar/recommended/seed*/mm_*/sample*_profile.csv'))
for name, pat in checks:
    h = have(pat, 'profile' in name)
    print(f'  {name}: {len(h)} / {len(expect)}; missing {sorted(expect - h) or "-"}; extra {sorted(h - expect) or "-"}')
stray = [f for root in ('results', 'data/intermediate') for d, _, fs in os.walk(root) for f in fs
         if '.tmp' in f or '_UNEXPECTED' in f or f.startswith('tmp_R_cache_')]
stray += [f for f in os.listdir('.') if f.startswith('tmp_R_cache_')]
print(f'  .tmp* / _UNEXPECTED / tmp_R_cache_* files anywhere under results, data/intermediate or the root: {len(stray)} {stray or ""}')

# ---- 7c: atlas methods ------------------------------------------------------
print('\n=== Step 7c: 7 atlas methods (results/04_methods, mm scenarios, group B) ===')
m = read_rows('results/04_methods/seed*/mm_*/sample*.csv')
steps, ends = read_steps('results/04b_mm/logs/7c/steps_summary.txt', 'meth_')
print(f'units with CSV {len(m)} / 168; runner lines {len(steps)}; exits {dict(C.Counter(e for e, _, _ in steps.values()))}; end lines {ends}')
print('units per scenario:', dict(C.Counter(r['scenario'] for r in m)), '| groups:', dict(C.Counter(r['group'] for r in m)))
tools = [('OSCA range', 'osca_ok', None, None), ('SoupX automatic', 'soupx_ok', 'soupx_rho', 'soupx_error'),
         ('SoupX marker-guided', 'soupx_hb_ok', 'soupx_hb_rho', 'soupx_hb_error'), ('DecontX', 'decontx_ok', 'decontx_rho', 'decontx_error')]
print('\nTool | ok | failed | failed units (message)')
for name, ok, _, err in tools:
    bad = [f"{tag(r)} ({r[err] if err else ''})" for r in m if r[ok] != 'TRUE']
    print(f'{name} | {len(m) - len(bad)} | {len(bad)} | {", ".join(bad) or "-"}')
print('(none, OSCA 10% filter, OSCA control-gene filter and OSCA subtraction need only the OSCA range.)')
warn = C.Counter(r['soupx_warnings'] for r in m if r['soupx_warnings'] not in ('', 'NA'))
print(f'SoupX warnings: {dict(warn) or "none"}')
anc = {tag(r): read1(anchor_path('results/04_methods', r)) for r in m}
print('\nRho min / median / max by scenario (mm unit) and mm - anchor (same seed / sample):')
for name, ok, col, _ in tools[1:]:
    print(f'  {name}:')
    for sc in MM:
        rs = [r for r in m if r['scenario'] == sc and r[ok] == 'TRUE']
        d = [num(r[col]) - num(anc[tag(r)][col]) for r in rs if anc[tag(r)][ok] == 'TRUE']
        print(f'    {sc}: rho {rng([num(r[col]) for r in rs])}; minus anchor {rng(d, "%+.4f")}')
print('  Without pool 24 (33-35), mm - anchor:')
for name, ok, col, _ in tools[1:]:
    print('    ' + name + ': ' + '; '.join(
        f"{sc.replace('_c6', '')} {rng([num(r[col]) - num(anc[tag(r)][col]) for r in m if r['scenario'] == sc and r['sample'] not in ('33', '34', '35')], '%+.4f')}" for sc in MM))
above = [(tag(r), r['values_above_input'], r['decontx_values_above_input']) for r in m
         if num(r['values_above_input']) or num(r['decontx_values_above_input'])]
print(f'\nUnits with corrected values above input (SoupX or DecontX): {len(above)} {above or ""}')
print('SoupX fraction of counts removed:', rng([num(r['frac_counts_removed']) for r in m]))
print('DecontX fraction removed:', rng([num(r['decontx_frac_removed']) for r in m]))
sec = [s for _, _, s in steps.values()]; pk = [p for _, p, _ in steps.values()]
mx = max(steps, key=lambda t: steps[t][1]) if steps else '-'
print(f'\nTime (runner s): {rng(sec, "%d")}; total {sum(sec) / 3600:.2f} h')
print(f'Peak anon GiB: {rng(pk, "%.2f")}; max unit {mx}')

# ---- 7d: FastCAR ------------------------------------------------------------
print('\n=== Step 7d: FastCAR, 3 variants (results/04b_fastcar, mm scenarios, group B) ===')
steps, ends = read_steps('results/04b_mm/logs/7d/steps_summary.txt', 'fc_')
print(f'runner lines {len(steps)} / 504; exits {dict(C.Counter(e for e, _, _ in steps.values()))}; end lines {ends}')
fc = {}
for v in VARS:
    f = fc[v] = read_rows(f'results/04b_fastcar/{v}/seed*/mm_*/sample*.csv')
    st_v = {t: x for t, x in steps.items() if t.startswith(v + '_')}
    print(f'\n--- {v}: units with CSV {len(f)} / 168 ---')
    print('outcomes:', dict(C.Counter(r['outcome'] for r in f)), '| ok FALSE:', sum(r['ok'] != 'TRUE' for r in f),
          '| fallback TRUE:', sum(r['fallback'] == 'TRUE' for r in f))
    for oc in sorted(set(r['outcome'] for r in f) - {'completed'}):
        print(f'  {oc}: {", ".join(tag(r) + (" (" + r["error"] + ")" if r["error"] else "") for r in f if r["outcome"] == oc)}')
    zero = [tag(r) for r in f if r['outcome'] == 'completed' and num(r['genes_corrected']) == 0]
    print(f'  completed with 0 genes: {len(zero)} {", ".join(zero)}')
    print('genes corrected / counts removed (M) by scenario:')
    for sc in MM:
        rs = [r for r in f if r['scenario'] == sc]
        print(f'  {sc}: genes {rng([num(r["genes_corrected"]) for r in rs], "%d")}; counts {rng([num(r["counts_removed"]) / 1e6 if num(r["counts_removed"]) is not None else None for r in rs], "%.2f")}')
    if v == 'recommended':
        print('cutoffs:', ', '.join(f'{k} x {n}' for k, n in C.Counter(r['cutoff'] for r in f).most_common()))
    big = [f'{tag(r)} ({r["genes_corrected"]})' for r in f if (num(r['genes_corrected']) or 0) > 1000]
    print(f'units with > 1,000 genes corrected: {len(big)} {", ".join(big)}')
    sec = [s for _, _, s in st_v.values()]; pk = [p for _, p, _ in st_v.values()]
    mx = max(st_v, key=lambda t: st_v[t][1]) if st_v else '-'
    print(f'time (runner s): {rng(sec, "%d")}; total {sum(sec) / 3600:.2f} h; R total_s: {rng([num(r["total_s"]) for r in f], "%.0f")}')
    print(f'peak anon GiB: {rng(pk, "%.2f")}; max unit {mx}')

# ---- predictions (recorded 2026-10-15 before 7c + 7d) ----------------------
print('\n=== Predictions recorded before 7c + 7d, checked unit by unit against the anchor ===')
FC_COLS = ['cutoff', 'fallback', 'range_lo', 'bc_in_range', 'umis_in_range', 'genes_corrected', 'outcome']
print('\nP1 FastCAR identical to the anchor (columns ' + ', '.join(FC_COLS) + '; gene set: see 04ze):')
for v in VARS:
    miss = []
    for r in fc[v]:
        a = read1(anchor_path(f'results/04b_fastcar/{v}', r))
        diff = [c for c in FC_COLS if r[c] != a[c]]
        if diff: miss.append(f"{tag(r)}: " + ', '.join(f'{c} {a[c]} -> {r[c]}' for c in diff))
    print(f'  {v}: {len(fc[v]) - len(miss)} / {len(fc[v])} identical; {"HOLDS" if not miss else "DOES NOT HOLD"}')
    for x in miss: print('    ' + x)
    other = C.Counter()
    for r in fc[v]:
        a = read1(anchor_path(f'results/04b_fastcar/{v}', r))
        for c in ('cells_in_range', 'counts_removed'): other[c] += r[c] != a[c]
    print(f'    (not predicted identical) units differing: {dict(other)}')
SR_COLS = ['soupx_bc', 'soupx_umis', 'osca_bc', 'osca_umis']
miss = [f"{tag(r)}: " + ', '.join(f'{c} {anc[tag(r)][c]} -> {r[c]}' for c in SR_COLS if r[c] != anc[tag(r)][c])
        for r in m if any(r[c] != anc[tag(r)][c] for c in SR_COLS)]
print(f'\nP2 soup-range counts ({", ".join(SR_COLS)}) identical to the anchor: {len(m) - len(miss)} / {len(m)}; {"HOLDS" if not miss else "DOES NOT HOLD"}')
for x in miss: print('  ' + x)
OKS = ['osca_ok', 'soupx_ok', 'soupx_hb_ok', 'decontx_ok']
bad = [f"{tag(r)} {c}" for r in m for c in OKS if r[c] != 'TRUE']
print(f'\nP3 no method failure in 7c ({", ".join(OKS)} TRUE in all units): {len(m) * 4 - len(bad)} / {len(m) * 4} TRUE; {"HOLDS" if not bad else "DOES NOT HOLD"}')
for x in bad: print('  ' + x)
print('\nP4 SoupX marker-guided rho below the anchor at w_cell < 0.5, above at w_cell > 0.5 (unit by unit):')
p4 = True
for sc in MM:
    rs = [r for r in m if r['scenario'] == sc]
    w = w_of(sc); want = 'below' if w < 0.5 else 'above'
    fail = [tag(r) for r in rs if r['soupx_hb_ok'] != 'TRUE' or anc[tag(r)]['soupx_hb_ok'] != 'TRUE']
    d = [(tag(r), num(r['soupx_hb_rho']) - num(anc[tag(r)]['soupx_hb_rho'])) for r in rs if tag(r) not in fail]
    wrong = [(t, x) for t, x in d if not (x < 0 if w < 0.5 else x > 0)]
    p4 &= not wrong and not fail
    print(f'  {sc} ({want}): {len(d) - len(wrong)} / {len(rs)} as predicted; mm - anchor {rng([x for _, x in d], "%+.4f")}'
          + (f'; not as predicted: {", ".join(f"{t} {x:+.5f}" for t, x in wrong)}' if wrong else '')
          + (f'; no rho (tool failure, not assessable): {", ".join(fail)}' if fail else ''))
print(f'  P4 overall: {"HOLDS" if p4 else "DOES NOT HOLD (or not assessable in failed units; see above)"}')

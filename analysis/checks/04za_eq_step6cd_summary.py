# Phase 4b step 6c + 6d summary (equal contamination: 7 atlas methods, 77
# units; FastCAR 3 variants, 77 units each): per-unit CSVs + runner step
# summaries -> outcomes / failures / rho or genes corrected / time / memory,
# per scenario family (eq_c6_f0.05 seeds 1-5 by group, eq_null_c6_f0.05,
# null_f0). Descriptive only; scoring is step 8.
# Plain Python 3 (standard library only; reads text files, no R).
# Run from the project root:
#   python3 analysis/checks/04za_eq_step6cd_summary.py > results/04b_eq/step6cd_summary.txt
import csv, glob, re, statistics as st, collections as C

SCEN = ['eq_c6_f0.05', 'eq_null_c6_f0.05', 'null_f0']
VARS = ['primary', 'secondary', 'recommended']

def read_rows(pattern):
    rows = []
    for f in sorted(glob.glob(pattern)):
        if f.endswith('_profile.csv'): continue
        with open(f) as h:
            r = list(csv.DictReader(h)); assert len(r) == 1, f; rows.append(r[0])
    return rows

def read_steps(path, prefix):   # last line per tag wins (a resumed unit's rerun replaces its interrupted line)
    steps, ends = {}, []
    for l in open(path):
        m = re.match(prefix + r'(\S+) exit=(\d+) peak_anon_GiB=([\d.]+) secs=(\d+)', l)
        if m: steps[m[1]] = (int(m[2]), float(m[3]), int(m[4]))
        elif l.startswith(('ALL STEPS DONE', 'STOPPED')) or 'MEMCAP' in l: ends.append(l.strip())
    return steps, ends

def num(x): return None if x in ('NA', '') else float(x)
def rng(v, f='%.3f'):
    v = [x for x in v if x is not None]
    return f'{f % min(v)} / {f % st.median(v)} / {f % max(v)} (n {len(v)})' if v else '- (n 0)'
def fam(r): return r['scenario'] + (f" group {r['group']}" if r['scenario'] == 'eq_c6_f0.05' else '')
FAMS = ['eq_c6_f0.05 group A', 'eq_c6_f0.05 group B', 'eq_null_c6_f0.05', 'null_f0']
def tag(r): return f"s{r['seed']}_{r['scenario']}_{r['sample']}"

# ---- 6c: atlas methods ------------------------------------------------------
print('=== Step 6c: 7 atlas methods (results/04_methods, eq scenarios) ===')
m = [r for s in SCEN for r in read_rows(f'results/04_methods/seed*/{s}/sample*.csv')]
steps, ends = read_steps('results/04b_eq/logs/6c/steps_summary.txt', 'meth_')
print(f'units with CSV {len(m)} / 77; runner lines {len(steps)}; exits {dict(C.Counter(e for e, _, _ in steps.values()))}; end lines {ends}')
print('units per family:', dict(C.Counter(fam(r) for r in m)))
tools = [('OSCA range', 'osca_ok', None), ('SoupX automatic', 'soupx_ok', 'soupx_rho'),
         ('SoupX marker-guided', 'soupx_hb_ok', 'soupx_hb_rho'), ('DecontX', 'decontx_ok', 'decontx_rho')]
print('\nTool | ok | failed | failed units')
for name, ok, _ in tools:
    bad = [tag(r) for r in m if r[ok] != 'TRUE']
    print(f'{name} | {len(m) - len(bad)} | {len(bad)} | {", ".join(bad) or "-"}')
print('(none, OSCA 10% filter, OSCA control-gene filter and OSCA subtraction need only the OSCA range.)')
print('\nRho min / median / max by family:')
for name, ok, col in tools[1:]:
    print(f'  {name}:')
    for fm in FAMS:
        print(f'    {fm}: {rng([num(r[col]) for r in m if fam(r) == fm and r[ok] == "TRUE"])}')
print('\nRho, group B mean - group A mean per seed s1-s5 (eq_c6_f0.05; equal contamination, so expected near 0):')
for label, keep in [('all samples', lambda r: True), ('without pool 24 (33-35)', lambda r: r['sample'] not in ('33', '34', '35'))]:
    print(f'  {label}:')
    for name, ok, col in tools[1:]:
        d = []
        for sd in '12345':
            g = {k: [num(r[col]) for r in m if r['scenario'] == 'eq_c6_f0.05' and r['seed'] == sd and r['group'] == k and r[ok] == 'TRUE' and keep(r)] for k in 'AB'}
            d.append(st.mean(g['B']) - st.mean(g['A']) if g['A'] and g['B'] else None)
        print(f'    {name}: ' + ' / '.join('NA' if x is None else f'{x:+.4f}' for x in d))
print('Per-sample rho range over seeds (eq_c6_f0.05; the added layer is per sample, the same in every seed):')
for name, ok, col in tools[1:]:
    per = C.defaultdict(list)
    for r in m:
        if r['scenario'] == 'eq_c6_f0.05' and r[ok] == 'TRUE': per[int(r['sample'])].append(num(r[col]))
    print(f'  {name}: ' + '; '.join(f'{s} {min(v):.3f}-{max(v):.3f}' for s, v in sorted(per.items())))
above = [(tag(r), r['values_above_input'], r['decontx_values_above_input']) for r in m
         if num(r['values_above_input']) or num(r['decontx_values_above_input'])]
print(f'\nUnits with corrected values above input (SoupX or DecontX): {len(above)} {above or ""}')
print('SoupX fraction of counts removed:', rng([num(r['frac_counts_removed']) for r in m]))
print('DecontX fraction removed:', rng([num(r['decontx_frac_removed']) for r in m]))
sec = [s for _, _, s in steps.values()]; pk = [p for _, p, _ in steps.values()]
mx = max(steps, key=lambda t: steps[t][1]) if steps else '-'
print(f'\nTime (runner s): {rng(sec, "%d")}; total {sum(sec) / 3600:.2f} h')
print(f'Peak anon GiB: {rng(pk, "%.2f")}; max unit {mx}')

# ---- 6d: FastCAR ------------------------------------------------------------
print('\n=== Step 6d: FastCAR, 3 variants (results/04b_fastcar, eq scenarios) ===')
steps, ends = read_steps('results/04b_eq/logs/6d/steps_summary.txt', 'fc_')
print(f'runner lines {len(steps)} / 231; exits {dict(C.Counter(e for e, _, _ in steps.values()))}; end lines {ends}')
for v in VARS:
    f = [r for s in SCEN for r in read_rows(f'results/04b_fastcar/{v}/seed*/{s}/sample*.csv')]
    st_v = {t: x for t, x in steps.items() if t.startswith(v + '_')}
    print(f'\n--- {v}: units with CSV {len(f)} / 77 ---')
    print('outcomes:', dict(C.Counter(r['outcome'] for r in f)), '| ok FALSE:', sum(r['ok'] != 'TRUE' for r in f),
          '| fallback TRUE:', sum(r['fallback'] == 'TRUE' for r in f))
    for oc in sorted(set(r['outcome'] for r in f) - {'completed'}):
        print(f'  {oc}: {", ".join(tag(r) for r in f if r["outcome"] == oc)}')
    zero = [tag(r) for r in f if r['outcome'] == 'completed' and num(r['genes_corrected']) == 0]
    if zero: print(f'  outcome "completed" but 0 genes (unexpected): {", ".join(zero)}')
    print('genes corrected min / median / max by family:')
    for fm in FAMS:
        print(f'  {fm}: {rng([num(r["genes_corrected"]) for r in f if fam(r) == fm], "%d")}')
    print('counts removed (M) by family:')
    for fm in FAMS:
        print(f'  {fm}: {rng([num(r["counts_removed"]) / 1e6 if num(r["counts_removed"]) is not None else None for r in f if fam(r) == fm], "%.2f")}')
    if v == 'recommended':
        print('cutoffs:', ', '.join(f'{k} x {n}' for k, n in C.Counter(r['cutoff'] for r in f).most_common()))
    big = [f'{tag(r)} ({r["genes_corrected"]})' for r in f if (num(r['genes_corrected']) or 0) > 1000]
    print(f'units with > 1,000 genes corrected: {len(big)} {", ".join(big)}')
    sec = [s for _, _, s in st_v.values()]; pk = [p for _, p, _ in st_v.values()]
    mx = max(st_v, key=lambda t: st_v[t][1]) if st_v else '-'
    print(f'time (runner s): {rng(sec, "%d")}; total {sum(sec) / 3600:.2f} h; R total_s: {rng([num(r["total_s"]) for r in f], "%.0f")}')
    print(f'peak anon GiB: {rng(pk, "%.2f")}; max unit {mx}')

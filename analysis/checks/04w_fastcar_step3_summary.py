# Phase 4b step 3 summary (FastCAR grid 3a + 3b, oracle demonstration 3c):
# per-unit outcome CSVs + runner step summaries -> outcome / failure /
# genes-corrected / cutoff / time / memory tables and the > 1,000-genes list.
# Plain Python 3 (standard library only; reads text files, no R).
# Run from the project root:
#   python3 analysis/checks/04w_fastcar_step3_summary.py > results/04b_fastcar/step3_summary.txt
import csv, glob, re, statistics as st, collections as C, os
os.chdir("results/04b_fastcar")
rows=[]
for f in glob.glob('*/seed*/*/sample*.csv'):
    if f.endswith('_profile.csv'): continue
    with open(f) as h:
        r=list(csv.DictReader(h)); assert len(r)==1; rows.append(r[0])
steps={}
for s in ['3a','3b','3c']:
    for l in open(f'logs/{s}/steps_summary.txt'):
        m=re.match(r'fc_(\w+?)_s(\d)_(\S+)_(\d+) exit=(\d+) peak_anon_GiB=([\d.]+) secs=(\d+)',l)
        if m: steps[(m[1],m[2],m[3],m[4])]=(int(m[5]),float(m[6]),int(m[7]))
print('rows',len(rows),'steps',len(steps))
V=['primary','secondary','recommended','oracle_informed']
def num(x): return None if x in ('NA','') else float(x)
for v in V:
    R=[r for r in rows if r['variant']==v]
    print('\n==',v,'units',len(R), 'seeds',sorted(set(r['seed'] for r in R)))
    oc=C.Counter((r['outcome'],r['fallback']) for r in R); print(' outcome x fallback',dict(oc))
    print(' ok',C.Counter(r['ok'] for r in R),' errors',set(r['error'] for r in R))
    for s in sorted(set(r['seed'] for r in R)):
        Rs=[r for r in R if r['seed']==s]; print('  seed',s,len(Rs),dict(C.Counter(r['outcome'] for r in Rs)))
    g=[num(r['genes_corrected']) for r in R if num(r['genes_corrected']) is not None]
    print(' genes min/med/max n',min(g),st.median(g),max(g),len(g))
    gs={}
    for s in sorted(set(r['seed'] for r in R)):
        gg=[num(r['genes_corrected']) for r in R if r['seed']==s and num(r['genes_corrected']) is not None]
        gs[s]=(min(gg),st.median(gg),max(gg),len(gg))
    print(' genes per seed',gs)
    cut=C.Counter(r['cutoff'] for r in R); print(' cutoffs',dict(sorted(cut.items(),key=lambda x:int(x[0]))))
    if v=='recommended':
        nonfb=[r for r in R if r['fallback']=='FALSE']
        print(' non-fallback units',len(nonfb),'at 500',sum(r['cutoff']=='500' for r in nonfb))
        for s in sorted(set(r['seed'] for r in R)):
            Rs=[r for r in R if r['seed']==s]
            print('  seed',s,'fallback',sum(r['fallback']=='TRUE' for r in Rs),'at500',sum(r['cutoff']=='500' for r in Rs),'n',len(Rs))
    else:
        print(' fallback',C.Counter(r['fallback'] for r in R))
    # failures per scenario x seed
    fail=[r for r in R if r['outcome'] not in ('completed',)]
    tab=C.defaultdict(list)
    for r in fail: tab[(r['outcome'],r['scenario'],r['seed'])].append(r['sample'])
    for k in sorted(tab): print('  ',k,sorted(tab[k],key=int))
    T=[steps[(v,r['seed'],r['scenario'],r['sample'])] for r in R]
    assert all(t[0]==0 for t in T)
    secs=[t[2] for t in T]; pk=[t[1] for t in T]
    print(' secs min/med/max total_h',min(secs),st.median(secs),max(secs),round(sum(secs)/3600,2),' peak min/med/max',min(pk),st.median(pk),max(pk))
    mx=max(T,key=lambda t:t[1]); print(' max peak unit',[k for k,t in steps.items() if k[0]==v and t==mx])
print('\n>1000 genes:')
for r in sorted(rows,key=lambda r:(r['variant'],int(r['seed']),r['scenario'],int(r['sample']))):
    g=num(r['genes_corrected'])
    if g is not None and g>1000 and r['variant']!='oracle_informed':
        print(r['variant'],r['seed'],r['scenario'],r['sample'],r['group'],'cutoff',r['cutoff'],'genes',int(g),'counts',r['counts_removed'],'bc',r['bc_in_range'],'umis',r['umis_in_range'])
print('\n=== extra')
SC=['f0','c1_f0.02','c1_f0.05','c1_f0.10','c6_f0.02','c6_f0.05','c6_f0.10','c6_f0.20']
for v in ['secondary','recommended']:
    for oc in ['range too small','completed, 0 genes corrected']:
        print(v,oc)
        for sc in SC:
            print('  %-9s'%sc,[sum(1 for r in rows if r['variant']==v and r['scenario']==sc and r['seed']==s and r['outcome']==oc) for s in '12345'],
                  'units',[sum(1 for r in rows if r['variant']==v and r['scenario']==sc and r['seed']==s) for s in '12345'])
for v in V:
    R=[r for r in rows if r['variant']==v and num(r['genes_corrected']) is not None]
    for lab,sub in [('f0',[r for r in R if r['scenario']=='f0']),('grpA f>0',[r for r in R if r['scenario']!='f0' and r['group']=='A']),('grpB f>0',[r for r in R if r['scenario']!='f0' and r['group']=='B'])]:
        if sub: g=[num(r['genes_corrected']) for r in sub]; print(v,lab,len(sub),min(g),st.median(g),max(g),'>1000:',sum(x>1000 for x in g))
# per scenario medians group B
for v in ['primary','recommended','secondary']:
    print(v,'groupB median genes by scenario',{sc:st.median([num(r['genes_corrected']) for r in rows if r['variant']==v and r['scenario']==sc and r['group']=='B' and num(r['genes_corrected']) is not None] or [float('nan')]) for sc in SC})
# oracle vs primary seed1 same units
O=[r for r in rows if r['variant']=='oracle_informed']
for sc in ['f0','c6_f0.02','c6_f0.05','c6_f0.10','c6_f0.20']:
    o=[r for r in O if r['scenario']==sc]
    def g(v,r): 
        x=[q for q in rows if q['variant']==v and q['seed']=='1' and q['scenario']==sc and q['sample']==r['sample']][0]; return num(x['genes_corrected'])
    print(sc,len(o),'oracle cutoff',min(int(r['cutoff']) for r in o),max(int(r['cutoff']) for r in o),'genes',[int(num(r['genes_corrected'])) for r in o],'primary',[int(g('primary',r)) for r in o],'ratio min', round(min(num(r['genes_corrected'])/g('primary',r) for r in o),1),'max',round(max(num(r['genes_corrected'])/g('primary',r) for r in o),1), 'counts removed max %.1fM'%(max(num(r['counts_removed']) for r in o)/1e6))
# recommended grid-bound check all seeds
nd=0;uniq=0;n=0
for r in rows:
    if r['variant']=='recommended' and r['cutoff']=='500':
        p=f"recommended/seed{r['seed']}/{r['scenario']}/sample{r['sample']}_profile.csv"
        P=list(csv.DictReader(open(p))); gc=[float(x['genesContaminating']) for x in P]; cv=[x['cutoffValue'] for x in P]
        assert cv[-1]=='500'
        n+=1; nd+= all(a<=b for a,b in zip(gc,gc[1:])); uniq+= gc[-2]<gc[-1]
print('rec at 500: n',n,'nondecreasing',nd,'still rising at 490->500',uniq)

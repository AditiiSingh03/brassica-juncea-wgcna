# =====================================================================
# STEP 3: Pathway mapping of WGCNA modules using ARABIDOPSIS as background
#   (a) B. juncea gene -> Arabidopsis ortholog (Ensembl Plants BioMart;
#       fallback: g:Profiler g:Orth)
#   (b) GO (BP/MF/CC) + KEGG enrichment per module with g:Profiler
#       organism = Arabidopsis thaliana, multiple-testing = g:SCS, p<0.05
# Run in Colab (needs internet) AFTER Step 2. Takes ~2-5 min.
# =====================================================================
import subprocess, sys
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'gprofiler-official'])

import io, re, time
import numpy as np
import pandas as pd
import requests
import matplotlib.pyplot as plt

BASE = '/content/drive/MyDrive/B_juncea_Final_Project/'
W2   = BASE + '07_WGCNA_Batch2_salmon/'
OUT  = BASE + '08_Pathway_Mapping/'
import os; os.makedirs(OUT, exist_ok=True)

# ---------------- 1. Module membership from Step 2 -------------------
genes = pd.read_excel(W2 + 'WGCNA_Batch2_modules.xlsx', sheet_name='All_genes')
genes['gene_id'] = genes['gene_id'].astype(str).str.replace(r'^gene:', '', regex=True)
expressed = pd.read_csv(W2 + 'batch2_log2_normalised_expression.csv', index_col=0).index.astype(str)
print('Network genes:', len(genes), '| expressed genes:', len(expressed))
print(genes['module'].value_counts().to_string())

# ---------------- 2. Ortholog mapping --------------------------------
MART = 'https://plants.ensembl.org/biomart/martservice'

def biomart_orthologs():
    ds = pd.read_csv(io.StringIO(requests.get(MART, params={'type': 'datasets', 'mart': 'plants_mart'},
                                              timeout=120).text), sep='\t', header=None)
    name = [d for d in ds[1].astype(str) if d.startswith('bjuncea')][0]
    at = pd.read_csv(io.StringIO(requests.get(MART, params={'type': 'attributes', 'dataset': name},
                                              timeout=120).text), sep='\t', header=None)
    at_names = at[0].astype(str)
    pref = [a for a in at_names if a.startswith('athaliana') and a.endswith('homolog_ensembl_gene')][0]
    stem = pref.replace('_ensembl_gene', '')
    want = ['ensembl_gene_id', pref, stem + '_orthology_type', stem + '_perc_id']
    want = [w for w in want if w in set(at_names)]
    xml = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
           '<Query virtualSchemaName="plants_mart" formatter="TSV" header="1" uniqueRows="1">'
           f'<Dataset name="{name}" interface="default">' +
           ''.join(f'<Attribute name="{w}"/>' for w in want) + '</Dataset></Query>')
    txt = requests.get(MART, params={'query': xml}, timeout=600).text
    df = pd.read_csv(io.StringIO(txt), sep='\t')
    df.columns = ['bju_gene', 'AGI', 'orthology_type', 'perc_id'][:df.shape[1]]
    print(f'BioMart dataset: {name} | rows: {len(df)}')
    return df, f'Ensembl Plants BioMart ({name})'

def gorth_orthologs(ids):
    from gprofiler import GProfiler
    gp = GProfiler(return_dataframe=True)
    rows = []
    for i in range(0, len(ids), 2000):
        r = gp.orth(organism='bjuncea', query=list(ids[i:i+2000]), target='athaliana')
        rows.append(r)
    df = pd.concat(rows)
    df = df.rename(columns={'incoming': 'bju_gene', 'converted': 'AGI'})
    df['orthology_type'] = 'g:Orth'; df['perc_id'] = np.nan
    return df[['bju_gene', 'AGI', 'orthology_type', 'perc_id']], 'g:Profiler g:Orth'

orth, orth_source = None, None
try:
    orth, orth_source = biomart_orthologs()
except Exception as e:
    print('BioMart failed:', e, '-> trying g:Orth')
if orth is not None:   # how many NETWORK genes are found in the BioMart table?
    print('Network genes present in BioMart table:', round(genes.gene_id.isin(orth['bju_gene']).mean(), 3))
if orth is None or genes.gene_id.isin(orth['bju_gene']).mean() < 0.3:
    try:
        orth, orth_source = gorth_orthologs(pd.Index(expressed))
    except Exception as e:
        raise SystemExit(f'Both ortholog routes failed ({e}). Send me this error.')

orth = orth.dropna(subset=['AGI'])
orth = orth[orth['AGI'].astype(str).str.match(r'^AT[1-5MC]G\d{5}$', case=False)]
orth['AGI'] = orth['AGI'].str.upper()
orth['perc_id'] = pd.to_numeric(orth['perc_id'], errors='coerce').fillna(0)
best = (orth.sort_values('perc_id', ascending=False)
            .drop_duplicates('bju_gene')[['bju_gene', 'AGI', 'orthology_type', 'perc_id']])
print('Ortholog source:', orth_source)

genes = genes.merge(best, left_on='gene_id', right_on='bju_gene', how='left').drop(columns='bju_gene')
cov = genes.groupby('module')['AGI'].apply(lambda s: s.notna().mean()).round(3)
print('\nFraction of module genes with an Arabidopsis ortholog:'); print(cov.to_string())
print('Overall:', round(genes.AGI.notna().mean(), 3))
genes.to_csv(OUT + 'module_genes_with_Arabidopsis_orthologs.csv', index=False)

# AGI lists per module (unique; several B. juncea copies collapse to one AGI)
mods = [m for m in genes.module.value_counts().index if m != 'grey']
queries = {m: sorted(genes.loc[(genes.module == m) & genes.AGI.notna(), 'AGI'].unique()) for m in mods}
for m, q in queries.items():
    pd.Series(q).to_csv(OUT + f'AGI_{m}.txt', index=False, header=False)
bg = sorted(best.loc[best.bju_gene.isin(expressed), 'AGI'].unique())
pd.Series(bg).to_csv(OUT + 'AGI_background_expressed_genes.txt', index=False, header=False)
print({m: len(q) for m, q in queries.items()})

# ---------------- 3. Enrichment (g:Profiler, Arabidopsis genome) ------
from gprofiler import GProfiler
gp = GProfiler(return_dataframe=True)
res = gp.profile(organism='athaliana', query=queries,
                 sources=['GO:BP', 'GO:MF', 'GO:CC', 'KEGG'],
                 user_threshold=0.05, significance_threshold_method='g_SCS',
                 no_evidences=False, domain_scope='annotated')
res = res.rename(columns={'query': 'module'})
res['minus_log10_p'] = -np.log10(res['p_value'])
res['gene_ratio'] = res['intersection_size'] / res['query_size']
if 'intersections' in res.columns:
    res['genes_AGI'] = res['intersections'].apply(lambda x: ','.join(x) if isinstance(x, list) else x)
keep = ['module', 'source', 'native', 'name', 'p_value', 'minus_log10_p', 'term_size',
        'query_size', 'intersection_size', 'gene_ratio', 'genes_AGI']
res = res[[c for c in keep if c in res.columns]].sort_values(['module', 'p_value'])
res.to_csv(OUT + 'enrichment_all_modules.csv', index=False)

# ---------------- 4. Summary table + Excel ----------------------------
summ = pd.read_excel(W2 + 'WGCNA_Batch2_modules.xlsx', sheet_name='Summary')
top_rows = []
for m in mods:
    r = res[res.module == m]
    bp = r[r.source == 'GO:BP'].head(5)['name'].tolist()
    kg = r[r.source == 'KEGG'].head(3)['name'].tolist()
    top_rows.append(dict(module=m, n_AGI=len(queries[m]), n_sig_terms=len(r),
                         top_GO_BP='; '.join(bp), top_KEGG='; '.join(kg)))
top = summ.merge(pd.DataFrame(top_rows), on='module', how='right')
with pd.ExcelWriter(OUT + 'Pathway_mapping_results.xlsx') as xw:
    top.to_excel(xw, sheet_name='Module_function_summary', index=False)
    res.to_excel(xw, sheet_name='All_enrichment', index=False)
    for m in mods:
        res[res.module == m].to_excel(xw, sheet_name=m[:31], index=False)

# ---------------- 5. Dot plot: top GO:BP / KEGG per module ------------
plot = (res[res.source.isin(['GO:BP', 'KEGG'])].groupby('module').head(4).copy())
if len(plot):
    plot['label'] = plot['name'].str.slice(0, 55) + ' [' + plot['source'] + ']'
    order_m = [m for m in mods if m in plot.module.values]
    plot['module'] = pd.Categorical(plot['module'], order_m, ordered=True)
    plot = plot.sort_values(['module', 'p_value'])
    labels = list(dict.fromkeys(plot['label']))
    y = {l: i for i, l in enumerate(labels)}; x = {m: i for i, m in enumerate(order_m)}
    fig, ax = plt.subplots(figsize=(1.0 * len(order_m) + 7, 0.32 * len(labels) + 2), dpi=200)
    sc = ax.scatter([x[m] for m in plot.module], [y[l] for l in plot.label],
                    s=plot.gene_ratio * 900 + 15, c=plot.minus_log10_p, cmap='viridis')
    ax.set_xticks(range(len(order_m))); ax.set_xticklabels(order_m, rotation=45, ha='right')
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=7)
    ax.invert_yaxis(); plt.colorbar(sc, label='-log10(adj. p)')
    ax.set_title('Top enriched GO BP / KEGG terms per module (Arabidopsis background)', fontweight='bold')
    plt.tight_layout(); plt.savefig(OUT + 'Fig5_enrichment_dotplot.png', bbox_inches='tight'); plt.show()

pd.set_option('display.max_colwidth', 120)
print('\n================ MODULE FUNCTION SUMMARY ================')
print(pd.DataFrame(top_rows).to_string(index=False))
print('\nOrtholog source:', orth_source)
print('All outputs saved in:', OUT)

# =====================================================================
# STEP 4: Hub genes of key modules + Arabidopsis gene names/descriptions
#         and a compact enrichment table for the paper.
# Run in Colab after Step 3 (needs internet, ~1-2 min).
# Output: 08_Pathway_Mapping/Paper_tables.xlsx  (upload this to Claude)
# =====================================================================
import subprocess, sys
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'gprofiler-official'])
import numpy as np, pandas as pd
from gprofiler import GProfiler

BASE = '/content/drive/MyDrive/B_juncea_Final_Project/'
W2, PM = BASE + '07_WGCNA_Batch2_salmon/', BASE + '08_Pathway_Mapping/'
TOP_N = 15                                   # hubs listed per module

genes = pd.read_csv(PM + 'module_genes_with_Arabidopsis_orthologs.csv')
enr   = pd.read_csv(PM + 'enrichment_all_modules.csv')
summ  = pd.read_excel(W2 + 'WGCNA_Batch2_modules.xlsx', sheet_name='Summary')
mods  = [m for m in summ['module'] if not str(m).startswith('grey')]

# ---- 1. hub genes: highest module membership (kME) within each module
hubs = (genes[genes.module.isin(mods)]
        .sort_values(['module', 'kME_own'], ascending=[True, False])
        .groupby('module').head(TOP_N).copy())

# ---- 2. Arabidopsis gene symbol + description (g:Profiler g:Convert)
agis = sorted(hubs['AGI'].dropna().unique())
ann = pd.DataFrame(columns=['AGI', 'AT_symbol', 'AT_description'])
if agis:
    gp = GProfiler(return_dataframe=True)
    c = gp.convert(organism='athaliana', query=agis, target_namespace='ENSG')
    c = c.rename(columns={'incoming': 'AGI', 'name': 'AT_symbol', 'description': 'AT_description'})
    c['AT_description'] = c['AT_description'].astype(str).str.replace(r'\s*\[Source:.*', '', regex=True)
    ann = c[['AGI', 'AT_symbol', 'AT_description']].drop_duplicates('AGI')
hubs = hubs.merge(ann, on='AGI', how='left')
cols = ['module', 'gene_id', 'AGI', 'AT_symbol', 'AT_description', 'kME_own',
        'kWithin_scaled', 'is_hub', 'GS_Stage', 'GS_Cultivar']
hubs = hubs[[c for c in cols if c in hubs.columns]]

# ---- 3. compact enrichment: top 10 terms per module per source
top_enr = (enr.sort_values(['module', 'source', 'p_value'])
              .groupby(['module', 'source']).head(10))
keep = ['module', 'source', 'native', 'name', 'p_value', 'term_size',
        'query_size', 'intersection_size', 'gene_ratio']
top_enr = top_enr[[c for c in keep if c in top_enr.columns]]

# ---- 4. module overview for the paper
cov = genes.groupby('module')['AGI'].apply(lambda s: round(s.notna().mean(), 3)).rename('ortholog_fraction')
nsig = enr.groupby('module').size().rename('n_sig_terms')
over = summ.merge(cov, left_on='module', right_index=True, how='left') \
           .merge(nsig, left_on='module', right_index=True, how='left')

with pd.ExcelWriter(PM + 'Paper_tables.xlsx') as xw:
    over.to_excel(xw, sheet_name='Module_overview', index=False)
    hubs.to_excel(xw, sheet_name='Hub_genes', index=False)
    top_enr.to_excel(xw, sheet_name='Top_enrichment', index=False)

pd.set_option('display.width', 250, 'display.max_colwidth', 60)
print(over.to_string(index=False))
print('\nHub genes with Arabidopsis names:', hubs['AT_symbol'].notna().sum(), '/', len(hubs))
print('\nSaved:', PM + 'Paper_tables.xlsx')

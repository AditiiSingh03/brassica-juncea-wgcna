# =====================================================================
# STEP 2: Proper WGCNA on Batch 2 (PRJNA824648) – B. juncea seed development
#   2 cultivars: E = Early Heera2 (small seed), P = Pusajaikisan (bold seed)
#   3 stages   : 15, 30, 45   |  individual replicates (NOT averaged)
#
# Pipeline (follows Langfelder & Horvath 2008 WGCNA logic):
#   filter low counts -> median-of-ratios normalisation -> log2
#   -> top variable genes -> soft-threshold (scale-free fit)
#   -> SIGNED adjacency -> TOM -> average-linkage tree
#   -> dynamic tree cut -> eigengenes (PC1) -> merge similar modules
#   -> module-trait correlation -> kME / hub genes
#
# Colab: run in a new cell AFTER mounting Drive. Takes ~5-15 min.
# =====================================================================
import subprocess, sys
subprocess.run([sys.executable, '-m', 'pip', 'install', '-q', 'dynamicTreeCut'])

import os, re, json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats
from scipy.cluster.hierarchy import linkage, fcluster, dendrogram
from scipy.spatial.distance import squareform

# ----------------------------- SETTINGS ------------------------------
BASE    = '/content/drive/MyDrive/B_juncea_Final_Project/'
OUT     = BASE + '07_WGCNA_Batch2_salmon/'
N_GENES        = 10000   # most variable genes used for the network
MIN_MODULE     = 30      # minimum genes per module
DEEP_SPLIT     = 2       # dynamic tree cut sensitivity (0-4)
MERGE_CUT      = 0.25    # merge modules whose eigengenes correlate > 0.75
R2_TARGET      = 0.80    # scale-free fit target
os.makedirs(OUT, exist_ok=True)
log = {}

# ------------------- 1. Load Batch 2 raw counts (Salmon, gene level) --
SALMON_COUNTS = BASE + '06_Count_Matrix/batch2_salmon_gene_counts.csv'
if os.path.exists(SALMON_COUNTS):            # Step 2a output (correct annotation)
    counts = pd.read_csv(SALMON_COUNTS, index_col=0)
    print('Using Salmon counts (Ensembl ASM1870372v1):', SALMON_COUNTS)
else:
    raise SystemExit('Run step2a_salmon_requant_batch2.py first (old StringTie counts '
                     'used a GFF from a different genome assembly).')
counts.index = counts.index.astype(str).str.replace(r'^gene:', '', regex=True)
counts = counts[sorted(counts.columns)]
counts = counts.groupby(level=0).sum()                     # safety: unique IDs

meta = pd.DataFrame(index=counts.columns)
meta['Cultivar'] = ['PJK_bold' if s.startswith('P') else 'EH2_small' for s in meta.index]
meta['Stage']    = [int(re.search(r'(\d+)', s).group(1)) for s in meta.index]
meta['Group']    = [re.sub(r'-[A-C]$', '', s) for s in meta.index]
print('Batch 2 samples:', len(meta)); print(meta['Group'].value_counts().sort_index().to_string())
meta.to_csv(OUT + 'sample_metadata.csv')

# ------------------- 2. Filter + normalise ---------------------------
lib = counts.sum(axis=0)
cpm = counts / lib * 1e6
keep = (cpm >= 1).sum(axis=1) >= 3                              # CPM>=1 in >=3 samples
counts_f = counts[keep]
# DESeq2-style median-of-ratios size factors
log_geo = np.log(counts_f.replace(0, np.nan)).mean(axis=1)
ok = np.isfinite(log_geo)
sf = np.exp((np.log(counts_f[ok].replace(0, np.nan)).sub(log_geo[ok], axis=0)).median(axis=0))
norm = counts_f / sf
logexp = np.log2(norm + 1)
logexp.to_csv(OUT + 'batch2_log2_normalised_expression.csv')
print(f'Genes after expression filter: {keep.sum()} / {len(keep)}')
log.update(genes_total=int(len(keep)), genes_expressed=int(keep.sum()),
           size_factors=sf.round(3).to_dict())

# ------------------- 3. Sample QC (PCA + clustering) -----------------
X = logexp.sub(logexp.mean(axis=1), axis=0).T.values
U, S, Vt = np.linalg.svd(X, full_matrices=False)
pcs = U[:, :2] * S[:2]; var_exp = S**2 / (S**2).sum()
fig, ax = plt.subplots(1, 2, figsize=(13, 5), dpi=200)
pal = {'EH2_small': '#2a78b5', 'PJK_bold': '#d1495b'}
mk = {15: 'o', 30: 's', 45: '^'}
for s, (x, y) in zip(meta.index, pcs):
    ax[0].scatter(x, y, c=pal[meta.loc[s, 'Cultivar']], marker=mk[meta.loc[s, 'Stage']], s=70)
    ax[0].annotate(s, (x, y), fontsize=7, xytext=(3, 3), textcoords='offset points')
ax[0].set_xlabel(f'PC1 ({var_exp[0]*100:.1f}%)'); ax[0].set_ylabel(f'PC2 ({var_exp[1]*100:.1f}%)')
ax[0].set_title('PCA of samples (colour = cultivar, shape = stage)')
dendrogram(linkage(X, 'average'), labels=list(meta.index), ax=ax[1], leaf_rotation=90)
ax[1].set_title('Sample clustering (outlier check)')
plt.tight_layout(); plt.savefig(OUT + 'Fig1_sample_PCA_clustering.png', bbox_inches='tight'); plt.show()

# ------------------- 4. Select genes for network ---------------------
n_use = min(N_GENES, logexp.shape[0])
top = logexp.var(axis=1).nlargest(n_use).index
datExpr = logexp.loc[top].T                                 # samples x genes
print(f'Genes used for network: {n_use}')

# ------------------- 5. Soft threshold (signed network) --------------
cor = np.corrcoef(datExpr.values.T).astype(np.float32)
np.nan_to_num(cor, copy=False)
base_sim = (1 + cor) / 2                                     # signed similarity
powers = list(range(1, 11)) + list(range(12, 31, 2))
rows = []
for b in powers:
    A = base_sim ** b; np.fill_diagonal(A, 0)
    k = A.sum(1)
    hist, edges = np.histogram(k, bins=10)
    mids = (edges[:-1] + edges[1:]) / 2
    pk = hist / hist.sum(); m = pk > 0
    slope, inter, r, _, _ = stats.linregress(np.log10(mids[m]), np.log10(pk[m]))
    rows.append(dict(power=b, SFT_R2=-np.sign(slope) * r**2, slope=slope,
                     mean_k=k.mean(), median_k=np.median(k)))
sft = pd.DataFrame(rows); sft.to_csv(OUT + 'soft_threshold_table.csv', index=False)
print(sft.round(3).to_string(index=False))
good = sft[(sft.SFT_R2 >= R2_TARGET) & (sft.slope < 0)]
if len(good):
    BETA = int(good.power.iloc[0]); beta_note = f'lowest power with signed R2 >= {R2_TARGET}'
else:
    BETA = 18; beta_note = 'no power reached R2 target; WGCNA FAQ default for signed network with <20 samples'
print(f'\n>>> Soft-threshold power beta = {BETA} ({beta_note})')
log.update(beta=BETA, beta_note=beta_note)

fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), dpi=200)
ax[0].plot(sft.power, sft.SFT_R2, 'o-'); ax[0].axhline(R2_TARGET, c='r', ls='--')
ax[0].axvline(BETA, c='grey', ls=':'); ax[0].set_xlabel('Soft-threshold power')
ax[0].set_ylabel('Scale-free fit (signed R²)'); ax[0].set_title('Scale independence')
ax[1].plot(sft.power, sft.mean_k, 'o-'); ax[1].axvline(BETA, c='grey', ls=':')
ax[1].set_xlabel('Soft-threshold power'); ax[1].set_ylabel('Mean connectivity')
ax[1].set_title('Mean connectivity'); ax[1].set_yscale('log')
plt.tight_layout(); plt.savefig(OUT + 'Fig2_soft_threshold.png', bbox_inches='tight'); plt.show()

# ------------------- 6. Adjacency -> TOM ------------------------------
A = base_sim ** BETA; np.fill_diagonal(A, 0); del base_sim
k = A.sum(1)
L = A @ A
TOM = (L + A) / (np.minimum.outer(k, k) + 1 - A); del L
np.fill_diagonal(TOM, 1)
dissTOM = (1 - TOM).astype(np.float64); del TOM
np.fill_diagonal(dissTOM, 0); dissTOM = (dissTOM + dissTOM.T) / 2
geneTree = linkage(squareform(dissTOM, checks=False), method='average')
print('TOM + gene tree done.')

# ------------------- 7. Dynamic tree cut ------------------------------
method = None
try:
    from dynamicTreeCut import cutreeHybrid
    res = cutreeHybrid(geneTree, dissTOM, minClusterSize=MIN_MODULE,
                       deepSplit=DEEP_SPLIT, pamRespectsDendro=False, verbose=0)
    labels = np.asarray(res['labels']).astype(int)
    method = f'dynamic hybrid tree cut (deepSplit={DEEP_SPLIT}, minModuleSize={MIN_MODULE})'
except Exception as e:
    print('dynamicTreeCut not usable (', e, ') -> static cut fallback')
    best = None
    for q in np.linspace(0.90, 0.999, 40):
        h = np.quantile(geneTree[:, 2], q)
        lab = fcluster(geneTree, t=h, criterion='distance')
        sz = pd.Series(lab).value_counts()
        big = sz[sz >= MIN_MODULE]
        score = (len(big), big.sum())
        if best is None or score > best[0]:
            best = (score, lab, h)
    lab, h = best[1], best[2]
    sz = pd.Series(lab).value_counts(); big = sz[sz >= MIN_MODULE].index
    remap = {c: i + 1 for i, c in enumerate(big)}
    labels = np.array([remap.get(l, 0) for l in lab])
    method = f'static tree cut at height {h:.3f} (minModuleSize={MIN_MODULE})'
print('Module detection:', method); log['module_detection'] = method

# ------------------- 8. Eigengenes + merging --------------------------
def eigengenes(expr, labels):
    z = (expr - expr.mean()) / expr.std(ddof=1).replace(0, 1)
    MEs, varexp = {}, {}
    for m in sorted(set(labels) - {0}):
        sub = z.loc[:, labels == m].values
        u, s, vt = np.linalg.svd(sub, full_matrices=False)
        pc1 = u[:, 0] * s[0]
        if np.corrcoef(pc1, sub.mean(1))[0, 1] < 0: pc1 = -pc1   # align sign
        MEs[m] = pc1 / pc1.std(ddof=1); varexp[m] = s[0]**2 / (s**2).sum()
    return pd.DataFrame(MEs, index=expr.index), varexp

while True:
    MEs, _ = eigengenes(datExpr, labels)
    if MEs.shape[1] < 2: break
    mc = MEs.corr().to_numpy(copy=True); np.fill_diagonal(mc, -1)
    i, j = np.unravel_index(mc.argmax(), mc.shape)
    if 1 - mc[i, j] >= MERGE_CUT: break
    a, b = MEs.columns[i], MEs.columns[j]
    labels[labels == b] = a
print('Modules after merging:', len(set(labels) - {0}))

# relabel by size and give standard WGCNA colour names (grey = unassigned)
COLORS = ['turquoise','blue','brown','yellow','green','red','black','pink','magenta',
          'purple','greenyellow','tan','salmon','cyan','midnightblue','lightcyan',
          'grey60','lightgreen','lightyellow','royalblue','darkred','darkgreen',
          'darkturquoise','darkgrey','orange','darkorange','white','skyblue']
sizes = pd.Series(labels[labels > 0]).value_counts()
cmap = {m: COLORS[i] if i < len(COLORS) else f'module{i+1}' for i, m in enumerate(sizes.index)}
cmap[0] = 'grey'
colors = np.array([cmap[l] for l in labels])
MEs, varexp = eigengenes(datExpr, labels)
MEs.columns = ['ME' + cmap[m] for m in MEs.columns]
varexp = {'ME' + cmap[m]: v for m, v in varexp.items()}
MEs.to_csv(OUT + 'module_eigengenes.csv')

# ------------------- 9. Module-trait relationships --------------------
traits = pd.DataFrame(index=meta.index)
traits['Stage (15/30/45)'] = meta.Stage
traits['Cultivar (PJK bold=1)'] = (meta.Cultivar == 'PJK_bold').astype(int)
for g in sorted(meta.Group.unique()):
    traits[g] = (meta.Group == g).astype(int)
traits.to_csv(OUT + 'traits.csv')

mt_r = pd.DataFrame(index=MEs.columns, columns=traits.columns, dtype=float)
mt_p = mt_r.copy()
for me in MEs.columns:
    for t in traits.columns:
        r, p = stats.pearsonr(MEs[me], traits[t]); mt_r.loc[me, t] = r; mt_p.loc[me, t] = p
mt_r.to_csv(OUT + 'module_trait_correlation.csv'); mt_p.to_csv(OUT + 'module_trait_pvalues.csv')

annot = mt_r.round(2).astype(str) + '\n(' + mt_p.map(lambda p: f'{p:.0e}') + ')'
plt.figure(figsize=(1.1 * mt_r.shape[1] + 3, 0.55 * mt_r.shape[0] + 2), dpi=200)
sns.heatmap(mt_r, annot=annot, fmt='', cmap='RdBu_r', vmin=-1, vmax=1,
            annot_kws={'size': 7}, linewidths=.5, cbar_kws={'label': 'Pearson r'})
plt.title('Module–trait relationships (B. juncea seed development)', fontweight='bold')
plt.tight_layout(); plt.savefig(OUT + 'Fig3_module_trait_heatmap.png', bbox_inches='tight'); plt.show()

# eigengene profile across groups (mean of replicates, for interpretation)
order = ['E15', 'E30', 'E45', 'P15', 'P30', 'P45']
prof = MEs.groupby(meta.Group).mean().reindex([o for o in order if o in meta.Group.values])
plt.figure(figsize=(8, 0.45 * MEs.shape[1] + 2), dpi=200)
sns.heatmap(prof.T, cmap='RdBu_r', center=0, linewidths=.5, cbar_kws={'label': 'Eigengene (z)'})
plt.title('Module eigengene profiles across stages'); plt.xlabel('E = Early Heera2 (small), P = Pusajaikisan (bold)')
plt.tight_layout(); plt.savefig(OUT + 'Fig4_eigengene_profiles.png', bbox_inches='tight'); plt.show()

# ------------------- 10. kME, connectivity, gene significance ---------
kWithin = np.zeros(len(labels))
for m in set(labels) - {0}:
    idx = np.where(labels == m)[0]
    kWithin[idx] = A[np.ix_(idx, idx)].sum(1)
kTotal = A.sum(1)
genes = pd.DataFrame({'gene_id': datExpr.columns, 'module': colors,
                      'kTotal': kTotal, 'kWithin': kWithin})
def colcor(M, v):                     # fast correlation of every gene with a vector
    Mz = (M - M.mean(axis=0)) / M.std(axis=0).replace(0, np.nan)
    vz = (v - v.mean()) / v.std()
    return (Mz.mul(vz.values, axis=0)).sum(axis=0).values / (len(v) - 1)
for me in MEs.columns:
    genes['kME_' + me[2:]] = colcor(datExpr, MEs[me])
genes['GS_Stage'] = colcor(datExpr, traits.iloc[:, 0].astype(float))
genes['GS_Cultivar'] = colcor(datExpr, traits.iloc[:, 1].astype(float))
genes['kME_own'] = [genes.loc[i, 'kME_' + c] if c != 'grey' else np.nan
                    for i, c in zip(genes.index, genes.module)]
genes['kWithin_scaled'] = genes.groupby('module')['kWithin'].transform(lambda x: x / x.max())
genes['is_hub'] = (genes.kME_own >= 0.9) & (genes.kWithin_scaled >= 0.5)  # hub definition
genes = genes.sort_values(['module', 'kME_own'], ascending=[True, False])
genes.to_csv(OUT + 'gene_module_membership_all.csv', index=False)

# ------------------- 11. Excel for pathway mapping --------------------
summary = []
for c in sizes.index.map(cmap):
    me = 'ME' + c
    best_t = mt_r.loc[me].abs().idxmax()
    summary.append(dict(module=c, n_genes=int((colors == c).sum()),
                        n_hubs=int(genes[(genes.module == c) & genes.is_hub].shape[0]),
                        var_explained_by_ME=round(varexp[me], 3),
                        r_Stage=round(mt_r.loc[me, traits.columns[0]], 3),
                        p_Stage=mt_p.loc[me, traits.columns[0]],
                        r_Cultivar=round(mt_r.loc[me, traits.columns[1]], 3),
                        p_Cultivar=mt_p.loc[me, traits.columns[1]],
                        strongest_trait=best_t, r_strongest=round(mt_r.loc[me, best_t], 3)))
summary.append(dict(module='grey (unassigned)', n_genes=int((colors == 'grey').sum())))
summary = pd.DataFrame(summary)
with pd.ExcelWriter(OUT + 'WGCNA_Batch2_modules.xlsx') as xw:
    summary.to_excel(xw, sheet_name='Summary', index=False)
    genes.to_excel(xw, sheet_name='All_genes', index=False)
    for c in summary.module:
        if c.startswith('grey'): continue
        cols = ['gene_id', 'kME_own', 'kWithin', 'kWithin_scaled', 'is_hub', 'GS_Stage', 'GS_Cultivar']
        genes[genes.module == c][cols].to_excel(xw, sheet_name=c[:31], index=False)
# plain gene lists for ortholog mapping / ShinyGO
for c in summary.module:
    if not c.startswith('grey'):
        genes.loc[genes.module == c, 'gene_id'].to_csv(OUT + f'genelist_{c}.txt', index=False, header=False)

log.update(n_samples=int(len(meta)), n_network_genes=int(n_use),
           n_modules=int(len(sizes)), n_grey=int((colors == 'grey').sum()),
           module_sizes={cmap[m]: int(v) for m, v in sizes.items()})
json.dump(log, open(OUT + 'run_log.json', 'w'), indent=2, default=str)

print('\n================ RESULT SUMMARY ================')
print(summary.drop(columns=['p_Stage', 'p_Cultivar']).to_string(index=False))
print('\nAll outputs saved in:', OUT)

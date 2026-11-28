# Re-draws Fig. 5 of the paper (selected enriched terms of five key modules).
# Values are the g:SCS-adjusted p-values from 08_Pathway_Mapping/enrichment_all_modules.csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

groups = [
    ('turquoise — increases with stage', [('Lipid metabolic process (BP)', 1.3e-12),
                                          ('Lipid droplet (CC)', 8.7e-12),
                                          ('Fatty acid biosynthesis (KEGG)', 3.1e-7)]),
    ('blue — decreases with stage', [('Response to stress (BP)', 1.0e-12),
                                     ('Carbohydrate metabolic process (BP)', 5.8e-10),
                                     ('Cell wall (CC)', 7.3e-5)]),
    ('brown — low in E45 (small seed, 45 DAP)', [('Cell cycle (BP)', 9.5e-14),
                                                ('Cell division (BP)', 1.6e-9),
                                                ('DNA replication (BP)', 2.0e-5)]),
    ('cyan — low in E45', [('Cell cycle (BP)', 1.9e-3),
                           ('Microtubule-based movement (BP)', 7.5e-3),
                           ('Cell division (BP)', 8.2e-3)]),
    ('yellow — high in PJK (bold seed)', [('Proanthocyanidin biosynthesis (BP)', 9.0e-5),
                                          ('Glutathione metabolism (KEGG)', 7.0e-3),
                                          ('Flavonoid biosynthesis (BP)', 8.1e-3)]),
]

plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 7})
fig, ax = plt.subplots(figsize=(3.5, 4.6), dpi=300)
pos, y, yl, v = 0, [], [], []
for title, items in groups:
    ax.text(0.02, pos, title, transform=ax.get_yaxis_transform(), ha='left', va='center',
            fontsize=7, fontweight='bold', color='#222')
    pos += 1
    for term, p in items:
        y.append(pos); yl.append(term); v.append(-np.log10(p)); pos += 1
    pos += 0.4
ax.barh(y, v, height=0.7, color='#3b6ea8')
for yy, vv in zip(y, v):
    ax.text(vv + 0.2, yy, f'{vv:.1f}', va='center', fontsize=6, color='#333')
ax.set_yticks(y); ax.set_yticklabels(yl); ax.invert_yaxis()
ax.set_xlim(0, max(v) * 1.15)
ax.set_xlabel('$-\\log_{10}$(adjusted $p$), g:Profiler (g:SCS)')
for sp in ['top', 'right']:
    ax.spines[sp].set_visible(False)
ax.tick_params(axis='y', length=0)
plt.tight_layout()
plt.savefig('fig_enrichment.png', bbox_inches='tight')
print('Saved fig_enrichment.png')

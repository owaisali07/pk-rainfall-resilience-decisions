"""Graphical abstract for Paper 18, built only from notebook outputs (no new numbers).
Panels: national SAI 1901-2025 | RRI 2001-2025 map | TOPSIS priority map | allocation comparison."""
import json, os
from pathlib import Path
import numpy as np, pandas as pd, geopandas as gpd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(r'D:/Papers/Paper 18')
OUT = ROOT / ('outputs_dev' if os.environ.get('P18_DEV') == '1' else 'outputs')
DST = (ROOT / '_dev_docs') if os.environ.get('P18_DEV') == '1' else ROOT
K = json.load(open(OUT / 'key_numbers.json', encoding='utf-8'))
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8})
adm2 = gpd.read_file(ROOT / 'data_raw' / 'boundaries' / 'pak_admin2.shp').set_index('adm2_pcode').sort_index()
adm1 = gpd.read_file(ROOT / 'data_raw' / 'boundaries' / 'pak_admin1.shp')
ann = pd.read_parquet(OUT / 'district_results' / 'district_Annual_totals_all_datasets.parquet')[K['primary_dataset']]
area = adm2.area_sqkm
nat = (ann[adm2.index] * area).sum(1, min_count=len(area)) / area.sum()
sai = (nat - nat.mean()) / nat.std()
rri = pd.read_csv(OUT / 'district_results' / 'rri_by_district.csv', index_col=0)['2001-2025']
dec = pd.read_csv(OUT / 'district_results' / 'decision_priority_districts.csv', index_col=0)
alloc = pd.read_csv(OUT / 'tables' / 'T11_allocation_comparison.csv')

fig = plt.figure(figsize=(10, 3.4))
fig.suptitle('From rainfall records to resilience decisions: Pakistan, 160 districts, 1901–2025', fontsize=11, fontweight='bold', x=0.01, ha='left')
ax = fig.add_axes([0.04, 0.16, 0.25, 0.62])
ax.bar(sai.index, sai, color=np.where(sai >= 0, '#2166ac', '#b2182b'), width=0.9)
ax.plot(sai.index, sai.rolling(11, center=True).mean(), 'k', lw=1)
ax.set_title('1  125 years of rainfall (national SAI)', loc='left', fontsize=8.5); ax.set_ylabel('SAI (–)'); ax.spines[['top', 'right']].set_visible(False)
for i, (vals, cmap, ttl, lab) in enumerate([(rri, 'viridis', '2  Rainfall Resilience Index 2001–2025', 'RRI (–)'),
                                            (dec.topsis, 'magma_r', '3  Adaptation-finance priority (TOPSIS)', 'Closeness (–)')]):
    a = fig.add_axes([0.31 + 0.24 * i, 0.08, 0.22, 0.75])
    g = adm2.copy(); g['v'] = pd.Series(vals).reindex(g.index)
    if g.v.isna().any():
        g[g.v.isna()].plot(ax=a, color='#d9d9d9', edgecolor='white', linewidth=0.1, aspect=1 / np.cos(np.deg2rad(30)))
    g[g.v.notna()].plot(ax=a, column='v', cmap=cmap, edgecolor='white', linewidth=0.1, legend=True, aspect=1 / np.cos(np.deg2rad(30)),
                        legend_kwds=dict(label=lab, shrink=0.55, orientation='horizontal', pad=0.01))
    adm1.boundary.plot(ax=a, color='k', linewidth=0.4, aspect=1 / np.cos(np.deg2rad(30)))
    a.set_xlim(60.5, 77.9); a.set_ylim(23.5, 37.2); a.set_axis_off(); a.set_title(ttl, loc='left', fontsize=8.5)
b = fig.add_axes([0.875, 0.2, 0.12, 0.55])
b.barh(alloc.rule, alloc.var_covered_per_pkr, color=['#5e3c99', '#b2abd2', '#fdb863', '#e66101'])
b.set_title('4  VaR covered per PKR\n(PKR 10 bn, four rules)', loc='left', fontsize=8.5); b.spines[['top', 'right']].set_visible(False)
fig.savefig(DST / 'Graphical_Abstract.png', dpi=600, bbox_inches='tight')
print('saved', DST / 'Graphical_Abstract.png')

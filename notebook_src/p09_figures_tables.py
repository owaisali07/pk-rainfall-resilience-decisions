# %% [markdown]
# ## 15. Figures
# - **Format:** 600 dpi PNG plus vector PDF.
# - **Palettes:** colour-blind-safe (viridis/cividis sequential; BrBG/RdBu diverging).
# - **Text:** Arial throughout.
# - **Maps:** EPSG:4326 with a scale bar and north arrow; units on every colour bar and axis.
#
# Main figures follow `Journal_Alignment_ESD.md` §3 (Fig. 8 is the methodology flowchart). Supplementary figures are prefixed
# `FigS`.

# %%
import matplotlib.image as mpimg
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
GDF = adm2.set_index('adm2_pcode').loc[PC].copy()
ASPECT = 1 / np.cos(np.deg2rad(30.0))          # equirectangular aspect at Pakistan's mean latitude

def save(fig, name):
    fig.savefig(FIG / f'{name}.png', dpi=600, bbox_inches='tight'); fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight')
    try:
        from IPython.display import display
        display(fig)                                   # show the figure in the executed notebook
    except Exception:
        pass
    plt.close(fig)

def map_ax(ax, values, cmap, label, vmin=None, vmax=None, hatch=None, title=None, norm=None, cats=None):
    g = GDF.copy(); g['v'] = pd.Series(values).reindex(PC).values
    if cats is not None:
        g.plot(ax=ax, color=g.v.map(cats).fillna('#d9d9d9'), edgecolor='white', linewidth=0.15, aspect=ASPECT)
    else:
        if g.v.isna().any():
            g[g.v.isna()].plot(ax=ax, color='#d9d9d9', edgecolor='white', linewidth=0.15, aspect=ASPECT)
        g[g.v.notna()].plot(ax=ax, column='v', cmap=cmap, vmin=vmin, vmax=vmax, norm=norm, edgecolor='white', linewidth=0.15, aspect=ASPECT,
                            legend=True, legend_kwds=dict(label=label, shrink=0.6, orientation='horizontal', pad=0.02, aspect=30))
    if hatch is not None:
        hm = pd.Series(hatch).reindex(PC).fillna(False).values
        if hm.any():
            g[hm].plot(ax=ax, facecolor='none', edgecolor='k', hatch='////', linewidth=0.3, aspect=ASPECT)
    adm1.boundary.plot(ax=ax, color='k', linewidth=0.45, aspect=ASPECT)
    ax.set_xlim(60.5, 77.9); ax.set_ylim(23.5, 37.2); ax.set_xticks([]); ax.set_yticks([])
    for s_ in ax.spines.values():
        s_.set_visible(True); s_.set_linewidth(0.5)
    ax.annotate('N', xy=(0.93, 0.95), xytext=(0.93, 0.83), xycoords='axes fraction', ha='center', fontsize=7,
                arrowprops=dict(arrowstyle='-|>', lw=0.8, color='k'))
    km_per_deg = 111.32 * np.cos(np.deg2rad(25.0)); L = 300 / km_per_deg
    ax.plot([61.3, 61.3 + L], [24.0, 24.0], color='k', lw=1.6); ax.text(61.3 + L / 2, 24.25, '300 km', ha='center', fontsize=6)
    if title:
        ax.set_title(title, loc='left', fontsize=8)

# Fig. 1 - study area and gauge support
fig = plt.figure(figsize=(7.1, 3.4))
ax1 = fig.add_axes([0.0, 0.0, 0.5, 1.0])
map_ax(ax1, RELIABLE, 'cividis_r', 'Reliable-start year (≥ 90% of later years gauge-supported)', vmin=1901, vmax=2025,
       title='(a) Reliable-start year and GHCN-D stations')
if len(VAL):
    stn = ghcn_meta[ghcn_meta.station.isin(VAL.station)]
    ax1.scatter(stn.lon, stn.lat, s=9, marker='^', facecolor='white', edgecolor='k', linewidth=0.5, zorder=5, label='GHCN-D station')
    ax1.legend(loc='lower right', frameon=False)
ax2 = fig.add_axes([0.58, 0.18, 0.4, 0.7])
for pv in ['Balochistan', 'Gilgit Baltistan', 'Khyber Pakhtunkhwa', 'Punjab', 'Sindh', 'Azad Kashmir', 'Islamabad']:
    cols = [p for p in PC if PROV[p] == pv]
    if cols:
        ax2.plot(SUPPORTED.index, 100 * SUPPORTED[cols].mean(1).rolling(5, center=True).mean(), lw=1, label=pv)
ax2.set_ylabel('Gauge-supported districts (%)'); ax2.set_xlabel('Year'); ax2.set_ylim(0, 102); ax2.set_title('(b) Gauge support by province (5-yr mean)', loc='left')
ax2.legend(ncol=2, frameon=False, fontsize=6)
save(fig, 'Fig1_study_area_gauge_support')

# Fig. 2 - climatology
fig, axs = plt.subplots(1, 3, figsize=(7.1, 3.0))
map_ax(axs[0], clim.mean_mm_1991_2020, 'viridis', 'Mean annual rainfall (mm)', title='(a) Mean 1991–2020')
map_ax(axs[1], clim.cv_pct_1991_2020, 'magma_r', 'CV of annual rainfall (%)', title='(b) CV 1991–2020')
map_ax(axs[2], clim.pci_1991_2020, 'cividis_r', 'PCI (–)', title='(c) PCI 1991–2020')
plt.tight_layout(); save(fig, 'Fig2_climatology')

# Fig. 3 - annual trend maps
fig, axs = plt.subplots(1, 4, figsize=(7.1, 2.6))
lim = 6
for ax, per in zip(axs, PERIODS):
    tt = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.period == per) & (TR.screening == 'all')].set_index('adm2_pcode')
    map_ax(ax, tt.sen_pct_dec.clip(-lim * 3, lim * 3), 'BrBG', '% of 1961–1990 mean per decade',
           norm=mcolors.TwoSlopeNorm(0, -lim, lim) if per == '1901-2025' else mcolors.TwoSlopeNorm(0, -3 * lim, 3 * lim),
           hatch=tt.sig_mmk, title=f'({"abcd"[list(PERIODS).index(per)]}) {per.replace("-", "–")}')
plt.tight_layout(); save(fig, 'Fig3_trend_maps_annual')

# Fig. 4 - moving-window matrices + ITA
fig = plt.figure(figsize=(7.1, 5.2))
regs = ['Pakistan', 'Punjab', 'Sindh', 'Balochistan']
for i, pv in enumerate(regs):
    ax = fig.add_subplot(2, 4, i + 1)
    d = MW[MW.province == pv].pivot(index='end', columns='start', values='sen_pct_dec')
    pm = MW[MW.province == pv].pivot(index='end', columns='start', values='mmk_p')
    im = ax.pcolormesh(d.columns, d.index, d.values, cmap='BrBG', norm=mcolors.TwoSlopeNorm(0, -15, 15), shading='nearest')
    ax.contour(pm.columns, pm.index, (pm.values < 0.05).astype(float), levels=[0.5], colors='k', linewidths=0.4)
    ax.set_title(f'({"abcd"[i]}) {pv}', loc='left'); ax.set_xlabel('Start year'); ax.set_ylabel('End year' if i == 0 else '')
cax = fig.add_axes([0.93, 0.56, 0.012, 0.32]); plt.colorbar(im, cax=cax, label='Sen slope (% of 1961–1990 mean\nper decade); contour: p < 0.05')
ita_d = [RRI['2001-2025'].idxmin(), RRI['2001-2025'].idxmax(), A.loc[1961:1990].mean().idxmax(), A.loc[1961:1990].mean().idxmin()]
for i, p in enumerate(ita_d):
    ax = fig.add_subplot(2, 4, 5 + i)
    x = A[p].values; h = len(x) // 2; a_, b_ = np.sort(x[:h]), np.sort(x[len(x) - h:])
    ax.scatter(a_, b_, s=5, color='#1b7837'); lo_, hi_ = min(a_.min(), b_.min()), max(a_.max(), b_.max())
    ax.plot([lo_, hi_], [lo_, hi_], 'k-', lw=0.6); ax.plot([lo_, hi_], [1.1 * lo_, 1.1 * hi_], 'k:', lw=0.5); ax.plot([lo_, hi_], [0.9 * lo_, 0.9 * hi_], 'k:', lw=0.5)
    yrs = A.index.values
    ax.set_title(f'({"efgh"[i]}) {NAME[p]}', loc='left'); ax.set_xlabel(f'{yrs[0]}–{yrs[h - 1]} sorted (mm)')
    ax.set_ylabel(f'{yrs[len(x) - h]}–{yrs[-1]} sorted (mm)' if i == 0 else '')
plt.subplots_adjust(hspace=0.55, wspace=0.45, right=0.9); save(fig, 'Fig4_moving_window_ITA')

# Fig. 5 - resilience
fig, axs = plt.subplots(2, 3, figsize=(7.1, 5.4))
for ax, per in zip(axs[0], SUBPERIODS):
    map_ax(ax, RRI[per], 'viridis', 'RRI (–)', vmin=0.3, vmax=0.9, title=f'({"abc"[SUBPERIODS.index(per)]}) RRI {per.replace("-", "–")}')
map_ax(axs[1, 0], dRRI['d_2001_2025_vs_1951_2000'], 'RdBu', 'ΔRRI (–)', norm=mcolors.TwoSlopeNorm(0, -0.25, 0.25), title='(d) ΔRRI 2001–2025 vs 1951–2000')
map_ax(axs[1, 1], dRRI['d_2001_2025_vs_1901_1950'], 'RdBu', 'ΔRRI (–)', norm=mcolors.TwoSlopeNorm(0, -0.25, 0.25), title='(e) ΔRRI 2001–2025 vs 1901–1950')
lab = {0: 'Not significant', 1: 'High–High', 2: 'Low–High', 3: 'Low–Low', 4: 'High–Low'}
colors = {'Not significant': '#f0f0f0', 'High–High': '#1a9850', 'Low–High': '#fee08b', 'Low–Low': '#d73027', 'High–Low': '#91bfdb'}
map_ax(axs[1, 2], LISA['RRI_2001_2025'].map(lab), None, '', cats=colors, title='(f) LISA clusters, RRI 2001–2025')
axs[1, 2].legend(handles=[Patch(color=c, label=k) for k, c in colors.items()], loc='lower right', frameon=False, fontsize=5.5)
plt.tight_layout(); save(fig, 'Fig5_resilience_index')

# Fig. 6 - decision layer
fig = plt.figure(figsize=(7.1, 5.6))
ax = fig.add_subplot(2, 2, 1); map_ax(ax, D.topsis, 'magma_r', r'TOPSIS closeness $C_i$ (–)', hatch=D.p_top_quintile >= 0.8, title='(a) Priority (hatched: P(top quintile) ≥ 0.8)')
ax = fig.add_subplot(2, 2, 2); map_ax(ax, D.var95_pkr_annual / 1e6, 'YlOrBr', r'VaR$_{95}$, rain-fed wheat (million PKR, 2022–23)', title='(b) Rainfall value-at-risk')
ax = fig.add_subplot(2, 2, 3)
ax.barh(ALLOC.rule, ALLOC.share_to_high_risk_pct, color=['#5e3c99', '#b2abd2', '#fdb863', '#e66101'])
ax.set_xlabel('Budget reaching high-risk (lowest-RRI quintile) districts (%)'); ax.set_title('(c) Targeting of PKR 10 bn', loc='left')
ax = fig.add_subplot(2, 2, 4)
ax.barh(ALLOC.rule, ALLOC.var_covered_per_pkr, color=['#5e3c99', '#b2abd2', '#fdb863', '#e66101'])
ax.set_xlabel(r'VaR$_{95}$ covered per PKR allocated (–)'); ax.set_title('(d) Value-at-risk coverage', loc='left')
plt.tight_layout(); save(fig, 'Fig6_decision_layer')

# Fig. 7 - future outlook
fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.9))
for ax, scen, ttl in zip(axs[:2], ('ssp245', 'ssp585'), ('(a) SSP2-4.5', '(b) SSP5-8.5')):
    f = FUTD[FUTD.scenario == scen].set_index('adm2_pcode')
    map_ax(ax, f.model_agreement_top, 'Purples', 'Share of GCMs placing district in top quintile', vmin=0, vmax=1,
           hatch=f.top_quintile_future & ~D.top_quintile.reindex(f.index).fillna(False), title=f'{ttl}, 2041–2070')
f5 = FUTD[FUTD.scenario == 'ssp585'].set_index('adm2_pcode')
map_ax(axs[2], FUT[FUT.scenario == 'ssp585'].groupby('adm2_pcode').d_cv.median(), 'PuOr_r', 'ΔCV, median of GCMs (percentage points)',
       norm=mcolors.TwoSlopeNorm(0, -10, 10), title='(c) Change in CV, SSP5-8.5')
plt.tight_layout(); save(fig, 'Fig7_future_outlook')

# Fig. 8 - methodology flowchart (generated by scripts/methodology_flowchart.py)
img = mpimg.imread(ROOT / 'methodology_flowchart.png')
fig = plt.figure(figsize=(7.1, 7.1 * img.shape[0] / img.shape[1])); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(img); ax.axis('off')
save(fig, 'Fig8_methodology_flowchart')

# Supplementary figures
fig, axs = plt.subplots(4, 2, figsize=(7.1, 8.0), sharex=True)
for ax, pv in zip(axs.ravel(), PROV_ANN.columns):
    sai = (PROV_ANN[pv] - PROV_ANN[pv].mean()) / PROV_ANN[pv].std()
    ax.bar(sai.index, sai, color=np.where(sai >= 0, '#2166ac', '#b2182b'), width=0.9)
    ax.plot(sai.index, sai.rolling(11, center=True).mean(), 'k', lw=0.8); ax.axhline(1, ls=':', c='grey', lw=0.5); ax.axhline(-1, ls=':', c='grey', lw=0.5)
    for b_ in (1950.5, 2000.5):
        ax.axvline(b_, c='grey', lw=0.6, ls='--')
    ax.set_title(pv, loc='left'); ax.set_ylabel('SAI (–)')
plt.tight_layout(); save(fig, 'FigS1_SAI_provinces')

fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.2))
hc = HOM[HOM.dataset == PRIMARY].set_index('adm2_pcode')
map_ax(axs[0], hc.break_year.where(hc.break_accepted), 'viridis', 'Accepted break year (≥ 2 of 4 tests)', vmin=1901, vmax=2025,
       hatch=hc.gauge_coincident.fillna(False).astype(bool), title='(a) Homogeneity breaks (hatched: gauge-coincident)')
cs = get('CRU_stn_sum').loc['1901':'2025'] if 'CRU_stn_sum|PK101' in M.columns else None
gn = get('GPCC_ng_sum').loc['1901':'2020']
if cs is not None:
    axs[1].plot(cs.groupby(cs.index.year).mean().mean(1), label='CRU stations (buffered district, mean)')
axs[1].plot(gn.groupby(gn.index.year).mean().mean(1), label='GPCC gauges (buffered district, mean)')
axs[1].set_ylabel('Contributing gauges per district'); axs[1].set_xlabel('Year'); axs[1].legend(frameon=False); axs[1].set_title('(b) Gauge counts', loc='left')
plt.tight_layout(); save(fig, 'FigS2_homogeneity_gauges')

fig, axs = plt.subplots(2, 2, figsize=(7.1, 5.0))
for ax, (s, pv) in zip(axs.ravel(), [('JJAS', 'Sindh'), ('JJAS', 'Punjab'), ('DJF', 'Khyber Pakhtunkhwa'), ('DJF', 'Balochistan')]):
    w = WAVE[(s, pv)]
    im = ax.contourf(w['years'], np.log2(w['period']), np.log2(w['power'] + 1e-9), levels=12, cmap='viridis')
    ax.contour(w['years'], np.log2(w['period']), w['sig'], levels=[1], colors='k', linewidths=0.6)
    ax.fill_between(w['years'], np.log2(np.maximum(w['coi'], 1e-3)), np.log2(w['period'].max()), color='white', alpha=0.5)
    ax.set_yticks(np.log2([2, 4, 8, 16, 32])); ax.set_yticklabels([2, 4, 8, 16, 32]); ax.set_ylim(np.log2(2), np.log2(64)); ax.invert_yaxis()
    ax.set_title(f'{pv} {s} rainfall: wavelet power', loc='left'); ax.set_ylabel('Period (years)'); ax.set_xlabel('Year')
    plt.colorbar(im, ax=ax, label=r'log$_2$ power')
plt.tight_layout(); save(fig, 'FigS3_wavelet_power')

if len(VAL):
    fig, ax = plt.subplots(figsize=(3.5, 3.0))
    ax.scatter(VAL.r, VAL.rel_bias_pct, c=VAL.sign_agree.map({True: '#1b7837', False: '#762a83'}), s=14)
    ax.axhline(0, c='grey', lw=0.5); ax.set_xlabel('Correlation, station vs district annual rainfall (–)'); ax.set_ylabel('Relative bias, district − station (%)')
    ax.legend(handles=[Patch(color='#1b7837', label='Trend sign agrees'), Patch(color='#762a83', label='Trend sign differs')], frameon=False)
    plt.tight_layout(); save(fig, 'FigS4_validation_ghcn')

fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.2))
cats = {0: '#f0f0f0', 1: '#c7e9c0', 2: '#74c476', 3: '#31a354', 4: '#006d2c', 5: '#00441b', 6: '#000000'}
map_ax(axs[0], agreement.recent_n_sig_increase.reindex(PC), 'Greens', 'Datasets with significant increase, 1981–2025 (of 6)', vmin=0, vmax=6, title='(a) Agreement: increases')
map_ax(axs[1], agreement.recent_n_sig_decrease.reindex(PC), 'Oranges', 'Datasets with significant decrease, 1981–2025 (of 6)', vmin=0, vmax=6, title='(b) Agreement: decreases')
plt.tight_layout(); save(fig, 'FigS5_dataset_agreement')

fig, axs = plt.subplots(1, 5, figsize=(7.1, 2.4))
for ax, s in zip(axs, ['JJAS', 'DJF', 'MAM', 'ON', 'Rabi']):
    tt = TR[(TR.dataset == PRIMARY) & (TR.season == s) & (TR.period == '1901-2025') & (TR.screening == 'all')].set_index('adm2_pcode')
    map_ax(ax, tt.sen_pct_dec, 'BrBG', '% per decade', norm=mcolors.TwoSlopeNorm(0, -10, 10), hatch=tt.sig_mmk, title=f'{s} 1901–2025')
plt.tight_layout(); save(fig, 'FigS6_seasonal_trends')

fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.0))
axs[0].scatter(D.topsis, D.topsis_equal, s=8, label='Equal weights'); axs[0].scatter(D.topsis, D.topsis_pca, s=8, marker='x', label='PCA weights')
axs[0].set_xlabel('TOPSIS closeness, entropy weights'); axs[0].set_ylabel('TOPSIS closeness, alternative weights'); axs[0].legend(frameon=False)
axs[1].hist(D.p_top_quintile, bins=20, color='#5e3c99'); axs[1].set_xlabel('P(top quintile) over 10 000 Dirichlet weights'); axs[1].set_ylabel('Districts')
plt.tight_layout(); save(fig, 'FigS7_decision_robustness')
print(sorted(p.name for p in FIG.glob('*.png')))

# %% [markdown]
# ## 16. Tables (CSV and formatted DOCX)

# %%
import docx
from docx.shared import Pt
T1 = pd.DataFrame([
    ['CRU TS 4.10', 'pre, stn', '0.5°, monthly', '1901–2025', 'Harris et al. (2020)'],
    ['GPCC Full Data v2022 + Monitoring v2022', 'precip/p, numgauge/s', '0.25° / 1°, monthly', '1891–2020; 2021–2025', 'Schneider et al. (2014)'],
    ['CHIRPS v2.0; ERA5-Land; CPC Unified; IMERG V07', 'precipitation', '0.05°/0.1°/0.5°/0.1°, daily', '1981/2000–2025', 'Funk et al. (2015); Muñoz-Sabater et al. (2021); Chen et al. (2008); Huffman et al. (2023)'],
    ['GHCN-Daily', 'station precipitation', 'point, daily', f"{KEY.get('validation_n_stations', 0)} stations", 'Menne et al. (2012)'],
    ['NEX-GDDP-CMIP6', 'pr', '0.25°, daily', '1985–2014; 2041–2070', 'Thrasher et al. (2022)'],
    ['ERSSTv5 Niño-3.4; DMI; PDO; AMO', 'climate indices', 'monthly', '1901–2025 (AMO to 2022)', 'NOAA PSL / CPC'],
    ['Census 2023; Agricultural Census 2024; MPI 2016; RWI', 'exposure and vulnerability', 'district', '2015–2024', 'PBS; Chi et al. (2022)'],
    ['District wheat panel; wheat support price', 'yield, area; PKR per 40 kg', 'district, annual', '1982–2025; 2022–23', 'PBS/CRS; PDS 2024 Table 21.12'],
], columns=['Dataset', 'Variables', 'Resolution', 'Period', 'Reference'])
T1.to_csv(TAB / 'T1_datasets.csv', index=False)

def docx_tables(tables, path, title):
    doc = docx.Document(); doc.add_heading(title, level=1)
    for cap, df in tables:
        doc.add_paragraph(cap).runs[0].bold = True
        t = doc.add_table(rows=1 + len(df), cols=len(df.columns)); t.style = 'Table Grid'
        for j, c in enumerate(df.columns):
            t.cell(0, j).text = str(c)
        for i, row in enumerate(df.itertuples(index=False), 1):
            for j, v in enumerate(row):
                t.cell(i, j).text = f'{v:.3g}' if isinstance(v, (float, np.floating)) else str(v)
        for row in t.rows:
            for c in row.cells:
                for p_ in c.paragraphs:
                    for r_ in p_.runs:
                        r_.font.size = Pt(8)
        doc.add_paragraph('')
    doc.save(path)

t4 = SUMM[(SUMM.dataset == PRIMARY) & (SUMM.screening == 'all') & SUMM.season.isin(['Annual', 'JJAS', 'DJF', 'Rabi'])]
main_tables = [('Table 1. Datasets used.', T1),
               ('Table 2. Gauge support by province (share of supported district-years; median reliable-start year).', prov_gs.reset_index()),
               ('Table 3. Trend summary (modified MK, FDR q ≤ 0.10; primary dataset, all years).', t4),
               ('Table 4. Rainfall Resilience Index by province and sub-period (mean).', rs.reset_index()),
               ('Table 5. Allocation of PKR 10 bn under four rules.', ALLOC),
               ('Table 6. Sensitivity tests.', pd.read_csv(TAB / 'T12_sensitivity.csv').fillna(''))]
docx_tables(main_tables, TAB / 'Tables_main.docx', 'Paper 18 – main tables')
supp_tables = [('Table S1. Homogeneity summary.', hs.reset_index()), ('Table S2. Moving-window trend summary.', mw_s.reset_index()),
               ('Table S3. Variability by sub-period (medians across districts).', vs.reset_index()),
               ('Table S4. Wavelet coherence summary.', COH), ('Table S5. Validation against GHCN-Daily.', VAL.round(3) if len(VAL) else pd.DataFrame()),
               ('Table S6. Decision-criterion weights.', pd.read_csv(TAB / 'T10_decision_weights.csv')),
               ('Table S7. District priority (top 30).',
                D.sort_values('topsis', ascending=False).head(30).rename_axis('adm2_pcode').reset_index()
                 .assign(district=lambda d: d.adm2_pcode.map(NAME), province=lambda d: d.adm2_pcode.map(PROV))
                 [['adm2_pcode', 'district', 'province', 'topsis', 'p_top_quintile', 'var95_pkr_annual']].round(4))]
docx_tables(supp_tables, TAB / 'Tables_supplementary.docx', 'Paper 18 – supplementary tables')
print(sorted(p.name for p in TAB.glob('*')))

# %% [markdown]
# ## 17. Key numbers
# Every number quoted in the manuscript is exported here. The manuscript text is filled only from this file.

# %%
def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, float) and not np.isfinite(o):
        return None
    return o
KEY['primary_dataset'] = PRIMARY; KEY['gpcc_splice_note'] = GPCC_splice_note; KEY['missing_inputs'] = MISSING
KEY['generated_utc'] = dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
with open(OUT / 'key_numbers.json', 'w', encoding='utf-8') as f:
    json.dump(clean(KEY), f, indent=1, ensure_ascii=False)
print(len(KEY), 'key numbers written to', OUT / 'key_numbers.json')

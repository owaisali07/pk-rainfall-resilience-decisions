# %% [markdown]
# ## 7. Variability: CV, PCI and SAI
# **Coefficient of variation:** $\mathrm{CV}=\sigma/\mu\times100$ (low < 20%, moderate 20–30%, high > 30%).
#
# **Precipitation concentration index (Oliver 1980)**, from the 12 monthly totals of each year:
# $\mathrm{PCI}=100\sum_{i=1}^{12}p_i^2\big/\left(\sum_{i=1}^{12}p_i\right)^2$ (< 10 uniform; 11–15 moderately seasonal;
# 16–20 seasonal; > 20 strongly seasonal).
#
# **Standardised anomaly index (Katz & Glantz 1986):** $\mathrm{SAI}_t=(P_t-\mu)/\sigma$, with μ and σ of 1901–2025. Dry years
# have SAI ≤ −1 and wet years SAI ≥ +1.
#
# 30-year running CV and PCI describe changes in variability.

# %%
MON_P = (CRU if PRIMARY == 'CRU' else GPCC).loc['1901':'2025']
def pci_year(mon):
    yr = mon.index.year
    cnt, s1, s2 = mon.groupby(yr).count(), mon.groupby(yr).sum(), (mon ** 2).groupby(yr).sum()
    return (100 * s2 / s1 ** 2).where(cnt == 12)
PCI = pci_year(MON_P)
SAI = (A - A.mean()) / A.std(ddof=1)
var_rows = []
for per in SUBPERIODS:
    y0, y1 = PERIODS[per]; a = A.loc[y0:y1]; s = SAI.loc[y0:y1]
    var_rows.append(pd.DataFrame({'period': per, 'mean_mm': a.mean(), 'cv_pct': 100 * a.std(ddof=1) / a.mean(),
                                  'pci_mean': PCI.loc[y0:y1].mean(), 'n_dry': (s <= -1).sum(), 'n_wet': (s >= 1).sum()}))
VAR = pd.concat(var_rows).rename_axis('adm2_pcode').reset_index(); VAR['province'] = VAR.adm2_pcode.map(PROV)
VAR.to_csv(DRES / 'variability_by_subperiod.csv', index=False)
clim = pd.DataFrame({'mean_mm_1991_2020': A.loc[1991:2020].mean(),
                     'cv_pct_1991_2020': 100 * A.loc[1991:2020].std(ddof=1) / A.loc[1991:2020].mean(),
                     'pci_1991_2020': PCI.loc[1991:2020].mean()})
clim.to_csv(DRES / 'climatology_1991_2020.csv')
RUN_CV = (A.rolling(30).std() / A.rolling(30).mean() * 100); RUN_PCI = PCI.rolling(30).mean()
vs = VAR.groupby('period')[['cv_pct', 'pci_mean', 'n_dry', 'n_wet']].median().round(2); vs.to_csv(TAB / 'T6_variability_by_subperiod.csv'); print(vs)
for per in SUBPERIODS:
    KEY[f'cv_median_{per}'] = float(vs.loc[per, 'cv_pct']); KEY[f'pci_median_{per}'] = float(vs.loc[per, 'pci_mean'])
cv3 = VAR[VAR.period == '2001-2025'].set_index('adm2_pcode').cv_pct; cv2 = VAR[VAR.period == '1951-2000'].set_index('adm2_pcode').cv_pct
pc3 = VAR[VAR.period == '2001-2025'].set_index('adm2_pcode').pci_mean; pc2 = VAR[VAR.period == '1951-2000'].set_index('adm2_pcode').pci_mean
KEY['n_districts_cv_higher_2001_2025_vs_1951_2000'] = int((cv3 > cv2).sum())
KEY['n_districts_pci_higher_2001_2025_vs_1951_2000'] = int((pc3 > pc2).sum())
KEY['cv_1991_2020_range'] = [round(float(clim.cv_pct_1991_2020.min()), 1), round(float(clim.cv_pct_1991_2020.max()), 1)]
KEY['pci_1991_2020_range'] = [round(float(clim.pci_1991_2020.min()), 1), round(float(clim.pci_1991_2020.max()), 1)]

# %% [markdown]
# ## 8. Rainfall Resilience Index (RRI)
# The index has five components per district and sub-period. Each is normalised to 0–1 by min–max scaling over all
# district × sub-period values pooled, so that values remain comparable across sub-periods:
#
# - **Reliability** $R_l$ = share of years with $P_t\ge0.75\,\mu$ (μ = sub-period mean).
# - **Stability** $S_t=1-\mathrm{CV}_n$.
# - **Evenness** $E_v=1-\mathrm{PCI}_n$.
# - **Recovery** $R_c=1-\bar L_n$, where $\bar L$ is the mean length of runs of consecutive below-average years (SAI < 0).
# - **Trend safety** $T_r=1$ unless the sub-period trend is a significant decline (modified MK, FDR q ≤ 0.10). In that case
#   $T_r=1-|\beta|_n$, with |β| the Sen slope in % decade⁻¹ normalised among declining cases.
#
# $$\mathrm{RRI}=\frac{R_l+S_t+E_v+R_c+T_r}{5}$$
#
# The alternative weighting uses the absolute loadings of the first principal component of the five components. Spatial
# clustering of RRI (2001–2025) and of ΔRRI is tested with global and local Moran's I (queen contiguity, 999 permutations,
# seed 42).

# %%
def mean_run(s):
    runs, c = [], 0
    for v in (s < 0):
        if v:
            c += 1
        elif c:
            runs.append(c); c = 0
    if c:
        runs.append(c)
    return np.mean(runs) if runs else 0.0

comp = []
for per in SUBPERIODS:
    y0, y1 = PERIODS[per]; a = A.loc[y0:y1]; s = SAI.loc[y0:y1]
    tsub = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.period == per) & (TR.screening == 'all')].set_index('adm2_pcode')
    for p in PC:
        comp.append(dict(adm2_pcode=p, period=per, rel=(a[p] >= 0.75 * a[p].mean()).mean(),
                         cv=100 * a[p].std(ddof=1) / a[p].mean(), pci=PCI.loc[y0:y1, p].mean(), run=mean_run(s[p].values),
                         decline=bool(tsub.loc[p, 'sig_mmk'] and tsub.loc[p, 'sen_pct_dec'] < 0),
                         slope_abs=abs(tsub.loc[p, 'sen_pct_dec'])))
C = pd.DataFrame(comp)
mm = lambda v, lo, hi: ((v - lo) / (hi - lo)).clip(0, 1) if hi > lo else v * 0
BOUNDS = {k: (C[k].min(), C[k].max()) for k in ('rel', 'cv', 'pci', 'run')}
dec = C[C.decline]; BOUNDS['slope_abs'] = (dec.slope_abs.min(), dec.slope_abs.max()) if len(dec) > 1 else (0, 1)
def rri_components(df, bounds=BOUNDS):
    out = pd.DataFrame(index=df.index)
    out['Rl'] = mm(df.rel, *bounds['rel']); out['St'] = 1 - mm(df.cv, *bounds['cv']); out['Ev'] = 1 - mm(df.pci, *bounds['pci'])
    out['Rc'] = 1 - mm(df.run, *bounds['run'])
    out['Tr'] = np.where(df.decline, 1 - mm(df.slope_abs, *bounds['slope_abs']), 1.0)
    return out
RC = rri_components(C); C = pd.concat([C, RC], axis=1); C['RRI'] = C[['Rl', 'St', 'Ev', 'Rc', 'Tr']].mean(1)
pca = PCA(n_components=1, random_state=SEED).fit(C[['Rl', 'St', 'Ev', 'Rc', 'Tr']].values)
w_pca = np.abs(pca.components_[0]) / np.abs(pca.components_[0]).sum()
C['RRI_pca'] = C[['Rl', 'St', 'Ev', 'Rc', 'Tr']].values @ w_pca
C['province'] = C.adm2_pcode.map(PROV); C.to_csv(DRES / 'rri_components_by_subperiod.csv', index=False)
RRI = C.pivot(index='adm2_pcode', columns='period', values='RRI')[SUBPERIODS]
dRRI = pd.DataFrame({'d_2001_2025_vs_1901_1950': RRI['2001-2025'] - RRI['1901-1950'],
                     'd_2001_2025_vs_1951_2000': RRI['2001-2025'] - RRI['1951-2000']})
pd.concat([RRI, dRRI], axis=1).to_csv(DRES / 'rri_by_district.csv')
rs = C.groupby(['province', 'period']).RRI.mean().unstack()[SUBPERIODS].round(3); rs.to_csv(TAB / 'T7_rri_by_province.csv'); print(rs)
KEY['rri_pca_weights'] = dict(zip(['Rl', 'St', 'Ev', 'Rc', 'Tr'], np.round(w_pca, 3).tolist()))
KEY['rri_spearman_equal_vs_pca_2001_2025'] = round(float(stats.spearmanr(RRI['2001-2025'], C[C.period == '2001-2025'].set_index('adm2_pcode').RRI_pca.reindex(RRI.index))[0]), 3)
for per in SUBPERIODS:
    KEY[f'rri_median_{per}'] = round(float(RRI[per].median()), 3)
KEY['n_districts_rri_decline_vs_1951_2000'] = int((dRRI['d_2001_2025_vs_1951_2000'] < 0).sum())
KEY['n_districts_rri_decline_vs_1901_1950'] = int((dRRI['d_2001_2025_vs_1901_1950'] < 0).sum())
KEY['rri_2001_2025_by_province'] = rs['2001-2025'].to_dict()
KEY['rri_2001_2025_lowest_5'] = [f'{NAME[p]} ({PROV[p]})' for p in RRI['2001-2025'].nsmallest(5).index]
KEY['rri_2001_2025_highest_5'] = [f'{NAME[p]} ({PROV[p]})' for p in RRI['2001-2025'].nlargest(5).index]

gdf = adm2.set_index('adm2_pcode').loc[PC]
Wq = libpysal.weights.Queen.from_dataframe(gdf.reset_index(), use_index=False, silence_warnings=True); Wq.transform = 'r'
LISA = {}
for nm, v in [('RRI_2001_2025', RRI['2001-2025']), ('dRRI_vs_1951_2000', dRRI['d_2001_2025_vs_1951_2000'])]:
    np.random.seed(SEED)
    g = esda.Moran(v.values, Wq, permutations=999)
    l = esda.Moran_Local(v.values, Wq, permutations=999, seed=SEED)
    quad = np.where(l.p_sim <= 0.05, l.q, 0)
    LISA[nm] = pd.Series(quad, index=PC)          # 0 = not significant, 1 = HH, 2 = LH, 3 = LL, 4 = HL
    KEY[f'moran_I_{nm}'] = round(float(g.I), 3); KEY[f'moran_p_{nm}'] = round(float(g.p_sim), 3)
    KEY[f'lisa_{nm}_n_HH'] = int((quad == 1).sum()); KEY[f'lisa_{nm}_n_LL'] = int((quad == 3).sum())
    KEY[f'lisa_{nm}_LL_provinces'] = pd.Series([PROV[p] for p, q in zip(PC, quad) if q == 3]).value_counts().to_dict()
pd.DataFrame(LISA).to_csv(DRES / 'lisa_quadrants.csv')
print({k: v for k, v in KEY.items() if k.startswith(('rri', 'moran', 'lisa', 'n_districts_rri'))})

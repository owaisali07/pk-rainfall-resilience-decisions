# %% [markdown]
# ## 12. Decision layer: priority, value-at-risk and allocation of adaptation finance
# **Criteria** (risk-to-decision framing after Linkov et al. 2006):
# - **Hazard:** H₁ = 1 − RRI (2001–2025); H₂ = strength of significant drying, i.e. |Sen slope| in % decade⁻¹ of annual rainfall
#   over 1901–2025 when the trend is a significant decline (FDR q ≤ 0.10), else 0.
# - **Exposure:** population (2023) and rain-fed cultivated area (Agricultural Census 2024: rain-fed share × cultivated area).
# - **Vulnerability:** multidimensional poverty (MPI 2016), inverse Relative Wealth Index, low irrigation access (rain-fed
#   share) and literacy gap (1 − rural literacy, Census 2023).
#
# Only districts with all criteria are ranked. Gilgit-Baltistan and Azad Jammu & Kashmir are not covered by the 2023 Census and
# 2024 Agricultural Census tables, so they are excluded. No value is imputed. All criteria are oriented so that higher means
# higher priority.
#
# **Entropy weights:** $p_{ij}=x_{ij}/\sum_i x_{ij}$, $e_j=-\frac{1}{\ln m}\sum_i p_{ij}\ln p_{ij}$, $w_j=(1-e_j)/\sum_k(1-e_k)$.
#
# **TOPSIS (Hwang & Yoon 1981):** vector-normalised, weighted values $v_{ij}$; ideal $v_j^+=\max_i v_{ij}$, anti-ideal
# $v_j^-=\min_i v_{ij}$; $d_i^{\pm}=\lVert v_i-v^{\pm}\rVert_2$; closeness $C_i=d_i^-/(d_i^++d_i^-)$.
#
# **Robustness:** 10 000 weight vectors drawn from a flat Dirichlet distribution; for each district, the probability of falling
# in the top quintile.

# %%
dec = pd.DataFrame(index=PC)
dec['H_rri'] = 1 - RRI['2001-2025']
t_full = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.period == '1901-2025') & (TR.screening == 'all')].set_index('adm2_pcode')
dec['H_drying'] = np.where(t_full.sig_mmk & (t_full.sen_pct_dec < 0), t_full.sen_pct_dec.abs(), 0.0)
dec['E_population'] = pop.population_2023.reindex(PC)
dec['E_rainfed_ha'] = (socio.rainfed_share * socio.cultivated_acres * 0.404686).reindex(PC)
dec['V_mpi'] = socio.mpi.reindex(PC)
dec['V_inv_rwi'] = (socio.rwi.max() - socio.rwi).reindex(PC)
dec['V_rainfed_share'] = socio.rainfed_share.reindex(PC)
dec['V_literacy_gap'] = (1 - socio.rural_literacy).reindex(PC)
CRIT = ['H_rri', 'H_drying', 'E_population', 'E_rainfed_ha', 'V_mpi', 'V_inv_rwi', 'V_rainfed_share', 'V_literacy_gap']
D = dec.dropna(subset=CRIT).copy(); m_ = len(D)
excluded = sorted(set(PC) - set(D.index))
KEY['decision_n_districts'] = m_; KEY['decision_n_excluded'] = len(excluded)
KEY['decision_excluded_by_province'] = pd.Series([PROV[p] for p in excluded]).value_counts().to_dict()
print('ranked districts:', m_, '| excluded:', len(excluded), KEY['decision_excluded_by_province'])

def entropy_weights(X):
    Xn = (X - X.min()) / (X.max() - X.min()) + 1e-9
    P = Xn / Xn.sum()
    e = -(P * np.log(P)).sum() / np.log(len(X))
    return (1 - e) / (1 - e).sum()

def topsis(X, w):
    V = X / np.sqrt((X ** 2).sum()) * w
    dp = np.sqrt(((V - V.max()) ** 2).sum(1)); dm = np.sqrt(((V - V.min()) ** 2).sum(1))
    return dm / (dp + dm)

X = D[CRIT].astype(float)
W_ENT = entropy_weights(X)
D['topsis'] = topsis(X, W_ENT)
D['rank'] = D.topsis.rank(ascending=False).astype(int)
q80 = D.topsis.quantile(0.8); D['top_quintile'] = D.topsis >= q80
rng = np.random.default_rng(SEED)
Wd = rng.dirichlet(np.ones(len(CRIT)), N_DIRICHLET)
Vn = (X / np.sqrt((X ** 2).sum())).values
hits = np.zeros(m_)
for w in Wd:
    V = Vn * w
    c = np.sqrt(((V - V.min(0)) ** 2).sum(1)) / (np.sqrt(((V - V.max(0)) ** 2).sum(1)) + np.sqrt(((V - V.min(0)) ** 2).sum(1)))
    hits += c >= np.quantile(c, 0.8)
D['p_top_quintile'] = hits / N_DIRICHLET
D['topsis_equal'] = topsis(X, pd.Series(1 / len(CRIT), index=CRIT))
Z = (X - X.mean()) / X.std()
pw = np.abs(PCA(n_components=1, random_state=SEED).fit(Z.values).components_[0]); W_PCA = pd.Series(pw / pw.sum(), index=CRIT)
D['topsis_pca'] = topsis(X, W_PCA)
pd.DataFrame({'entropy': W_ENT, 'equal': 1 / len(CRIT), 'pca': W_PCA}).round(4).to_csv(TAB / 'T10_decision_weights.csv')
KEY['entropy_weights'] = W_ENT.round(3).to_dict()
KEY['decision_spearman_entropy_vs_equal'] = round(float(stats.spearmanr(D.topsis, D.topsis_equal)[0]), 3)
KEY['decision_spearman_entropy_vs_pca'] = round(float(stats.spearmanr(D.topsis, D.topsis_pca)[0]), 3)
KEY['decision_top_quintile_overlap_equal'] = int((D.top_quintile & (D.topsis_equal >= D.topsis_equal.quantile(0.8))).sum())
KEY['decision_top_quintile_overlap_pca'] = int((D.top_quintile & (D.topsis_pca >= D.topsis_pca.quantile(0.8))).sum())
KEY['decision_n_top_quintile'] = int(D.top_quintile.sum())
KEY['decision_n_robust_top_p_ge_0_8'] = int((D.p_top_quintile >= 0.8).sum())
top10 = D.sort_values('topsis', ascending=False).head(10)
KEY['decision_top10'] = [f'{NAME[p]} ({PROV[p]})' for p in top10.index]
KEY['decision_top_quintile_by_province'] = pd.Series([PROV[p] for p in D[D.top_quintile].index]).value_counts().to_dict()

# %% [markdown]
# ### 12.1 Rainfall value-at-risk (VaR) for rain-fed wheat
# Wheat yields (1982–2025, district panel) are detrended with LOWESS (frac = 0.5). Only district-years with their own
# observations are used (flag `own`/`own_merged_units`, no QC flag); inherited and missing values are excluded. The annual loss is
#
# $$L_t=\max\!\left(0,\hat Y_t-Y_t\right)\,A\,\pi$$
#
# where:
# - $\hat Y_t$ is the trend yield (t ha⁻¹);
# - $A$ is the rain-fed wheat area, approximated as mean wheat area (2016–2025) × district rain-fed share of cultivated area;
# - $\pi$ is a constant price of PKR 3,900 per 40 kg (2022–23 support price; PDS 2024 Table 21.12 and API Wheat Policy 2023–24
#   Table 16), so losses are in constant 2022–23 PKR.
#
# $L_t$ is regressed on the annual SAI of the harvest year by OLS (districts with ≥ 20 valid years):
#
# $$\mathrm{VaR}_{95}=\hat L\left(\mathrm{SAI}_{0.05}\right)$$
#
# where $\mathrm{SAI}_{0.05}$ is the 5th percentile of the district's 125-year SAI distribution. Negative predictions are set to
# zero. As a sensitivity test, the regression is repeated with the Rabi-season SAI (October–April), the season in which wheat is
# grown.

# %%
price_t = WHEAT_PRICE_PKR_PER_40KG * 25.0            # PKR per tonne (25 x 40 kg)
wh = wheat[wheat.flag.isin(['own', 'own_merged_units']) & wheat.qc.isna() & wheat.yield_t_ha.notna()].copy()
SAI_rabi = (SER[PRIMARY]['Rabi'] - SER[PRIMARY]['Rabi'].mean()) / SER[PRIMARY]['Rabi'].std(ddof=1)
var_rows = []
for p, g in wh.groupby('adm2_pcode'):
    if p not in D.index or len(g) < 20:
        continue
    g = g.sort_values('year')
    trend = lowess(g.yield_t_ha, g.year, frac=0.5, return_sorted=False)
    area = wheat[(wheat.adm2_pcode == p) & wheat.year.between(2016, 2025)].area_ha.mean()
    A_rf = area * socio.loc[p, 'rainfed_share'] if p in socio.index else np.nan
    loss = np.maximum(0, trend - g.yield_t_ha.values) * A_rf * price_t
    resid_cv = np.std(g.yield_t_ha.values - trend, ddof=1) / np.mean(trend)
    out = dict(adm2_pcode=p, n_years=len(g), rainfed_wheat_ha=A_rf, yield_instability_cv=resid_cv)
    for nm, sai in [('annual', SAI[p]), ('rabi', SAI_rabi[p])]:
        x = sai.reindex(g.year).values; ok = np.isfinite(x) & np.isfinite(loss)
        if ok.sum() < 20 or not np.isfinite(A_rf):
            continue
        res = sm.OLS(loss[ok], sm.add_constant(x[ok])).fit()
        s05 = np.nanpercentile(sai.loc[1901:2025], 5)
        out[f'var95_pkr_{nm}'] = max(0.0, res.params[0] + res.params[1] * s05)
        out[f'slope_{nm}'] = res.params[1]; out[f'slope_p_{nm}'] = res.pvalues[1]
    var_rows.append(out)
VAR95 = pd.DataFrame(var_rows).set_index('adm2_pcode'); VAR95.to_csv(DRES / 'value_at_risk_wheat.csv')
D = D.join(VAR95[['var95_pkr_annual', 'var95_pkr_rabi', 'yield_instability_cv', 'slope_annual', 'slope_p_annual']])
v = D.var95_pkr_annual.dropna()
KEY['var_n_districts'] = int(v.size)
KEY['var_total_bn_pkr'] = round(float(v.sum() / 1e9), 2)
KEY['var_rabi_total_bn_pkr'] = round(float(D.var95_pkr_rabi.dropna().sum() / 1e9), 2)
KEY['var_share_top20pct_districts_pct'] = round(100 * float(v.nlargest(int(np.ceil(0.2 * v.size))).sum() / v.sum()), 1) if v.sum() > 0 else None
KEY['var_n_negative_sai_slope_p05'] = int(((D.slope_annual < 0) & (D.slope_p_annual < 0.05)).sum())
KEY['var_top5'] = [f'{NAME[p]} ({PROV[p]})' for p in v.nlargest(5).index]

# %% [markdown]
# ### 12.2 Allocation of a PKR 10 billion adaptation budget under four rules
# The budget *B* is shared among the ranked districts in proportion to (a) TOPSIS closeness, (b) population, (c) equal shares
# and (d) rain-fed area. Each rule is evaluated with two metrics:
# - the share of *B* reaching **high-risk districts** and the PKR per high-risk resident. High-risk districts are the lowest
#   quintile of RRI 2001–2025, a hazard-only definition independent of exposure and vulnerability.
# - **VaR covered per PKR** = $\sum_i\min(a_i,\mathrm{VaR}_{95,i})/B$.

# %%
hr_set = set(RRI['2001-2025'].loc[D.index].nsmallest(int(np.ceil(0.2 * m_))).index)
rules = {'TOPSIS priority': D.topsis, 'Population': D.E_population, 'Equal shares': pd.Series(1.0, index=D.index),
         'Rain-fed area': D.E_rainfed_ha}
alloc_rows = []
for rname, basis in rules.items():
    a = BUDGET_PKR * basis / basis.sum()
    hr_mask = D.index.isin(hr_set)
    var_cov = np.nansum(np.minimum(a.values, D.var95_pkr_annual.fillna(0).values)) / BUDGET_PKR
    alloc_rows.append(dict(rule=rname, share_to_high_risk_pct=100 * a[hr_mask].sum() / BUDGET_PKR,
                           pkr_per_high_risk_resident=a[hr_mask].sum() / D.E_population[hr_mask].sum(),
                           var_covered_per_pkr=var_cov))
ALLOC = pd.DataFrame(alloc_rows).round(4); ALLOC.to_csv(TAB / 'T11_allocation_comparison.csv', index=False); print(ALLOC)
for _, r in ALLOC.iterrows():
    k = r.rule.split()[0].lower()
    KEY[f'alloc_{k}_share_high_risk_pct'] = round(float(r.share_to_high_risk_pct), 1)
    KEY[f'alloc_{k}_pkr_per_high_risk_resident'] = round(float(r.pkr_per_high_risk_resident), 1)
    KEY[f'alloc_{k}_var_covered_per_pkr'] = round(float(r.var_covered_per_pkr), 3)
KEY['alloc_n_high_risk_districts'] = len(hr_set)

# %% [markdown]
# ### 12.3 Validation of the priority
# Spearman correlation of TOPSIS closeness with (i) wheat-yield instability (CV of LOWESS residuals, 1982–2025) and (ii) the
# share of NDMC monthly bulletins (2021–2026) that declare a district in drought.

# %%
decl = pd.Series(0, index=PC, dtype=float)
for s_ in ndmc.districts.fillna(''):
    for p in [x for x in s_.split(';') if x]:
        if p in decl.index:
            decl[p] += 1
decl = decl / len(ndmc)
D['ndmc_declared_share'] = decl.reindex(D.index)
vy = D[['topsis', 'yield_instability_cv']].dropna(); vn = D[['topsis', 'ndmc_declared_share']].dropna()
r1 = stats.spearmanr(vy.topsis, vy.yield_instability_cv); r2 = stats.spearmanr(vn.topsis, vn.ndmc_declared_share)
KEY['valid_priority_vs_yield_instability'] = dict(rho=round(float(r1[0]), 3), p=round(float(r1[1]), 4), n=len(vy))
KEY['valid_priority_vs_ndmc'] = dict(rho=round(float(r2[0]), 3), p=round(float(r2[1]), 4), n=len(vn))
KEY['ndmc_n_bulletins'] = len(ndmc)
D.to_csv(DRES / 'decision_priority_districts.csv')
print({k: v for k, v in KEY.items() if k.startswith(('decision', 'var_', 'valid_', 'entropy'))})

# %% [markdown]
# ## 13. Future outlook (NEX-GDDP-CMIP6, 2041–2070)
# For each GCM (excluding TaiESM1 and the duplicate GFDL-CM4_gr2, as in Paper 3), the raw RRI components (reliability, CV, PCI,
# mean below-average run length, and Sen slope with modified-MK significance) are computed from district annual totals for
# 1985–2014 (historical) and 2041–2070 (SSP2-4.5, SSP5-8.5).
#
# The multi-model median change of each raw component is added to the observed 2001–2025 component. The result is normalised
# with the observed bounds (clipped to 0–1), giving a future RRI and hazard H₁. Exposure, vulnerability, drying and entropy
# weights are held at present-day values, so the change in priority reflects the rainfall signal only. A district "enters" the
# top quintile if it is in the future top quintile but not the present one. Robustness is the share of GCMs in which, with that
# GCM's own changes, the district is in the top quintile.

# %%
NEXD = DS / 'nex'
models = sorted({f.name.rsplit('_', 1)[0] for f in NEXD.glob('*.parquet')} - {'TaiESM1', 'GFDL-CM4_gr2'})
def raw_components(ann, mon):
    s = (ann - ann.mean()) / ann.std(ddof=1)
    pcis = pci_year(mon)
    out = pd.DataFrame({'rel': (ann >= 0.75 * ann.mean()).mean(), 'cv': 100 * ann.std(ddof=1) / ann.mean(), 'pci': pcis.mean(),
                        'run': s.apply(lambda c: mean_run(c.values))})
    return out

cache_f = CACHE / 'nex_component_changes.parquet'
if cache_f.exists():
    FUT = pd.read_parquet(cache_f)
else:
    rows = []
    for mdl in models:
        try:
            h = pd.read_parquet(NEXD / f'{mdl}_historical.parquet')[PC].loc['1985':'2014']
        except Exception:
            continue
        hm = h.resample('MS').sum(min_count=25); ha = hm.groupby(hm.index.year).sum(min_count=12)
        ch = raw_components(ha, hm)
        for scen in ('ssp245', 'ssp585'):
            f = NEXD / f'{mdl}_{scen}.parquet'
            if not f.exists():
                continue
            fu = pd.read_parquet(f)[PC].loc['2041':'2070']
            fm = fu.resample('MS').sum(min_count=25); fa = fm.groupby(fm.index.year).sum(min_count=12)
            cf = raw_components(fa, fm)
            for p in PC:
                rows.append(dict(model=mdl, scenario=scen, adm2_pcode=p, **{f'd_{k}': cf.loc[p, k] - ch.loc[p, k] for k in ('rel', 'cv', 'pci', 'run')},
                                 d_mean_pct=100 * (fa[p].mean() / ha[p].mean() - 1)))
    FUT = pd.DataFrame(rows); FUT.to_parquet(cache_f)
KEY['future_n_models'] = int(FUT.model.nunique())

obs3 = C[C.period == '2001-2025'].set_index('adm2_pcode')
def future_hazard(delta):
    f = obs3[['rel', 'cv', 'pci', 'run', 'decline', 'slope_abs']].copy()
    for k in ('rel', 'cv', 'pci', 'run'):
        f[k] = f[k] + delta[f'd_{k}'].reindex(f.index)
    f['rel'] = f.rel.clip(0, 1); f['cv'] = f.cv.clip(lower=0); f['run'] = f.run.clip(lower=0)
    return 1 - rri_components(f).mean(1)

fut_rows = []; entering = {}
for scen in ('ssp245', 'ssp585'):
    sub = FUT[FUT.scenario == scen]
    med = sub.groupby('adm2_pcode')[['d_rel', 'd_cv', 'd_pci', 'd_run', 'd_mean_pct']].median()
    Xf = X.copy(); Xf['H_rri'] = future_hazard(med).reindex(Xf.index)
    cf = topsis(Xf, W_ENT); topf = cf >= cf.quantile(0.8)
    votes = pd.Series(0.0, index=D.index)
    for mdl, g in sub.groupby('model'):
        Xm = X.copy(); Xm['H_rri'] = future_hazard(g.set_index('adm2_pcode')).reindex(Xm.index)
        cm = topsis(Xm, W_ENT); votes += (cm >= cm.quantile(0.8)).astype(float)
    votes /= sub.model.nunique()
    new = topf & ~D.top_quintile
    entering[scen] = [f'{NAME[p]} ({PROV[p]})' for p in D.index[new]]
    fut_rows.append(pd.DataFrame({'scenario': scen, 'topsis_future': cf, 'top_quintile_future': topf, 'model_agreement_top': votes,
                                  'd_mean_pct_median': med.d_mean_pct.reindex(D.index), 'd_cv_median': med.d_cv.reindex(D.index),
                                  'd_pci_median': med.d_pci.reindex(D.index)}))
    KEY[f'future_{scen}_n_entering_top'] = int(new.sum()); KEY[f'future_{scen}_entering'] = entering[scen]
    KEY[f'future_{scen}_n_robust_top_ge_2_3_models'] = int((votes >= 2 / 3).sum())
    KEY[f'future_{scen}_median_change_mean_pct'] = round(float(med.d_mean_pct.median()), 1)
    KEY[f'future_{scen}_n_districts_cv_increase'] = int((med.d_cv > 0).sum())
FUTD = pd.concat(fut_rows).rename_axis('adm2_pcode').reset_index(); FUTD.to_csv(DRES / 'future_priority_2041_2070.csv', index=False)
print({k: v for k, v in KEY.items() if k.startswith('future')})

# %% [markdown]
# ## 5. Trend analysis
# Monotonic trends are tested for every district, season (Annual, JJAS, DJF, MAM, ON, Rabi), period (1901–2025, 1901–1950,
# 1951–2000, 2001–2025), dataset (CRU, GPCC) and screening (all years / gauge-supported years only).
#
# **Mann–Kendall (Mann 1945):**
# $$S=\sum_{i=1}^{n-1}\sum_{j=i+1}^{n}\operatorname{sgn}(x_j-x_i)$$
# **Modified MK (Hamed & Rao 1998)**, with the variance inflated for significant lag-*k* rank autocorrelations ρ_k:
# $$\operatorname{Var}^*(S)=\operatorname{Var}(S)\left[1+\frac{2}{n(n-1)(n-2)}\sum_{k=1}^{n-1}(n-k)(n-k-1)(n-k-2)\rho_k\right]$$
# **Trend-free pre-whitening (Yue et al. 2002)** is used as the alternative correction.
#
# **Sen's slope:** $\beta=\operatorname{median}\{(x_j-x_i)/(j-i)\}$, reported in mm decade⁻¹ and in % of the 1961–1990 mean per
# decade.
#
# **Innovative trend analysis (Şen 2012):** the sorted first half (*x*) is compared with the sorted second half (*y*), giving
# $s=2(\bar y_2-\bar y_1)/n$. Mean differences are also reported separately for the low, middle and high thirds.
#
# **Pettitt** gives the most probable change year.
#
# Field significance: Benjamini–Hochberg FDR at α_FDR = 0.10 across the 160 districts within each combination of dataset,
# season, period, screening and test. Series with fewer than 20 valid years are not tested. Pymannkendall drops missing years,
# so the supported-only series are tested on the retained years.

# %%
from statsmodels.stats.multitest import multipletests

def ita(x):
    x = x[np.isfinite(x)]; n = len(x); h = n // 2
    a, b = np.sort(x[:h]), np.sort(x[n - h:])
    s = 2 * (b.mean() - a.mean()) / n
    third = max(1, h // 3)
    return s, (b[:third] - a[:third]).mean(), (b[third:h - third] - a[third:h - third]).mean(), (b[h - third:] - a[h - third:]).mean()

def trend_row(x, years, base_mean):
    ok = np.isfinite(x)
    if ok.sum() < 20:
        return None
    xs = x[ok]
    o = mk.original_test(x); hr = mk.hamed_rao_modification_test(x); tf = mk.trend_free_pre_whitening_modification_test(x)
    sen = mk.sens_slope(xs).slope if ok.all() else stats.theilslopes(xs, years[ok])[0]
    s_ita, lo, mid, hi = ita(x)
    K, t, pp = pettitt(xs)
    return dict(n=int(ok.sum()), mk_z=o.z, mk_p=o.p, mmk_z=hr.z, mmk_p=hr.p, tfpw_z=tf.z, tfpw_p=tf.p,
                sen_mm_per_yr=sen, sen_mm_dec=10 * sen, sen_pct_dec=100 * 10 * sen / base_mean if base_mean > 0 else np.nan,
                ita_slope=s_ita, ita_low=lo, ita_mid=mid, ita_high=hi, pettitt_year=int(years[ok][t]), pettitt_p=pp)

cache_t = CACHE / 'trends_all.parquet'
if cache_t.exists():
    TR = pd.read_parquet(cache_t)
else:
    rows = []
    for dsn in [d for d in ('CRU', 'GPCC') if d in SER]:
        for s in SEASONS:
            ser = SER[dsn][s]
            base = ser.loc[BASE[0]:BASE[1]].mean()
            for per, (y0, y1) in PERIODS.items():
                sub = ser.loc[y0:y1]
                for scr in ('all', 'supported'):
                    data = sub if scr == 'all' else sub.where(SUPPORTED.loc[sub.index, PC].values)
                    for p in PC:
                        r = trend_row(data[p].values.astype(float), data.index.values.astype(float), base[p])
                        if r:
                            r.update(dataset=dsn, season=s, period=per, screening=scr, adm2_pcode=p)
                            rows.append(r)
    TR = pd.DataFrame(rows)
    for col in ('mk_p', 'mmk_p', 'tfpw_p'):
        TR[col.replace('_p', '_q')] = TR.groupby(['dataset', 'season', 'period', 'screening'])[col].transform(
            lambda p: multipletests(p.fillna(1), alpha=ALPHA_FDR, method='fdr_bh')[1])
    TR.to_parquet(cache_t)
TR['province'] = TR.adm2_pcode.map(PROV)
TR['sig_mmk'] = TR.mmk_q <= ALPHA_FDR
TR['sig_tfpw'] = TR.tfpw_q <= ALPHA_FDR
TR.to_csv(DRES / 'trends_all_districts_seasons_periods.csv', index=False)
print(TR.shape)

def count_sig(dsn=PRIMARY, s='Annual', per='1901-2025', scr='all', col='sig_mmk'):
    t = TR[(TR.dataset == dsn) & (TR.season == s) & (TR.period == per) & (TR.screening == scr)]
    return int((t[col] & (t.sen_mm_dec > 0)).sum()), int((t[col] & (t.sen_mm_dec < 0)).sum()), len(t)

summ = []
for dsn in [d for d in ('CRU', 'GPCC') if d in SER]:
    for s in SEASONS:
        for per in PERIODS:
            for scr in ('all', 'supported'):
                up, dn, n = count_sig(dsn, s, per, scr)
                t = TR[(TR.dataset == dsn) & (TR.season == s) & (TR.period == per) & (TR.screening == scr)]
                summ.append(dict(dataset=dsn, season=s, period=per, screening=scr, n=n, sig_increase=up, sig_decrease=dn,
                                 pct_positive_slope=round(100 * (t.sen_mm_dec > 0).mean(), 1),
                                 median_sen_pct_dec=round(t.sen_pct_dec.median(), 2)))
SUMM = pd.DataFrame(summ); SUMM.to_csv(TAB / 'T4_trend_summary.csv', index=False)
print(SUMM[(SUMM.dataset == PRIMARY) & (SUMM.season.isin(['Annual', 'JJAS'])) & (SUMM.screening == 'all')].to_string(index=False))

# key numbers: H1 (sub-period reversal) and gauge-screening effect (H4)
ann = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.screening == 'all')].pivot(index='adm2_pcode', columns='period', values='sen_mm_dec')
for per in PERIODS:
    up, dn, n = count_sig(PRIMARY, 'Annual', per, 'all')
    KEY[f'annual_{per}_sig_increase'] = up; KEY[f'annual_{per}_sig_decrease'] = dn
    KEY[f'annual_{per}_pct_positive'] = round(100 * float((ann[per] > 0).mean()), 1)
    KEY[f'annual_{per}_median_sen_pct_dec'] = float(SUMM.query("dataset==@PRIMARY and season=='Annual' and period==@per and screening=='all'").median_sen_pct_dec.iloc[0])
tf = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.period == '1901-2025') & (TR.screening == 'all')]
KEY['annual_full_sig_by_province'] = {pv: {'increase': int((g.sig_mmk & (g.sen_mm_dec > 0)).sum()), 'decrease': int((g.sig_mmk & (g.sen_mm_dec < 0)).sum()),
                                           'n': int(len(g))} for pv, g in tf.groupby('province')}
for s_ in ['JJAS', 'DJF', 'Rabi']:
    up_, dn_, _ = count_sig(PRIMARY, s_, '1901-2025', 'all'); KEY[f'{s_}_1901-2025_sig_increase'] = up_; KEY[f'{s_}_1901-2025_sig_decrease'] = dn_
pattern = (ann['1901-1950'] > 0) & (ann['1951-2000'] < 0) & (ann['2001-2025'] > 0)
KEY['n_districts_katsina_pattern_pos_neg_pos'] = int(pattern.sum())
sign_change = (np.sign(ann['1901-1950']) != np.sign(ann['1951-2000'])) | (np.sign(ann['1951-2000']) != np.sign(ann['2001-2025']))
KEY['n_districts_any_subperiod_sign_reversal'] = int(sign_change.sum())
up_a, dn_a, _ = count_sig(PRIMARY, 'Annual', '1901-2025', 'all'); up_s, dn_s, _ = count_sig(PRIMARY, 'Annual', '1901-2025', 'supported')
KEY['gauge_screen_sig_all'] = up_a + dn_a; KEY['gauge_screen_sig_supported'] = up_s + dn_s
both = TR[(TR.dataset == PRIMARY) & (TR.season == 'Annual') & (TR.period == '1901-2025')].pivot(index='adm2_pcode', columns='screening', values='sig_mmk')
KEY['gauge_screen_n_districts_significance_changed'] = int((both['all'] != both['supported']).sum())
agree = TR[(TR.dataset == PRIMARY) & (TR.screening == 'all')]
KEY['mmk_vs_tfpw_agreement_pct'] = round(100 * float((agree.sig_mmk == agree.sig_tfpw).mean()), 1)
print({k: v for k, v in KEY.items() if k.startswith(('annual_', 'n_districts_k', 'n_districts_a', 'gauge_screen', 'mmk_vs'))})

# %% [markdown]
# ## 6. Moving-window trend matrices
# For each province, area-weighted mean annual rainfall is computed from the district series. The Sen slope (% of the
# 1961–1990 mean per decade) and the modified-MK p-value are evaluated for every start year *a* and end year *b* with
# *b* − *a* + 1 ≥ 30. The resulting matrix shows how strongly the sign and size of the "trend" depend on the chosen window.

# %%
def area_mean(df, cols):
    """Area-weighted mean; NaN for a year if any district in the group is missing (no silent zero-filling)."""
    w = AREA[cols]
    return (df[cols] * w).sum(1, min_count=len(cols)) / w.sum()

def province_mean(df):
    out = pd.DataFrame({pv: area_mean(df, list(g)) for pv, g in adm2.groupby('adm1_name').adm2_pcode})
    out['Pakistan'] = area_mean(df, PC)
    return out

PROV_ANN = province_mean(SER[PRIMARY]['Annual'])
cache_mw = CACHE / 'moving_window.parquet'
if cache_mw.exists():
    MW = pd.read_parquet(cache_mw)
else:
    rows = []
    for pv in PROV_ANN.columns:
        x = PROV_ANN[pv]; base = x.loc[BASE[0]:BASE[1]].mean()
        for a in range(1901, 2025 - 28):
            for b in range(a + 29, 2026):
                xs = x.loc[a:b].dropna().values
                if len(xs) < 30:
                    continue
                rows.append((pv, a, b, 100 * 10 * mk.sens_slope(xs).slope / base, mk.hamed_rao_modification_test(xs).p))
    MW = pd.DataFrame(rows, columns=['province', 'start', 'end', 'sen_pct_dec', 'mmk_p']); MW.to_parquet(cache_mw)
mw_s = MW.groupby('province').apply(lambda d: pd.Series({'n_windows': len(d), 'pct_positive': 100 * (d.sen_pct_dec > 0).mean(),
                                                          'pct_sig_pos': 100 * ((d.mmk_p < 0.05) & (d.sen_pct_dec > 0)).mean(),
                                                          'pct_sig_neg': 100 * ((d.mmk_p < 0.05) & (d.sen_pct_dec < 0)).mean()})).round(1)
mw_s.to_csv(TAB / 'T5_moving_window_summary.csv'); print(mw_s)
KEY['moving_window_pakistan_pct_positive'] = float(mw_s.loc['Pakistan', 'pct_positive'])
KEY['moving_window_pakistan_pct_sig_pos'] = float(mw_s.loc['Pakistan', 'pct_sig_pos'])
KEY['moving_window_pakistan_pct_sig_neg'] = float(mw_s.loc['Pakistan', 'pct_sig_neg'])
KEY['moving_window_n_windows_per_province'] = int(mw_s.n_windows.iloc[0])

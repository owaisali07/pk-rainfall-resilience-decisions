# %% [markdown]
# ## 14. Uncertainty and sensitivity
# **Confidence intervals:**
# - Sen slopes of 1901–2025 annual rainfall: residuals around the Sen line are resampled in moving blocks of 5 years, which
#   keeps short-range persistence; the line is added back and the slope re-estimated (1000 replicates). The interval is the
#   2.5–97.5th percentile.
# - RRI ranks in 2001–2025: years are resampled in 5-year blocks; components are recomputed with the fixed normalisation
#   bounds (trend safety held fixed); the 95% interval of each district's rank is reported.
#
# **Sensitivity:**
# - gauge screening (all vs supported years);
# - sub-period boundaries shifted by ±5 years;
# - modified MK vs TFPW;
# - RRI weights (equal vs PCA);
# - decision weights (entropy vs equal vs PCA).

# %%
def block_index(n, b, rng):
    starts = rng.integers(0, n - b + 1, int(np.ceil(n / b)))
    return np.concatenate([np.arange(s, s + b) for s in starts])[:n]

def sen_many(Y, t):
    i, j = np.triu_indices(len(t), 1)
    return np.median((Y[:, j] - Y[:, i]) / (t[j] - t[i]), axis=1)

rngb = np.random.default_rng(SEED)
t = A.index.values.astype(float); base_m = A.loc[BASE[0]:BASE[1]].mean()
ci_rows = []
for p in PC:
    x = A[p].values.astype(float)
    b = mk.sens_slope(x).slope; a0 = np.median(x - b * t); fit = a0 + b * t; res = x - fit
    R = np.array([res[block_index(len(x), 5, rngb)] for _ in range(N_BOOT)])
    bs = sen_many(fit[None, :] + R, t)
    lo, hi = np.percentile(bs, [2.5, 97.5])
    ci_rows.append(dict(adm2_pcode=p, sen_pct_dec=1000 * b / base_m[p], ci_lo_pct_dec=1000 * lo / base_m[p], ci_hi_pct_dec=1000 * hi / base_m[p]))
CI = pd.DataFrame(ci_rows).set_index('adm2_pcode'); CI['ci_excludes_zero'] = (CI.ci_lo_pct_dec > 0) | (CI.ci_hi_pct_dec < 0)
CI.to_csv(DRES / 'sen_slope_bootstrap_ci_1901_2025.csv')
KEY['boot_n_ci_excludes_zero'] = int(CI.ci_excludes_zero.sum())
KEY['boot_median_ci_width_pct_dec'] = round(float((CI.ci_hi_pct_dec - CI.ci_lo_pct_dec).median()), 2)

y0, y1 = PERIODS['2001-2025']; a3 = A.loc[y0:y1]; pci3 = PCI.loc[y0:y1]; s3 = SAI.loc[y0:y1]
tr3 = obs3.loc[PC]
ranks = []
for _ in range(N_BOOT):
    idx = block_index(len(a3), 5, rngb)
    aa, pp_, ss = a3.iloc[idx], pci3.iloc[idx], s3.iloc[idx]
    f = pd.DataFrame({'rel': (aa >= 0.75 * aa.mean()).mean(), 'cv': 100 * aa.std(ddof=1) / aa.mean(), 'pci': pp_.mean(),
                      'run': ss.apply(lambda c: mean_run(c.values)), 'decline': tr3.decline, 'slope_abs': tr3.slope_abs})
    ranks.append(rri_components(f).mean(1).rank(ascending=True).values)
ranks = np.array(ranks)
RANKCI = pd.DataFrame({'rank_rri_2001_2025': RRI['2001-2025'].rank().values, 'rank_lo': np.percentile(ranks, 2.5, axis=0),
                       'rank_hi': np.percentile(ranks, 97.5, axis=0)}, index=PC)
RANKCI.to_csv(DRES / 'rri_rank_bootstrap_ci.csv')
KEY['rri_rank_ci_median_width'] = float(np.median(RANKCI.rank_hi - RANKCI.rank_lo))
low20 = RRI['2001-2025'].nsmallest(32).index
KEY['rri_lowest_quintile_rank_hi_le_64'] = int((RANKCI.loc[low20, 'rank_hi'] <= 64).sum())

# sub-period boundary shifts (±5 years)
sens = []
for shift in (-5, 5):
    per = {'P1': (1901, 1950 + shift), 'P2': (1951 + shift, 2000 + shift), 'P3': (2001 + shift, 2025)}
    cc = []
    for nm, (a_, b_) in per.items():
        aa = A.loc[a_:b_]; ss = SAI.loc[a_:b_]
        for p in PC:
            hr = mk.hamed_rao_modification_test(aa[p].values)
            cc.append(dict(adm2_pcode=p, period=nm, rel=(aa[p] >= 0.75 * aa[p].mean()).mean(), cv=100 * aa[p].std(ddof=1) / aa[p].mean(),
                           pci=PCI.loc[a_:b_, p].mean(), run=mean_run(ss[p].values), p=hr.p,
                           slope_abs=abs(1000 * mk.sens_slope(aa[p].values).slope / base_m[p]), neg=mk.sens_slope(aa[p].values).slope < 0))
    cc = pd.DataFrame(cc)
    cc['q'] = cc.groupby('period').p.transform(lambda v: multipletests(v.fillna(1.0), method='fdr_bh')[1]); cc['decline'] = (cc.q <= ALPHA_FDR) & cc.neg
    cc['RRI'] = rri_components(cc).mean(1)
    rr = cc.pivot(index='adm2_pcode', columns='period', values='RRI').loc[PC]
    d_new = rr.P3 - rr.P2; d_old = dRRI['d_2001_2025_vs_1951_2000']
    sens.append(dict(test=f'sub-period boundaries {shift:+d} yr', spearman_RRI_P3=stats.spearmanr(rr.P3, RRI['2001-2025'])[0],
                     dRRI_sign_agreement_pct=100 * (np.sign(d_new) == np.sign(d_old)).mean()))
SENS = pd.DataFrame(sens)
extra = pd.DataFrame([
    dict(test='gauge screening: significant annual trends 1901-2025 (all vs supported)', value=f"{KEY['gauge_screen_sig_all']} vs {KEY['gauge_screen_sig_supported']}"),
    dict(test='MMK vs TFPW significance agreement (%)', value=KEY['mmk_vs_tfpw_agreement_pct']),
    dict(test='RRI equal vs PCA weights (Spearman, 2001-2025)', value=KEY['rri_spearman_equal_vs_pca_2001_2025']),
    dict(test='TOPSIS entropy vs equal weights (Spearman)', value=KEY['decision_spearman_entropy_vs_equal']),
    dict(test='TOPSIS entropy vs PCA weights (Spearman)', value=KEY['decision_spearman_entropy_vs_pca'])])
pd.concat([SENS.round(3), extra]).to_csv(TAB / 'T12_sensitivity.csv', index=False)
for _, r in SENS.iterrows():
    k = 'minus5' if '-5' in r.test else 'plus5'
    KEY[f'sens_boundary_{k}_spearman'] = round(float(r.spearman_RRI_P3), 3); KEY[f'sens_boundary_{k}_dRRI_sign_agree_pct'] = round(float(r.dRRI_sign_agreement_pct), 1)
print(pd.concat([SENS.round(3), extra]).to_string(index=False))

# %% [markdown]
# ## 3. Gauge support and reliable-start year
# CRU TS relaxes towards the 1961–1990 climatology wherever no station lies within the correlation-decay distance, and GPCC
# interpolates across empty cells. Values without gauges behind them can create artificial "no trend" results and suppress
# variability. For each district-month we therefore record whether at least one contributing gauge lies within the district
# buffered by 0.5°, in CRU (`stn` ≥ 1) and in GPCC (`numgauge` ≥ 1; Monitoring `s` ≥ 1 for 2021–2025).
#
# - A district-year is **supported** when at least 9 of its 12 months have gauge support in **both** datasets.
# - The **reliable-start year** is the first year *Y* such that at least 90% of the years from *Y* to 2025 are supported.

# %%
YEARS = np.arange(1901, 2026)
def monthly_flags(var):
    return get(var).loc['1901':'2025'] if f'{var}|PK101' in M.columns else None

g_cru = monthly_flags('CRU_gauge'); g_gp = monthly_flags('GPCC_gauge')
if g_gp is not None and 'MON_gauge|PK101' in M.columns:
    g_gp = pd.concat([g_gp.loc[:'2020'], get('MON_gauge').loc['2021':'2025']])
if g_cru is not None and g_gp is not None:
    both = (g_cru.reindex(g_gp.index).fillna(0) > 0) & (g_gp > 0)
    SUPPORTED = (both.groupby(both.index.year).sum() >= 9).reindex(YEARS, fill_value=False)
else:
    SUPPORTED = pd.DataFrame(True, index=YEARS, columns=PC); MISSING['gauge_support'] = 'one gauge-count source missing'

def reliable_start(col):
    s = col.values.astype(float)
    for i in range(len(s)):
        if s[i:].mean() >= 0.90:
            return int(YEARS[i])
    return np.nan

RELIABLE = SUPPORTED.apply(reliable_start)
gs = pd.DataFrame({'reliable_start_year': RELIABLE, 'share_supported_1901_2025': SUPPORTED.mean(),
                   'share_supported_1901_1950': SUPPORTED.loc[1901:1950].mean(), 'province': pd.Series(PROV)})
gs.to_csv(DRES / 'gauge_support_by_district.csv')
prov_gs = gs.groupby('province')[['share_supported_1901_1950', 'share_supported_1901_2025']].mean().round(3)
prov_gs['median_reliable_start'] = gs.groupby('province').reliable_start_year.median()
prov_gs.to_csv(TAB / 'T2_gauge_support_by_province.csv'); print(prov_gs)
KEY['gauge_supported_share_1901_1950_pct'] = round(100 * float(SUPPORTED.loc[1901:1950].values.mean()), 1)
KEY['gauge_supported_share_1951_2000_pct'] = round(100 * float(SUPPORTED.loc[1951:2000].values.mean()), 1)
KEY['gauge_supported_share_2001_2025_pct'] = round(100 * float(SUPPORTED.loc[2001:2025].values.mean()), 1)
KEY['reliable_start_median'] = float(np.nanmedian(RELIABLE))
KEY['reliable_start_iqr'] = [float(np.nanpercentile(RELIABLE, 25)), float(np.nanpercentile(RELIABLE, 75))]
KEY['n_districts_reliable_before_1951'] = int((RELIABLE <= 1950).sum())
KEY['n_districts_never_reliable'] = int(RELIABLE.isna().sum())
print({k: KEY[k] for k in KEY if k.startswith(('gauge', 'reliable', 'n_districts_r', 'n_districts_n'))})

# %% [markdown]
# ## 4. Homogeneity of annual totals
# Four tests are applied to each district's annual series for 1901–2025, in both CRU and GPCC.
#
# - **Pettitt:** $U_t=\sum_{i=1}^{t}\sum_{j=t+1}^{n}\operatorname{sgn}(x_i-x_j)$, $K=\max_t|U_t|$, $p\approx2\exp\!\left(-6K^2/(n^3+n^2)\right)$.
# - **SNHT (Alexandersson 1986):** with $z_i=(x_i-\bar x)/s$, $T(k)=k\,\bar z_1^2+(n-k)\,\bar z_2^2$ and $T_0=\max_k T(k)$.
# - **Buishand range:** $S_k=\sum_{i\le k}(x_i-\bar x)$, $R=(\max_k S_k-\min_k S_k)/s$, statistic $R/\sqrt n$.
# - **Von Neumann ratio:** $N=\sum_{i=1}^{n-1}(x_i-x_{i+1})^2\big/\sum_{i=1}^{n}(x_i-\bar x)^2$. The expected value is 2 under
#   homogeneity; small values indicate a break.
#
# The SNHT, Buishand and von Neumann critical values come from 20 000 Monte Carlo series of independent normal values of the
# same length (seed 42). Computing them directly is faster and more transparent than relying on a package, and no package
# implements the von Neumann ratio.
#
# A break is **accepted** when at least two of the four tests reject homogeneity at α = 0.05. The break year is the median of
# the break years from the rejecting change-point tests (Pettitt, SNHT, Buishand). Each accepted break is compared with the
# gauge-count record: it is "gauge-coincident" if the mean number of contributing gauges changes by more than 50% between the
# 10 years before and after the break.

# %%
def pettitt(x):
    n = len(x); s = np.sign(x[:, None] - x[None, :])
    U = np.array([s[:t + 1, t + 1:].sum() for t in range(n - 1)])
    K = np.abs(U).max(); t = int(np.abs(U).argmax())
    return K, t, min(1.0, 2 * np.exp(-6 * K ** 2 / (n ** 3 + n ** 2)))

def snht(x):
    z = (x - x.mean()) / x.std(ddof=1); n = len(x)
    T = np.array([k * z[:k].mean() ** 2 + (n - k) * z[k:].mean() ** 2 for k in range(1, n)])
    return T.max(), int(T.argmax())

def buishand(x):
    S = np.cumsum(x - x.mean()); R = (S.max() - S.min()) / x.std(ddof=1)
    return R / np.sqrt(len(x)), int(np.abs(S).argmax())

def vonneumann(x):
    return np.sum(np.diff(x) ** 2) / np.sum((x - x.mean()) ** 2)

_NULL = {}
def null(n, nsim=20000):
    if n not in _NULL:
        r = np.random.default_rng(SEED)
        sims = r.standard_normal((nsim, n))
        _NULL[n] = dict(snht=np.quantile([snht(s)[0] for s in sims], 0.95),
                        buis=np.quantile([buishand(s)[0] for s in sims], 0.95),
                        vn=np.quantile([vonneumann(s) for s in sims], 0.05))
    return _NULL[n]

def homog(x, years):
    ok = np.isfinite(x); x, years = x[ok], years[ok]; n = len(x)
    if n < 30:
        return None
    c = null(n)
    K, tp, pp = pettitt(x); Ts, ts = snht(x); Rb, tb = buishand(x); N = vonneumann(x)
    rej = {'pettitt': pp < 0.05, 'snht': Ts > c['snht'], 'buishand': Rb > c['buis'], 'vonneumann': N < c['vn']}
    yrs = [years[t] for name, t in [('pettitt', tp), ('snht', ts), ('buishand', tb)] if rej[name]]
    nrej = int(sum(rej.values()))
    return dict(n=n, pettitt_p=pp, pettitt_year=int(years[tp]), snht_T0=Ts, snht_crit=c['snht'], buishand=Rb, buishand_crit=c['buis'],
                vonneumann=N, vn_crit=c['vn'], n_reject=nrej, break_accepted=nrej >= 2,
                break_year=int(np.median(yrs)) if (nrej >= 2 and yrs) else np.nan,
                class_wijngaard='useful' if nrej <= 1 else ('doubtful' if nrej == 2 else 'suspect'))

stn_sum = {'CRU': get('CRU_stn_sum').loc['1901':'2025'] if 'CRU_stn_sum|PK101' in M.columns else None,
           'GPCC': get('GPCC_ng_sum').loc['1901':'2020']}
HOM = []
for dsn in [d for d in ('CRU', 'GPCC') if d in SER]:
    ann = SER[dsn]['Annual']
    gcount = stn_sum[dsn].groupby(stn_sum[dsn].index.year).mean() if stn_sum[dsn] is not None else None
    for p in PC:
        r = homog(ann[p].values.astype(float), ann.index.values)
        if r is None:
            continue
        r.update(dataset=dsn, adm2_pcode=p, province=PROV[p])
        if r['break_accepted'] and gcount is not None and np.isfinite(r['break_year']):
            b = int(r['break_year']); before = gcount[p].loc[b - 10:b - 1].mean(); after = gcount[p].loc[b:b + 9].mean()
            r['gauge_before'], r['gauge_after'] = before, after
            r['gauge_coincident'] = bool(before == 0 or after == 0 or abs(np.log((after + 1e-9) / (before + 1e-9))) > np.log(1.5))
        HOM.append(r)
HOM = pd.DataFrame(HOM); HOM.to_csv(DRES / 'homogeneity_annual_1901_2025.csv', index=False)
hs = HOM.groupby('dataset').agg(n=('adm2_pcode', 'size'), breaks=('break_accepted', 'sum'),
                                gauge_coincident=('gauge_coincident', lambda s: int(s.fillna(False).sum())))
hs['pct_breaks'] = (100 * hs.breaks / hs.n).round(1); hs.to_csv(TAB / 'T3_homogeneity_summary.csv'); print(hs)
for dsn in hs.index:
    KEY[f'homog_{dsn}_pct_break'] = float(hs.loc[dsn, 'pct_breaks'])
    KEY[f'homog_{dsn}_n_break'] = int(hs.loc[dsn, 'breaks'])
    KEY[f'homog_{dsn}_n_gauge_coincident'] = int(hs.loc[dsn, 'gauge_coincident'])
    sub = HOM[(HOM.dataset == dsn) & HOM.break_accepted]
    KEY[f'homog_{dsn}_break_year_median'] = float(sub.break_year.median()) if len(sub) else None

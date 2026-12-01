# %% [markdown]
# ## 2. Area-weighted district aggregation (partial-cell weights)
# The weight of grid cell *c* in district *d* is the area of their intersection multiplied by cos(latitude), then normalised so
# that each district's weights sum to one:
#
# $$w_{dc}=\frac{A(d\cap c)\cos\varphi_c}{\sum_{c'}A(d\cap c')\cos\varphi_{c'}},\qquad P_d(t)=\sum_c w_{dc}\,P_c(t)$$
#
# Cells with missing values are excluded and the remaining weights renormalised. Gauge support (Section 3) uses a second,
# binary matrix of the cells that intersect each district buffered by 0.5°.

# %%
def weights(lats, lons, buffer=0.0, binary=False):
    lats, lons = np.asarray(lats, float), np.asarray(lons, float)
    dy, dx = abs(lats[1] - lats[0]), abs(lons[1] - lons[0])
    LA, LO = np.meshgrid(lats, lons, indexing='ij')
    cells = gpd.GeoDataFrame({'cell': np.arange(LA.size), 'lat': LA.ravel()},
                             geometry=[box(x - dx / 2, y - dy / 2, x + dx / 2, y + dy / 2) for y, x in zip(LA.ravel(), LO.ravel())],
                             crs='EPSG:4326')
    polys = adm2[['adm2_pcode', 'geometry']].copy()
    if buffer:
        polys['geometry'] = polys.geometry.buffer(buffer)
    cells = cells[cells.intersects(polys.union_all().envelope)]
    ov = gpd.overlay(cells, polys, how='intersection', keep_geom_type=True)
    ov['w'] = 1.0 if binary else ov.geometry.area * np.cos(np.deg2rad(ov.lat))
    rows = ov.adm2_pcode.map({p: i for i, p in enumerate(PC)}).values
    W = sp.csr_matrix((ov.w.values, (rows, ov.cell.values)), shape=(len(PC), LA.size))
    if binary:
        W.data[:] = 1.0
        return W
    return sp.diags(1 / np.asarray(W.sum(1)).ravel()) @ W

def agg(W, arr):
    """arr (time, ny, nx) -> (time, 160); NaN cells excluded with renormalised weights."""
    a = arr.reshape(arr.shape[0], -1).astype('float64'); m = np.isfinite(a)
    num = np.where(m, a, 0) @ W.T; den = m.astype('float64') @ W.T
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(den > 0.5, num / den, np.nan)

def any_gauge(Wbin, counts):
    """counts (time, ny, nx) -> (time, 160) True if any intersecting buffered cell has >= 1 gauge."""
    c = np.nan_to_num(counts.reshape(counts.shape[0], -1), nan=0.0)
    return ((c >= 1).astype('float64') @ Wbin.T) > 0

def to_df(arr, time):
    return pd.DataFrame(arr, index=pd.DatetimeIndex(pd.to_datetime(time)).to_period('M').to_timestamp(), columns=PC)

cache_m = CACHE / 'district_monthly.parquet'
if cache_m.exists():
    M = pd.read_parquet(cache_m)
else:
    parts = {}
    if cru is not None:
        Wc = weights(cru.lat, cru.lon); Wcb = weights(cru.lat, cru.lon, buffer=0.5, binary=True)
        parts['CRU_pre'] = to_df(agg(Wc, cru.pre.values), cru.time.values)
        parts['CRU_gauge'] = to_df(any_gauge(Wcb, cru.stn.values).astype(float), cru.time.values)
        parts['CRU_stn_sum'] = to_df(np.nan_to_num(cru.stn.values.reshape(cru.sizes['time'], -1)) @ Wcb.T, cru.time.values)
    Wg = weights(gpcc.lat, gpcc.lon); Wgb = weights(gpcc.lat, gpcc.lon, buffer=0.5, binary=True)
    parts['GPCC_pre'] = to_df(agg(Wg, gpcc.precip.values), gpcc.time.values)
    parts['GPCC_gauge'] = to_df(any_gauge(Wgb, gpcc.numgauge.values).astype(float), gpcc.time.values)
    parts['GPCC_ng_sum'] = to_df(np.nan_to_num(gpcc.numgauge.values.reshape(gpcc.sizes['time'], -1)) @ Wgb.T, gpcc.time.values)
    for nm, dsm in [('MON', gmon), ('MONOVL', gmon_ovl)]:
        if dsm is not None:
            Wm = weights(dsm.lat, dsm.lon); Wmb = weights(dsm.lat, dsm.lon, buffer=0.5, binary=True)
            parts[f'{nm}_pre'] = to_df(agg(Wm, dsm.p.values), dsm.time.values)
            parts[f'{nm}_gauge'] = to_df(any_gauge(Wmb, dsm.s.values).astype(float), dsm.time.values)
    M = pd.concat(parts, axis=1)
    M.columns = [f'{a}|{b}' for a, b in M.columns]
    M.to_parquet(cache_m)

def get(var):
    sub = M[[c for c in M.columns if c.startswith(var + '|')]].dropna(how='all')
    sub.columns = [c.split('|')[1] for c in sub.columns]
    return sub[PC]

CRU = get('CRU_pre') if 'CRU_pre|PK101' in M.columns else None
GPCC_full = get('GPCC_pre')
print('CRU district monthly', None if CRU is None else (CRU.shape, CRU.index[0].date(), CRU.index[-1].date()))
print('GPCC district monthly', GPCC_full.shape, GPCC_full.index[0].date(), GPCC_full.index[-1].date())

# %% [markdown]
# ### 2.1 Splicing GPCC Full Data (to 2020) with the Monitoring Product (2021–2025)
# The two GPCC products differ in resolution and station base. To avoid an artificial step in 2021, the Monitoring values are
# rescaled with a district- and calendar-month-specific ratio, estimated over the 2011–2020 overlap:
#
# $$P^{*}_{d,m}(t)=P^{\mathrm{mon}}_{d,m}(t)\,\frac{\overline{P}^{\,\mathrm{full}}_{d,m}(2011\text{–}2020)}{\overline{P}^{\,\mathrm{mon}}_{d,m}(2011\text{–}2020)}$$
#
# The ratio is used only where the overlap monthly mean is at least 1 mm; otherwise the Monitoring value is used unchanged.
# If the overlap file is missing, GPCC stops in 2020 and the gap is flagged.

# %%
GPCC = GPCC_full.copy()
GPCC_splice_note = 'GPCC ends 2020 (no monitoring data)'
if 'MON_pre|PK101' in M.columns and 'MONOVL_pre|PK101' in M.columns:
    mon, ovl = get('MON_pre'), get('MONOVL_pre')
    full_ovl = GPCC_full.loc['2011':'2020']
    r_full = full_ovl.groupby(full_ovl.index.month).mean(); r_mon = ovl.groupby(ovl.index.month).mean()
    ratio = (r_full / r_mon).where(r_mon >= 1.0, 1.0).clip(0.2, 5.0)
    adj = mon.copy()
    for m_ in range(1, 13):
        sel = adj.index.month == m_
        adj.loc[sel] = adj.loc[sel].values * ratio.loc[m_].values
    GPCC = pd.concat([GPCC_full.loc[:'2020'], adj.loc['2021':'2025']])
    corr_ovl = np.nanmean([np.corrcoef(full_ovl[p], ovl[p])[0, 1] for p in PC if full_ovl[p].std() > 0 and ovl[p].std() > 0])
    GPCC_splice_note = f'GPCC 2021-2025 from Monitoring v2022 rescaled by 2011-2020 monthly ratios (mean overlap r = {corr_ovl:.3f})'
    KEY['gpcc_overlap_mean_r'] = round(float(corr_ovl), 3)
elif 'MON_pre|PK101' in M.columns:
    MISSING['gpcc_splice'] = 'overlap 2011-2020 unavailable; GPCC limited to 1891-2020'
print(GPCC_splice_note); print('GPCC spliced', GPCC.index[0].date(), '->', GPCC.index[-1].date())

# %% [markdown]
# ### 2.2 Seasonal and annual totals
# Annual = Jan–Dec; JJAS = June–September; MAM = March–May; ON = October–November. DJF and Rabi (October–April) are assigned to
# the year of their last month, i.e. the January–February and harvest year. A season is computed only when all of its months are
# present.

# %%
SEASON_MONTHS = {'Annual': list(range(1, 13)), 'JJAS': [6, 7, 8, 9], 'MAM': [3, 4, 5], 'ON': [10, 11],
                 'DJF': [12, 1, 2], 'Rabi': [10, 11, 12, 1, 2, 3, 4]}
def seasonal(mon):
    out = {}
    for s, months in SEASON_MONTHS.items():
        x = mon[mon.index.month.isin(months)].copy()
        yr = np.asarray(x.index.year)
        if s == 'Rabi':
            yr = yr + (x.index.month >= 10).astype(int)
        elif s == 'DJF':
            yr = yr + (x.index.month == 12).astype(int)
        cnt = x.groupby(yr).count(); tot = x.groupby(yr).sum(min_count=1)
        out[s] = tot.where(cnt == len(months))
    return out

SER = {}
if CRU is not None:
    SER['CRU'] = {s: v.loc[1901:2025] for s, v in seasonal(CRU).items()}
SER['GPCC'] = {s: v.loc[1901:2025] for s, v in seasonal(GPCC).items()}
for k, v in MONTHLY_MODERN.items():
    SER[k] = {s: d.loc[1981 if k != 'IMERG' else 2001:2025] for s, d in seasonal(v).items()}
PRIMARY = 'CRU' if 'CRU' in SER else 'GPCC'
if PRIMARY != 'CRU':
    MISSING['primary'] = 'CRU unavailable; GPCC used as primary'
A = SER[PRIMARY]['Annual']
print('primary dataset:', PRIMARY, '| annual series', A.shape, A.index.min(), '->', A.index.max())
print('national (area-weighted) mean annual rainfall 1961-1990:',
      round(float((A.loc[1961:1990].mean() * AREA[PC]).sum() / AREA[PC].sum()), 1), 'mm')
KEY['national_mean_annual_1961_1990_mm'] = round(float((A.loc[1961:1990].mean() * AREA[PC]).sum() / AREA[PC].sum()), 1)
KEY['district_mean_annual_range_1991_2020_mm'] = [round(float(A.loc[1991:2020].mean().min()), 1), round(float(A.loc[1991:2020].mean().max()), 1)]
for s in SEASONS:
    pd.concat({k: SER[k][s] for k in SER}, axis=1).to_parquet(DRES / f'district_{s}_totals_all_datasets.parquet')

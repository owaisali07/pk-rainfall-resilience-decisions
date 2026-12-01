# %% [markdown]
# ## 9. Dataset agreement
# Trends in annual rainfall are re-estimated with independent datasets (modified MK, FDR q ≤ 0.10):
# - **Century:** CRU and GPCC (Full Data + rescaled Monitoring), 1901–2025.
# - **Recent:** CRU, GPCC, CHIRPS, ERA5-Land and CPC for 1981–2025, and IMERG for 2001–2025 (IMERG starts in June 2000).
#
# For each district, agreement is the number of datasets that show a significant trend of the same sign.

# %%
def annual_trends(series, y0, y1, label):
    rows = []
    sub = series.loc[y0:y1]
    for p in PC:
        x = sub[p].values.astype(float)
        if np.isfinite(x).sum() < 20:
            continue
        hr = mk.hamed_rao_modification_test(x)
        rows.append(dict(adm2_pcode=p, dataset=label, p=hr.p, sen=mk.sens_slope(x[np.isfinite(x)]).slope))
    d = pd.DataFrame(rows); d['q'] = multipletests(d.p.fillna(1.0), method='fdr_bh')[1]   # NaN p (constant series) -> not significant
    d['sig_sign'] = np.where(d.q <= ALPHA_FDR, np.sign(d.sen), 0)
    return d

AG = []
if 'CRU' in SER:
    AG += [annual_trends(SER['CRU']['Annual'], 1901, 2025, 'CRU_1901_2025')]
AG += [annual_trends(SER['GPCC']['Annual'], 1901, 2025, 'GPCC_1901_2025')]
for k in [d for d in ('CRU', 'GPCC', 'CHIRPS', 'ERA5L', 'CPC') if d in SER]:
    AG.append(annual_trends(SER[k]['Annual'], 1981, 2025, f'{k}_1981_2025'))
AG.append(annual_trends(SER['IMERG']['Annual'], 2001, 2025, 'IMERG_2001_2025'))
AG = pd.concat(AG); AG.to_csv(DRES / 'dataset_agreement_trends.csv', index=False)
sig = AG.pivot(index='adm2_pcode', columns='dataset', values='sig_sign')
cent = [c for c in sig.columns if c.endswith('1901_2025')]
recent = [c for c in sig.columns if not c.endswith('1901_2025')]
agree_cent = (sig[cent].nunique(axis=1) == 1) & (sig[cent].abs().sum(1) == len(cent))
pos, neg = (sig[recent] > 0).sum(1), (sig[recent] < 0).sum(1)
agreement = pd.DataFrame({'century_CRU_GPCC_both_sig_same_sign': agree_cent, 'recent_n_sig_increase': pos, 'recent_n_sig_decrease': neg,
                          'recent_agreement': np.maximum(pos, neg)})
agreement.to_csv(DRES / 'dataset_agreement_by_district.csv')
KEY['agreement_century_n_districts_both_sig_same_sign'] = int(agree_cent.sum())
KEY['agreement_century_cru_sig'] = int((sig['CRU_1901_2025'] != 0).sum()) if 'CRU_1901_2025' in sig else None
KEY['agreement_century_gpcc_sig'] = int((sig['GPCC_1901_2025'] != 0).sum())
KEY['agreement_recent_n_districts_ge3_same_sign'] = int((agreement.recent_agreement >= 3).sum())
KEY['agreement_recent_n_districts_increase_ge3'] = int((pos >= 3).sum()); KEY['agreement_recent_n_districts_decrease_ge3'] = int((neg >= 3).sum())
KEY['agreement_recent_n_datasets'] = len(recent)
corr = {k: np.nanmedian([np.corrcoef(*pd.concat([SER[PRIMARY]['Annual'][p], SER[k]['Annual'][p]], axis=1).dropna().values.T)[0, 1]
                         for p in PC]) for k in ('GPCC', 'CHIRPS', 'ERA5L', 'CPC', 'IMERG') if k in SER}
KEY['median_r_annual_vs_primary'] = {k: round(float(v), 3) for k, v in corr.items()}
print({k: v for k, v in KEY.items() if k.startswith(('agreement', 'median_r'))})

# %% [markdown]
# ## 10. Teleconnections: wavelet power and coherence
# Province-mean JJAS and DJF rainfall (CRU, standardised) is analysed with the continuous Morlet wavelet transform (ω₀ = 6;
# Torrence & Compo 1998). Power is tested against an AR(1) red-noise background at 95%.
#
# Wavelet coherence (Grinsted et al. 2004) with four indices, each averaged over the same season:
# - Niño-3.4 (ERSSTv5, 1901–2025), computed from the ERSSTv5 grid as the 5°N–5°S, 170°–120°W mean anomaly relative to
#   1961–1990;
# - DMI (HadISST);
# - PDO (ERSSTv5);
# - AMO (Kaplan; ends in 2022).
#
# Coherence significance comes from 300 Monte Carlo AR(1) surrogates. The AR(1) coefficients are estimated directly as lag-1
# autocorrelations, clipped to [0, 0.95]; pycwt's internal estimator returned 0, 1 or NaN for some series. Significance levels
# are memoised for AR(1) pairs rounded to 0.05, to keep 300 surrogates per test within a feasible run time. The summary statistic is the share of the time–period
# plane within the cone of influence, in the 2–8-year band, where coherence is significant at 95%, plus the circular-mean
# phase in that band.

# %%
def read_psl_matrix(path, missing):
    rows = []
    for line in open(path, encoding='latin-1'):
        parts = line.split()
        if len(parts) == 13 and parts[0].isdigit():
            y = int(parts[0]); rows += [(pd.Timestamp(y, m + 1, 1), float(v)) for m, v in enumerate(parts[1:])]
    s = pd.Series(dict(rows)).sort_index(); return s.where(s > missing + 1)

IDX = {}
sst = xr.open_dataset(Path(r'D:/Papers/Paper 7/data_open/sst/ersst_v5_sst.mnmean.nc'))
lat = 'lat' if 'lat' in sst.dims else 'latitude'
box34 = sst.sst.sel({lat: slice(5, -5) if sst[lat][0] > sst[lat][-1] else slice(-5, 5)}).sel(lon=slice(190, 240)).mean([lat, 'lon']).to_series()
box34.index = pd.DatetimeIndex(box34.index).to_period('M').to_timestamp()
clim34 = box34.loc['1961':'1990'].groupby(box34.loc['1961':'1990'].index.month).mean()
IDX['Nino3.4'] = box34 - clim34.reindex(box34.index.month).values
IDX['DMI'] = read_psl_matrix(indices_txt['dmi_hadisst_long.txt'], -9999)
IDX['AMO'] = read_psl_matrix(indices_txt['amo_unsmoothed_long.txt'], -99.99)
pdo = pd.read_csv(indices_txt['pdo_ersstv5.txt'], skiprows=1, header=None, names=['date', 'pdo'])
pdo['date'] = pd.to_datetime(pdo.date.str.strip()); IDX['PDO'] = pdo.set_index('date').pdo.where(lambda v: v > -9)
def season_index(s, season):
    df = s.to_frame('v'); df['m'] = df.index.month; df['y'] = df.index.year
    if season == 'DJF':
        df = df[df.m.isin([12, 1, 2])]; df.loc[df.m == 12, 'y'] += 1; cnt = 3
    else:
        df = df[df.m.isin([6, 7, 8, 9])]; cnt = 4
    g = df.groupby('y').v; return g.mean().where(g.count() == cnt)

PROV_SEAS = {s: province_mean(SER[PRIMARY][s]) for s in ('JJAS', 'DJF')}   # includes the national ('Pakistan') mean
WAVE = {}; COH = []; SIGMEMO = {}
mother = pycwt.Morlet(6)
MC_COUNT = 20 if os.environ.get('P18_NODOWNLOAD') == '1' else 300   # 300 surrogates in the final run (Grinsted et al. 2004)
for s in ('JJAS', 'DJF'):
    for pv in PROV_SEAS[s].columns:
        y = PROV_SEAS[s][pv].loc[1901:2025].dropna(); yz = ((y - y.mean()) / y.std()).values
        alpha_r = float(np.clip(np.corrcoef(yz[:-1], yz[1:])[0, 1], 0, 0.95))   # direct lag-1 autocorrelation
        wave, scales, freqs, coi, _, _ = pycwt.cwt(yz, 1, 1 / 12, 2, -1, mother)
        power = np.abs(wave) ** 2
        signif, _ = pycwt.significance(1.0, 1, scales, 0, alpha_r, significance_level=0.95, wavelet=mother)
        WAVE[(s, pv)] = dict(years=y.index.values, period=1 / freqs, power=power, sig=power / signif[:, None], coi=coi)
        for iname, ser in IDX.items():
            ix = season_index(ser, s).reindex(y.index).dropna()
            if len(ix) < 60:
                continue
            yy = ((y.loc[ix.index] - y.loc[ix.index].mean()) / y.loc[ix.index].std()).values
            xx = ((ix - ix.mean()) / ix.std()).values
            np.random.seed(SEED)
            WCT, aWCT, wcoi, wfreq, _ = pycwt.wct(yy, xx, 1, dj=1 / 12, s0=2, J=-1, sig=False, wavelet='morlet', normalize=True)
            # AR(1) coefficients estimated directly (lag-1 autocorrelation, clipped to [0, 0.95]); pycwt's internal estimate
            # returned 0, 1 or NaN for some series. Significance from MC_COUNT surrogates, recomputed every time (no cache).
            a1 = float(np.clip(np.corrcoef(yy[:-1], yy[1:])[0, 1], 0, 0.95)); a2 = float(np.clip(np.corrcoef(xx[:-1], xx[1:])[0, 1], 0, 0.95))
            key_ = (max(round(a1 * 20) / 20, 0.01), max(round(a2 * 20) / 20, 0.01), len(wfreq))   # AR(1) rounded to 0.05 (floor 0.01: pycwt fails at exactly 0)
            if key_ not in SIGMEMO:
                np.random.seed(SEED)
                SIGMEMO[key_] = pycwt.wct_significance(key_[0], key_[1], 1, 1 / 12, 2, len(wfreq) - 1, significance_level=0.95,
                                                       wavelet=mother, mc_count=MC_COUNT, progress=False, cache=False)
            wsig = SIGMEMO[key_]
            per = 1 / wfreq
            inside = per[:, None] <= wcoi[None, :]
            band = (per >= 2) & (per <= 8)
            sigmask = WCT >= wsig[:, None]
            m_ = inside & band[:, None]
            frac = float((sigmask & m_).sum() / max(m_.sum(), 1))
            ph = np.angle(np.nanmean(np.exp(1j * aWCT[sigmask & m_]))) if (sigmask & m_).any() else np.nan
            COH.append(dict(season=s, region=pv, index=iname, years=f'{ix.index.min()}-{ix.index.max()}', n=len(ix),
                            frac_sig_2_8yr=round(frac, 3), mean_coh_2_8yr=round(float(np.nanmean(WCT[m_])), 3),
                            phase_deg=round(float(np.degrees(ph)), 0) if np.isfinite(ph) else np.nan,
                            pearson_r=round(float(np.corrcoef(yy, xx)[0, 1]), 3)))
COH = pd.DataFrame(COH); COH.to_csv(TAB / 'T8_wavelet_coherence_summary.csv', index=False)
print(COH.sort_values('frac_sig_2_8yr', ascending=False).head(12).to_string(index=False))
top = COH.sort_values('frac_sig_2_8yr', ascending=False).iloc[0]
KEY['wavelet_strongest'] = f"{top.season} {top.region} vs {top['index']}: {100 * top.frac_sig_2_8yr:.0f}% of 2-8-yr plane significant (r = {top.pearson_r})"
for s in ('JJAS', 'DJF'):
    for reg in ('Sindh', 'Punjab', 'Pakistan'):
        r = COH[(COH.season == s) & (COH.region == reg) & (COH['index'] == 'Nino3.4')]
        if len(r):
            KEY[f'wavelet_{s}_{reg}_nino34_frac_sig'] = float(r.frac_sig_2_8yr.iloc[0]); KEY[f'wavelet_{s}_{reg}_nino34_r'] = float(r.pearson_r.iloc[0])

# %% [markdown]
# ## 11. Validation against GHCN-Daily stations
# GHCN-Daily PRCP records for Pakistan are read from the per-station files. Values with a quality flag and duplicates are
# removed. A station-year counts when at least 330 days are reported. Stations with at least 20 valid years are assigned to their
# district by point-in-polygon, then compared with the district series over the common years using:
# - Pearson correlation;
# - relative bias (district − station) / station;
# - agreement in the sign of the Sen slope.
#
# Station–district comparison is a point-versus-area test, so modest bias is expected.

# %%
val = []
for f in sorted((RAW / 'ghcnd').glob('PK*.csv.gz')):
    d = pd.read_csv(f, header=None, usecols=[0, 1, 2, 3, 5], names=['id', 'date', 'el', 'v', 'q'])
    d = d[(d.el == 'PRCP') & d.q.isna()].drop_duplicates('date')
    if d.empty:
        continue
    d['date'] = pd.to_datetime(d.date.astype(str)); d['y'] = d.date.dt.year
    g = d.groupby('y').v; ann_s = (g.sum() / 10.0).where(g.count() >= 330)
    ann_s = ann_s.dropna()
    if len(ann_s) < 20:
        continue
    m = ghcn_meta[ghcn_meta.station == d.id.iloc[0]].iloc[0]
    hit = adm2[adm2.contains(Point(m.lon, m.lat))]
    if hit.empty:
        continue
    p = hit.adm2_pcode.iloc[0]; dist = SER[PRIMARY]['Annual'][p]
    common = ann_s.index.intersection(dist.dropna().index)
    if len(common) < 20:
        continue
    s_, d_ = ann_s.loc[common], dist.loc[common]
    val.append(dict(station=m.station, name=m['name'], adm2_pcode=p, district=NAME[p], province=PROV[p], years=f'{common.min()}-{common.max()}',
                    n_years=len(common), r=np.corrcoef(s_, d_)[0, 1], rel_bias_pct=100 * (d_.mean() - s_.mean()) / s_.mean(),
                    sen_station=mk.sens_slope(s_.values).slope, sen_district=mk.sens_slope(d_.values).slope))
VAL = pd.DataFrame(val)
if len(VAL):
    VAL['sign_agree'] = np.sign(VAL.sen_station) == np.sign(VAL.sen_district)
    VAL.round(3).to_csv(TAB / 'T9_validation_ghcn.csv', index=False)
    KEY['validation_n_stations'] = len(VAL); KEY['validation_median_r'] = round(float(VAL.r.median()), 2)
    KEY['validation_median_abs_bias_pct'] = round(float(VAL.rel_bias_pct.abs().median()), 1)
    KEY['validation_sign_agreement_pct'] = round(100 * float(VAL.sign_agree.mean()), 1)
    print(VAL[['name', 'district', 'years', 'n_years', 'r', 'rel_bias_pct', 'sign_agree']].round(2).to_string(index=False))
else:
    MISSING['ghcn_validation'] = 'no station with >= 20 complete years'

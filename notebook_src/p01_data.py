# %% [markdown]
# ## 1. Data loading, linking and download functions
# Inputs reused from earlier papers are reached through directory junctions in `data_raw/` (created with `mklink /J`), so
# nothing large is copied. New datasets are downloaded by `scripts/download_p18.py`. The functions below call it **only**
# when a clipped output file is absent, so re-running the notebook never downloads twice. A missing input does not stop the
# notebook: it records a flag in `MISSING`, and every dependent sub-analysis checks that flag.

# %%
import importlib.util
spec = importlib.util.spec_from_file_location('dl', ROOT / 'scripts' / 'download_p18.py')
dl = importlib.util.module_from_spec(spec); spec.loader.exec_module(dl)

F = {
    'cru': DLD / 'cru_ts410' / 'cru_ts4.10.1901.2025.pre_stn_PAK.nc',
    'gpcc_early': sorted((DLD / 'gpcc_full_v2022').glob('gpcc_v2022_025_PAK_*.nc')),
    'gpcc_late': sorted((RAW / 'gpcc_grid').glob('gpcc_v2022_025_PAK_*.nc')),
    'gpcc_mon': DLD / 'gpcc_monitoring_v2022_1deg' / 'gpcc_monitoring_v2022_10_PAK_2021_2025.nc',
    'gpcc_mon_ovl': DLD / 'gpcc_monitoring_v2022_1deg' / 'gpcc_monitoring_v2022_10_PAK_2011_2020_overlap.nc',
}
def ensure(key, func):
    """Idempotent download: run the downloader only if the expected output does not yet exist."""
    target = F[key]
    present = (len(target) > 0) if isinstance(target, list) else target.exists()
    if not present:
        print(f'{key}: not found locally -> downloading'); func()
    return True

if os.environ.get('P18_NODOWNLOAD') != '1':          # development switch only; the final run downloads if needed
    ensure('cru', dl.cru); ensure('gpcc_mon', dl.gpcc_mon); ensure('gpcc_mon_ovl', dl.gpcc_mon_overlap)
    if len(F['gpcc_early']) < 6:
        dl.gpcc_full(); F['gpcc_early'] = sorted((DLD / 'gpcc_full_v2022').glob('gpcc_v2022_025_PAK_*.nc'))
    if not (DLD / 'indices' / 'pdo_ersstv5.txt').exists():
        dl.indices()

MISSING = {}
for k in ['cru', 'gpcc_mon', 'gpcc_mon_ovl']:
    if not F[k].exists():
        MISSING[k] = 'download failed'
if len(F['gpcc_early']) < 6:
    MISSING['gpcc_early'] = f'only {len(F["gpcc_early"])} of 6 decades present'
print('missing inputs:', MISSING or 'none')

# %% [markdown]
# ### 1.1 Districts and provinces
# The spatial unit is the 160 districts of the OCHA COD-AB administrative level 2 boundaries (2022), with codes PK101–PK729.

# %%
adm2 = gpd.read_file(RAW / 'boundaries' / 'pak_admin2.shp')[['adm2_pcode', 'adm2_name', 'adm1_name', 'area_sqkm', 'geometry']]
adm2 = adm2.sort_values('adm2_pcode').reset_index(drop=True)
adm1 = gpd.read_file(RAW / 'boundaries' / 'pak_admin1.shp')
adm0 = gpd.read_file(RAW / 'boundaries' / 'pak_admin0.shp')
PC = adm2.adm2_pcode.tolist()
NAME = dict(zip(adm2.adm2_pcode, adm2.adm2_name)); PROV = dict(zip(adm2.adm2_pcode, adm2.adm1_name))
AREA = adm2.set_index('adm2_pcode').area_sqkm
assert len(PC) == 160 and PC[0] == 'PK101' and PC[-1] == 'PK729'
print(len(PC), 'districts;', adm2.adm1_name.value_counts().to_dict(), '| CRS', adm2.crs)
KEY['n_districts'] = len(PC)
KEY['n_districts_by_province'] = adm2.adm1_name.value_counts().to_dict()

# %% [markdown]
# ### 1.2 Gridded precipitation inputs
# - **CRU TS 4.10:** monthly precipitation `pre` (mm month⁻¹) and the number of contributing stations `stn`, 0.5°, 1901–2025.
# - **GPCC Full Data Monthly v2022:** `precip` (mm month⁻¹) and gauges per cell `numgauge`, 0.25°, 1891–2020. It is extended
#   to 2025 with the GPCC Monitoring Product v2022 (1°, variables `p` and `s` = number of gauges).
#
# Both GPCC sources are clipped to the common box 60–78.5°E, 23–38°N.

# %%
def open_box(path):
    ds = xr.open_dataset(path)
    lat = 'lat' if 'lat' in ds.dims else 'latitude'; lon = 'lon' if 'lon' in ds.dims else 'longitude'
    ds = ds.rename({lat: 'lat', lon: 'lon'}).sortby('lat')
    t = pd.DatetimeIndex(ds.time.values)
    if len(t) > 1 and t.year.min() == t.year.max() == 1970:   # GPCC Monitoring stores time as integer YYYYMMDD without CF units
        ints = ds.time.values.astype('int64')
        ds = ds.assign_coords(time=pd.to_datetime(ints.astype(str), format='%Y%m%d'))
    return ds.sel(lat=slice(*BOX['lat']), lon=slice(*BOX['lon']))

cru = open_box(F['cru']).load() if 'cru' not in MISSING else None
if cru is not None:
    print('CRU', dict(cru.sizes), list(cru.data_vars), str(cru.time.values[0])[:7], '->', str(cru.time.values[-1])[:7],
          '| pre units:', cru.pre.attrs.get('units'))
gp_files = F['gpcc_early'] + F['gpcc_late']
gpcc = xr.concat([open_box(f)[['precip', 'numgauge']].load() for f in gp_files], dim='time').sortby('time')
gpcc = gpcc.sel(time=~gpcc.get_index('time').duplicated())
print('GPCC full', dict(gpcc.sizes), str(gpcc.time.values[0])[:7], '->', str(gpcc.time.values[-1])[:7])
gmon = open_box(F['gpcc_mon'])[['p', 's']].load() if 'gpcc_mon' not in MISSING else None
gmon_ovl = open_box(F['gpcc_mon_ovl'])[['p', 's']].load() if 'gpcc_mon_ovl' not in MISSING else None

# %% [markdown]
# ### 1.3 Other inputs
# - Daily district rainfall (CHIRPS, ERA5-Land, CPC, IMERG; 1981–2025) and NEX-GDDP-CMIP6 daily precipitation for 160 districts.
#   These were aggregated with the same masks in Paper 3.
# - GHCN-Daily station records.
# - Climate indices: ERSSTv5 Niño-3.4 (1854–), ONI, DMI (HadISST, 1870–), PDO (ERSSTv5, 1854–) and AMO (Kaplan, 1856–2023).
# - District socio-economic indicators parsed in Paper 8 from the Agricultural Census 2024, Population Census 2023, MPI 2016
#   and the Relative Wealth Index; population for 2023; the district wheat panel (1982–2025); and NDMC drought bulletins parsed
#   in Paper 9.

# %%
DS = RAW / 'district_series'
DAILY = {k: pd.read_parquet(DS / f'{k}.parquet')[PC] for k in ['CHIRPS', 'ERA5L', 'CPC', 'IMERG']}
for k, v in DAILY.items():
    print(f'{k:7s} {v.index[0].date()} -> {v.index[-1].date()}  mean annual (1985-2014) {v.loc["1985":"2014"].mean().mean() * 365.25:6.1f} mm')
MONTHLY_MODERN = {k: v.resample('MS').sum(min_count=25) for k, v in DAILY.items()}

ghcn_meta = pd.read_csv(RAW / 'ghcnd' / 'stations_PK.csv')
indices_txt = {p.name: p for p in (DLD / 'indices').glob('*.txt')}
ersst_nino = RAW / 'indices' / 'ersst5_nino_mth.ascii'

socio = pd.read_csv(Path(r'D:/Papers/Paper 8/results/tables/district_socioeconomic_indicators.csv')).set_index('adm2_pcode')
pop = pd.read_csv(RAW / 'socioeconomic' / 'population_census2023' / 'district_population_polygons.csv').set_index('adm2_pcode')
wheat = pd.read_csv(RAW / 'yield_panel' / 'wheat_yield_district_panel_1982_2025.csv')
ndmc = pd.read_parquet(Path(r'D:/Papers/Paper 9/data/processed/ndmc_bulletins_parsed.parquet'))
print('socio', socio.shape, '| population', pop.shape, '| wheat panel', wheat.shape, wheat.adm2_pcode.nunique(), 'districts',
      '| NDMC bulletins', ndmc.shape, ndmc.month.min().date(), '->', ndmc.month.max().date())

"""Step 1 data audit: open every dataset listed as available in DATA_INVENTORY_AND_DOWNLOADS.md and record what it contains.
Output: data_raw/DATA_AUDIT.csv (dataset, path, variables, period, resolution, status, notes)."""
import glob
from pathlib import Path
import numpy as np, pandas as pd, xarray as xr, geopandas as gpd

R = Path(r'D:/Papers/Paper 18/data_raw')
rows = []
def add(dataset, path, variables, period, resolution, status, notes=''):
    rows.append(dict(dataset=dataset, path=str(path), variables=variables, period=period, resolution=resolution, status=status, notes=notes))

def nc_info(f):
    ds = xr.open_dataset(f)
    t = ds.time.values if 'time' in ds else None
    lat = 'lat' if 'lat' in ds.dims else 'latitude'
    res = abs(float(ds[lat][1] - ds[lat][0])) if lat in ds.dims else np.nan
    return ds, (str(t[0])[:7] + ' to ' + str(t[-1])[:7]) if t is not None else '', f'{res:g} deg'

# boundaries
g = gpd.read_file(R / 'boundaries' / 'pak_admin2.shp')
codes = sorted(g.adm2_pcode)
add('OCHA COD-AB admin2 boundaries', R / 'boundaries' / 'pak_admin2.shp', 'adm2_pcode, adm2_name, adm1_name, geometry', '2022', 'vector',
    'OK' if len(g) == 160 and codes[0] == 'PK101' and codes[-1] == 'PK729' else 'partial', f'{len(g)} districts, {codes[0]}-{codes[-1]}, CRS {g.crs}')

# GPCC district series and grids (Paper 3)
for f, nm in [('GPCC_monthly.parquet', 'GPCC v2022 district monthly precipitation'), ('GPCC_gauges.parquet', 'GPCC v2022 district gauge counts')]:
    d = pd.read_parquet(R / 'gpcc_district' / f)
    add(nm, R / 'gpcc_district' / f, f'{d.shape[1]} district columns', f'{d.index[0]:%Y-%m} to {d.index[-1]:%Y-%m}', 'district, monthly',
        'OK' if d.shape[1] == 160 else 'partial', 'derived in Paper 3; Paper 18 re-aggregates from the grids with its own weights')
fs = sorted((R / 'gpcc_grid').glob('*.nc'))
ds, per, res = nc_info(fs[0]); per2 = nc_info(fs[-1])[1]
add('GPCC Full Data Monthly v2022 grids (Pakistan clip)', R / 'gpcc_grid', ', '.join(ds.data_vars), per.split(' to ')[0] + ' to ' + per2.split(' to ')[1], res, 'OK',
    f'{len(fs)} decadal files; units {ds.precip.attrs.get("units", "?")}; 1891-1950 downloaded separately')

# CRU 1981-2025 (Paper 9)
f = R / 'cru_1981_2025' / 'cru_ts4.10.1981.2025.pre_PAK.nc'
ds, per, res = nc_info(f)
add('CRU TS 4.10 pre (Paper 9 clip)', f, ', '.join(ds.data_vars), per, res, 'partial', 'no stn variable and starts 1981 -> full 1901-2025 file with stn downloaded (P1a)')

# district daily series (Paper 3)
for k in ['CHIRPS', 'CPC', 'ERA5L', 'IMERG']:
    d = pd.read_parquet(R / 'district_series' / f'{k}.parquet')
    add(f'{k} district daily precipitation', R / 'district_series' / f'{k}.parquet', f'{d.shape[1]} districts (mm/day)',
        f'{d.index[0]:%Y-%m-%d} to {d.index[-1]:%Y-%m-%d}', 'district, daily', 'OK' if d.shape[1] == 160 else 'partial')
nex = sorted((R / 'district_series' / 'nex').glob('*.parquet'))
models = sorted({p.name.rsplit('_', 1)[0] for p in nex})
add('NEX-GDDP-CMIP6 district daily pr', R / 'district_series' / 'nex', 'pr (mm/day), 160 districts', 'historical 1950-2014; ssp245/ssp585 2015-2100',
    '0.25 deg -> district', 'OK', f'{len(models)} model folders, {len(nex)} files (one scenario file missing for some models)')

# GHCN-D
st = pd.read_csv(R / 'ghcnd' / 'stations_PK.csv')
add('GHCN-Daily Pakistan station records', R / 'ghcnd', 'PRCP (tenths of mm), TMAX, TMIN, ...', 'per station, earliest 1961', 'point, daily', 'OK',
    f'{len(st)} stations listed; {len(list((R / "ghcnd").glob("PK*.csv.gz")))} station files')

# SPEIbase
sb = sorted((R / 'speibase').glob('*'))
add('SPEIbase v2.11', R / 'speibase', 'SPEI', '1901-2023', '0.5 deg', 'OK' if sb else 'missing', f'{len(sb)} files; benchmark only (Table II)')

# indices
for f in sorted((R / 'indices').glob('*')):
    add(f'Climate index file {f.name}', f, 'index', 'see file', 'monthly/seasonal', 'OK', 'Paper 7')
# socio-economic
s = pd.read_csv(Path(r'D:/Papers/Paper 8/results/tables/district_socioeconomic_indicators.csv'))
add('District socio-economic indicators (Paper 8 parse of Ag Census 2024, Census 2023, MPI 2016, RWI)', 'D:/Papers/Paper 8/results/tables/district_socioeconomic_indicators.csv',
    ', '.join(s.columns[1:]), '2014-2024 (by source)', 'district', 'partial', f'{len(s)} districts (GB and AJK not covered by census/ag-census tables)')
p = pd.read_csv(R / 'socioeconomic' / 'population_census2023' / 'district_population_polygons.csv')
add('District population 2023', R / 'socioeconomic' / 'population_census2023' / 'district_population_polygons.csv', 'population_2023, method', '2023', 'district',
    'OK' if len(p) == 160 else 'partial', 'PBS Census 2023; GB/AJK from WorldPop 2020 x growth (method column)')
w = pd.read_csv(R / 'yield_panel' / 'wheat_yield_district_panel_1982_2025.csv')
add('District wheat yield panel', R / 'yield_panel' / 'wheat_yield_district_panel_1982_2025.csv', 'yield_t_ha, area_ha, prod_t, flag, qc', f'{w.year.min()}-{w.year.max()}', 'district, annual',
    'partial', f'{w.adm2_pcode.nunique()} districts; flags own/inherited/missing')
b = pd.read_parquet(Path(r'D:/Papers/Paper 9/data/processed/ndmc_bulletins_parsed.parquet'))
add('PMD-NDMC drought bulletins (parsed in Paper 9)', 'D:/Papers/Paper 9/data/processed/ndmc_bulletins_parsed.parquet', 'month, declared district codes',
    f'{b.month.min():%Y-%m} to {b.month.max():%Y-%m}', 'district, monthly', 'OK', f'{len(b)} bulletins; raw PDFs in data_raw/ndmc_bulletins')
add('Wheat support price', R / 'p6_yields', 'PKR per 40 kg', '2013-14 to 2022-23 (PDS 2024 Tab 21.12); 2015-16 to 2022-23 (API Tab 16)', 'Punjab / national',
    'partial', 'no official series located for 1982-2012 or 2023-25 on disk; see wheat_prices_official.csv')

# new downloads
for f in sorted((R / 'downloads').rglob('*.nc')):
    ds, per, res = nc_info(f)
    add(f'Download: {f.parent.name}/{f.name}', f, ', '.join(ds.data_vars), per, res, 'OK')
for f in sorted((R / 'downloads' / 'indices').glob('*.txt')):
    add(f'Download: index {f.name}', f, 'index', 'see file', 'monthly', 'OK')

pd.DataFrame(rows).to_csv(R / 'DATA_AUDIT.csv', index=False)
print(pd.DataFrame(rows)[['dataset', 'period', 'status']].to_string(index=False))

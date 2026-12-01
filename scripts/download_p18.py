"""Paper 18 – download missing datasets from official sources, clip to Pakistan (60–78.5°E, 23–38°N), log SHA256.

Idempotent: a clipped output that already exists is skipped. Raw global files are deleted after clipping.
Outputs: D:/Papers/Paper 18/data_raw/downloads/<dataset>/...  and data_raw/DOWNLOAD_LOG.csv
Usage:  python download_p18.py [cru] [gpcc_full] [gpcc_mon] [indices]
"""
import csv, datetime as dt, gzip, hashlib, os, shutil, sys
from pathlib import Path

import requests
import xarray as xr

ROOT = Path(r'D:/Papers/Paper 18/data_raw')
DL = ROOT / 'downloads'
LOG = ROOT / 'DOWNLOAD_LOG.csv'
BOX = dict(lon=(60.0, 78.5), lat=(23.0, 38.0))
UA = {'User-Agent': 'Mozilla/5.0 (research data download; Paper 18)'}


def sha256(p):
    h = hashlib.sha256()
    with open(p, 'rb') as f:
        for ch in iter(lambda: f.read(1 << 22), b''):
            h.update(ch)
    return h.hexdigest()


def log(dataset, url, out, note=''):
    new = not LOG.exists()
    with open(LOG, 'a', newline='', encoding='utf-8') as f:
        w = csv.writer(f)
        if new:
            w.writerow(['dataset', 'source_url', 'local_file', 'sha256', 'bytes', 'access_date_utc', 'note'])
        w.writerow([dataset, url, str(out), sha256(out), os.path.getsize(out), dt.datetime.utcnow().isoformat(timespec='seconds'), note])


def fetch(url, dst):
    with requests.get(url, stream=True, timeout=900, headers=UA) as r:
        r.raise_for_status()
        with open(dst, 'wb') as f:
            for ch in r.iter_content(1 << 22):
                f.write(ch)


def gunzip(src):
    out = src.with_suffix('')
    with gzip.open(src, 'rb') as fi, open(out, 'wb') as fo:
        shutil.copyfileobj(fi, fo)
    src.unlink()
    return out


def clip(ds):
    lat = 'lat' if 'lat' in ds.dims else 'latitude'
    lon = 'lon' if 'lon' in ds.dims else 'longitude'
    ds = ds.sortby(lat)
    return ds.sel({lat: slice(*BOX['lat']), lon: slice(*BOX['lon'])})


def cru():
    od = DL / 'cru_ts410'; od.mkdir(parents=True, exist_ok=True)
    final = od / 'cru_ts4.10.1901.2025.pre_stn_PAK.nc'
    url = 'https://crudata.uea.ac.uk/cru/data/hrg/cru_ts_4.10/cruts.2604091129.v4.10/pre/cru_ts4.10.1901.2025.pre.dat.nc.gz'
    if final.exists():
        print('exists', final.name); return
    gz = od / '_cru_pre_global.nc.gz'
    expected = int(requests.head(url, timeout=60, headers=UA).headers.get('Content-Length', 0))
    if not (gz.exists() and gz.stat().st_size == expected):   # a complete file (e.g. resumed with curl -C -) is reused
        fetch(url, gz)
    assert gz.stat().st_size == expected, f'CRU file incomplete: {gz.stat().st_size} of {expected} bytes'
    raw_sha = sha256(gz)
    nc = gunzip(gz)
    with xr.open_dataset(nc) as ds:
        sub = clip(ds).load()
    sub.attrs.update(source=url, sha256_of_source_gz=raw_sha, clipped='60-78.5E, 23-38N')
    sub.to_netcdf(final)
    nc.unlink()
    log('CRU TS 4.10 pre+stn', url, final, f'vars={list(sub.data_vars)}; raw gz sha256={raw_sha}')
    print('written', final.name, dict(sub.sizes), list(sub.data_vars))


def gpcc_full():
    base = 'https://opendata.dwd.de/climate_environment/GPCC/full_data_monthly_v2022/025/'
    od = DL / 'gpcc_full_v2022'; od.mkdir(parents=True, exist_ok=True)
    md5 = {l.split()[1]: l.split()[0] for l in requests.get(base + 'readme_md5_025.txt', timeout=60, headers=UA).text.splitlines() if len(l.split()) == 2}
    for dec in ('1891_1900', '1901_1910', '1911_1920', '1921_1930', '1931_1940', '1941_1950'):
        name = f'full_data_monthly_v2022_{dec}_025.nc.gz'
        final = od / f'gpcc_v2022_025_PAK_{dec}.nc'
        if final.exists():
            print('exists', final.name); continue
        gz = od / name
        fetch(base + name, gz)
        h = hashlib.md5(gz.read_bytes()).hexdigest()
        if name in md5 and md5[name] != h:
            raise RuntimeError(f'MD5 mismatch {name}')
        raw_sha = sha256(gz)
        nc = gunzip(gz)
        with xr.open_dataset(nc) as ds:
            sub = clip(ds).load()
        sub.attrs.update(source=base + name, md5_of_source_gz=h, clipped='60-78.5E, 23-38N')
        sub.to_netcdf(final)
        nc.unlink()
        log('GPCC Full Data Monthly v2022 0.25deg', base + name, final, f'md5 ok={name in md5}; raw gz sha256={raw_sha}')
        print('written', final.name, dict(sub.sizes))


def gpcc_mon():
    base = 'https://opendata.dwd.de/climate_environment/GPCC/monitoring_v2022/'
    od = DL / 'gpcc_monitoring_v2022_1deg'; od.mkdir(parents=True, exist_ok=True)
    final = od / 'gpcc_monitoring_v2022_10_PAK_2021_2025.nc'
    if final.exists():
        print('exists', final.name); return
    parts, urls = [], []
    for y in range(2021, 2026):
        for m in range(1, 13):
            name = f'monitoring_v2022_10_{y}_{m:02d}.nc.gz'
            url = f'{base}{y}/{name}'
            gz = od / name
            try:
                fetch(url, gz)
            except Exception as e:
                print('missing', name, e); continue
            nc = gunzip(gz)
            with xr.open_dataset(nc) as ds:
                parts.append(clip(ds).load())
            nc.unlink(); urls.append(url)
    sub = xr.concat(parts, dim='time')
    sub.attrs.update(source=base, n_files=len(urls), clipped='60-78.5E, 23-38N')
    sub.to_netcdf(final)
    log('GPCC Monitoring Product v2022 1deg', base + '{2021..2025}/monitoring_v2022_10_YYYY_MM.nc.gz', final, f'{len(urls)} monthly files')
    print('written', final.name, dict(sub.sizes), list(sub.data_vars))


def gpcc_mon_overlap():
    """GPCC Monitoring 1deg for 2011-2020: overlap with Full Data v2022, used only to calibrate the 2021-2025 splice."""
    base = 'https://opendata.dwd.de/climate_environment/GPCC/monitoring_v2022/'
    od = DL / 'gpcc_monitoring_v2022_1deg'; od.mkdir(parents=True, exist_ok=True)
    final = od / 'gpcc_monitoring_v2022_10_PAK_2011_2020_overlap.nc'
    if final.exists():
        print('exists', final.name); return
    parts, n = [], 0
    for y in range(2011, 2021):
        for m in range(1, 13):
            name = f'monitoring_v2022_10_{y}_{m:02d}.nc.gz'
            gz = od / name
            try:
                fetch(f'{base}{y}/{name}', gz)
            except Exception as e:
                print('missing', name, e); continue
            nc = gunzip(gz)
            with xr.open_dataset(nc) as ds:
                parts.append(clip(ds)[['p', 's']].load())
            nc.unlink(); n += 1
    sub = xr.concat(parts, dim='time')
    sub.attrs.update(source=base, n_files=n, purpose='overlap with Full Data 2011-2020 for splice calibration')
    sub.to_netcdf(final)
    log('GPCC Monitoring Product v2022 1deg (overlap 2011-2020)', base + '{2011..2020}/monitoring_v2022_10_YYYY_MM.nc.gz', final, f'{n} monthly files')
    print('written', final.name, dict(sub.sizes))


def indices():
    od = DL / 'indices'; od.mkdir(parents=True, exist_ok=True)
    for name, url in [('pdo_ersstv5.txt', 'https://psl.noaa.gov/pdo/data/pdo.timeseries.ersstv5.csv'),
                      ('amo_unsmoothed_long.txt', 'https://psl.noaa.gov/data/correlation/amon.us.long.data'),
                      ('oni_latest.txt', 'https://www.cpc.ncep.noaa.gov/data/indices/oni.ascii.txt'),
                      ('dmi_hadisst_long.txt', 'https://psl.noaa.gov/gcos_wgsp/Timeseries/Data/dmi.had.long.data')]:
        dst = od / name
        if dst.exists():
            print('exists', name); continue
        try:
            fetch(url, dst); log(f'index {name}', url, dst); print('written', name)
        except Exception as e:
            print('FAILED', name, e)


if __name__ == '__main__':
    todo = sys.argv[1:] or ['indices', 'gpcc_mon', 'cru', 'gpcc_full']
    for t in todo:
        try:
            globals()[t]()
        except Exception as e:
            print('ERROR in', t, repr(e))

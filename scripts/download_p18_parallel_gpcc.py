"""Parallel helper: GPCC Full Data 1891-1950 and Monitoring overlap 2011-2020, run while CRU downloads in the main job.
Uses distinct temporary file names (suffix _p2) so it never collides with download_p18.py; final outputs and the log are shared."""
import hashlib, importlib.util
from pathlib import Path
import requests, xarray as xr

spec = importlib.util.spec_from_file_location('dl', Path(__file__).with_name('download_p18.py'))
dl = importlib.util.module_from_spec(spec); spec.loader.exec_module(dl)

base = 'https://opendata.dwd.de/climate_environment/GPCC/full_data_monthly_v2022/025/'
od = dl.DL / 'gpcc_full_v2022'; od.mkdir(parents=True, exist_ok=True)
md5 = {l.split()[1]: l.split()[0] for l in requests.get(base + 'readme_md5_025.txt', timeout=60, headers=dl.UA).text.splitlines() if len(l.split()) == 2}
for dec in ('1891_1900', '1901_1910', '1911_1920', '1921_1930', '1931_1940', '1941_1950'):
    name = f'full_data_monthly_v2022_{dec}_025.nc.gz'
    final = od / f'gpcc_v2022_025_PAK_{dec}.nc'
    if final.exists():
        print('exists', final.name); continue
    gz = od / (name.replace('.nc.gz', '_p2.nc.gz'))
    dl.fetch(base + name, gz)
    h = hashlib.md5(gz.read_bytes()).hexdigest()
    if name in md5 and md5[name] != h:
        raise RuntimeError(f'MD5 mismatch {name}')
    raw_sha = dl.sha256(gz)
    nc = dl.gunzip(gz)
    with xr.open_dataset(nc) as ds:
        sub = dl.clip(ds).load()
    sub.attrs.update(source=base + name, md5_of_source_gz=h, clipped='60-78.5E, 23-38N')
    if not final.exists():
        sub.to_netcdf(final)
        dl.log('GPCC Full Data Monthly v2022 0.25deg', base + name, final, f'md5 ok={name in md5}; raw gz sha256={raw_sha}')
    nc.unlink()
    print('written', final.name, dict(sub.sizes), flush=True)
dl.gpcc_mon_overlap()

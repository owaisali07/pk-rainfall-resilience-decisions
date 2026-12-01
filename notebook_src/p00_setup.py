# %% [markdown]
# # Paper 18 — From Rainfall Records to Resilience Decisions
# ## A 125-year district rainfall-risk index to prioritise climate-adaptation finance in Pakistan (1901–2025)
#
# **Authors:** Owais Ali¹ and Muhammad Shahid Iqbal¹* · ¹Department of Space Science, Institute of Space Technology, Islamabad, Pakistan
#
# This notebook is the single, top-to-bottom analysis for Paper 18. It implements, step by step, the methodology in
# `Paper18_Methodology_IEEE.pdf` (sections II–IV). No result in the manuscript is produced outside this notebook. Every number
# quoted in the manuscript is exported in the final section to `outputs/key_numbers.json`.
#
# **Rules followed:** no synthetic or substituted data. When an input is missing, the affected sub-analysis is skipped and flagged.
# Raw data are read-only, and all derived products are written to `outputs/`. The random seed is fixed at 42.

# %% [markdown]
# ## 0. Environment, configuration and versions
# The configuration cell fixes paths, periods, seasons and significance levels for the whole notebook. Two levels are used:
# - *Local* significance: a single district test at α = 0.05.
# - *Field* significance: Benjamini–Hochberg false-discovery rate (FDR) across the 160 districts at α_FDR = 0.10.
#
# A district trend is called **significant** only when its FDR-adjusted q-value is ≤ 0.10.

# %%
import os, sys, json, re, glob, math, warnings, platform, datetime as dt
from pathlib import Path
import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd
import scipy
import scipy.sparse as sp
from scipy import stats
from shapely.geometry import box, Point
import matplotlib
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from matplotlib.patches import Patch
import pymannkendall as mk
import statsmodels.api as sm
from statsmodels.nonparametric.smoothers_lowess import lowess
import libpysal, esda
import pycwt
from sklearn.decomposition import PCA

warnings.filterwarnings('ignore', category=RuntimeWarning)
warnings.filterwarnings('ignore', category=FutureWarning)
warnings.filterwarnings('ignore', category=UserWarning)

SEED = 42
RNG = np.random.default_rng(SEED)
np.random.seed(SEED)

ROOT = Path(r'D:/Papers/Paper 18')
RAW = ROOT / 'data_raw'                      # read-only inputs (junctions to Papers 3/6/7/8/9 + new downloads)
DLD = RAW / 'downloads'
OUT = ROOT / ('outputs_dev' if os.environ.get('P18_NODOWNLOAD') == '1' else 'outputs')   # dev runs never touch final outputs
TAB, FIG, DRES, CACHE = OUT / 'tables', OUT / 'figures', OUT / 'district_results', OUT / 'cache'
for d in (TAB, FIG, DRES, CACHE):
    d.mkdir(parents=True, exist_ok=True)

BOX = dict(lon=(60.0, 78.5), lat=(23.0, 38.0))
PERIODS = {'1901-2025': (1901, 2025), '1901-1950': (1901, 1950), '1951-2000': (1951, 2000), '2001-2025': (2001, 2025)}
SUBPERIODS = ['1901-1950', '1951-2000', '2001-2025']
BASE = (1961, 1990)                          # reference mean for % slopes
SEASONS = ['Annual', 'JJAS', 'DJF', 'MAM', 'ON', 'Rabi']
ALPHA_LOCAL, ALPHA_FDR = 0.05, 0.10
BUDGET_PKR = 10e9
N_DIRICHLET, N_BOOT = 10_000, 1000
WHEAT_PRICE_PKR_PER_40KG = 3900.0            # 2022-23 support price (PDS 2024 Tab. 21.12; API 2023-24 Tab. 16)
KEY = {}                                     # every number quoted in the manuscript

plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.titlesize': 8.5, 'axes.labelsize': 8,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'legend.fontsize': 7, 'figure.dpi': 110,
                     'savefig.dpi': 600, 'axes.spines.top': False, 'axes.spines.right': False})

versions = {'python': platform.python_version()}
for name, mod in [('numpy', np), ('pandas', pd), ('xarray', xr), ('geopandas', gpd), ('scipy', scipy), ('matplotlib', matplotlib),
                  ('pymannkendall', mk), ('statsmodels', sm), ('libpysal', libpysal), ('esda', esda), ('pycwt', pycwt)]:
    versions[name] = getattr(mod, '__version__', 'n/a')
try:
    import pyhomogeneity; versions['pyhomogeneity'] = 'installed (not used: fast exact implementations below)'
except Exception:
    versions['pyhomogeneity'] = 'not installed'
try:
    import cartopy; versions['cartopy'] = cartopy.__version__ + ' (not required: maps drawn in EPSG:4326 with geopandas)'
except Exception:
    versions['cartopy'] = 'not installed'
versions['run_utc'] = dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
pd.Series(versions).to_csv(TAB / 'S0_environment_versions.csv', header=['version'])
print(pd.Series(versions).to_string())

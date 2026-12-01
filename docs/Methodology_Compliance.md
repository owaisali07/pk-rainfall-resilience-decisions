# Methodology compliance – Paper 18

Every step of `Paper18_Methodology_IEEE.pdf` is mapped below to the section of `Paper18_Analysis.ipynb` that implements it and
the output it writes. Section numbers refer to the markdown headers in the notebook.

| IEEE methodology step (section) | Notebook section | Output file(s) | Status |
|---|---|---|---|
| II.B Datasets: CRU TS 4.10 pre + stn, 1901–2025 | §1.2 | `data_raw/downloads/cru_ts410/…pre_stn_PAK.nc` | implemented |
| II.B GPCC Full Data v2022 (1891–2020) + Monitoring (2021–2025) | §1.2, §2.1 (splice) | `outputs/district_results/district_*_totals_all_datasets.parquet` | implemented (splice method documented, see Deviations D1) |
| II.B CHIRPS, ERA5-Land, CPC (1981–2025), IMERG (2001–2025) | §1.3, §2.2 | same | implemented |
| II.B GHCN-Daily stations | §11 | `outputs/tables/T9_validation_ghcn.csv` | implemented |
| II.B ONI/DMI/PDO/AMO | §10 | `outputs/tables/T8_wavelet_coherence_summary.csv` | implemented (Niño-3.4 from ERSSTv5 grid; see D2) |
| II.B Exposure, vulnerability and economic data | §1.3, §12 | `outputs/district_results/decision_priority_districts.csv` | implemented for districts with complete data (see D3) |
| II.B NEX-GDDP-CMIP6 | §13 | `outputs/district_results/future_priority_2041_2070.csv` | implemented |
| III.B Area-weighted district aggregation | §2 | `outputs/cache/district_monthly.parquet` | implemented |
| III.B Gauge support (≥ 9 months, both datasets; 0.5° buffer) and reliable-start year | §3 | `outputs/district_results/gauge_support_by_district.csv`, `outputs/tables/T2_gauge_support_by_province.csv` | implemented |
| III.B Homogeneity: Pettitt, SNHT, Buishand, von Neumann; ≥ 2 agree; gauge-jump check | §4 | `outputs/district_results/homogeneity_annual_1901_2025.csv`, `outputs/tables/T3_homogeneity_summary.csv` | implemented |
| III.B Seasons (Annual, JJAS, DJF, MAM, ON, Rabi) and sub-periods | §2.2, §5 | `outputs/district_results/district_<season>_totals_all_datasets.parquet` | implemented |
| III.C MK, modified MK (Hamed–Rao), TFPW, Sen slope (mm and % per decade), ITA, Pettitt; all vs supported years | §5 | `outputs/district_results/trends_all_districts_seasons_periods.csv`, `outputs/tables/T4_trend_summary.csv` | implemented |
| III.C Moving-window Sen-slope matrices (≥ 30 years) | §6 | `outputs/cache/moving_window.parquet`, `outputs/tables/T5_moving_window_summary.csv`, Fig. 4 | implemented |
| III.C FDR (Benjamini–Hochberg, α = 0.10) | §5, §9 | q-values in trend tables | implemented |
| III.D CV, PCI, SAI (dry ≤ −1, wet ≥ +1), 30-year running CV/PCI | §7 | `outputs/district_results/variability_by_subperiod.csv`, `outputs/tables/T6_variability_by_subperiod.csv` | implemented |
| III.E RRI (Rl, St, Ev, Rc, Tr; mean of five) per sub-period; ΔRRI; PCA weights; local Moran's I | §8 | `outputs/district_results/rri_components_by_subperiod.csv`, `rri_by_district.csv`, `lisa_quadrants.csv`, `outputs/tables/T7_rri_by_province.csv` | implemented |
| III.F Morlet wavelet power and wavelet coherence with ONI/DMI/PDO/AMO | §10 | `outputs/tables/T8_wavelet_coherence_summary.csv`, Fig. S3 | implemented |
| III.G Entropy weights, TOPSIS, 10 000 Dirichlet draws (top-quintile probability) | §12 | `outputs/district_results/decision_priority_districts.csv`, `outputs/tables/T10_decision_weights.csv` | implemented |
| III.G Rainfall value-at-risk (loss regressed on annual SAI; VaR95 at the 5th percentile of the 125-year SAI) | §12.1 | `outputs/district_results/value_at_risk_wheat.csv` | implemented (constant price, see D4) |
| III.G Allocation of PKR 10 bn under four rules; coverage metrics | §12.2 | `outputs/tables/T11_allocation_comparison.csv` | implemented |
| III.G Validation against wheat-yield instability and NDMC bulletins | §12.3 | `key_numbers.json` (`valid_priority_*`) | implemented |
| III.G Future priority with NEX-GDDP-CMIP6 (2041–2070) | §13 | `outputs/district_results/future_priority_2041_2070.csv` | implemented (delta approach, see D5) |
| IV Dataset agreement (number of datasets with the same significant sign) | §9 | `outputs/district_results/dataset_agreement_*.csv` | implemented |
| IV GHCN-Daily validation (r, bias, sign agreement) | §11 | `outputs/tables/T9_validation_ghcn.csv` | implemented |
| IV Block-bootstrap (5-yr) CIs for Sen slopes and RRI ranks | §14 | `outputs/district_results/sen_slope_bootstrap_ci_1901_2025.csv`, `rri_rank_bootstrap_ci.csv` | implemented |
| IV Sensitivity: gauge screening, boundaries ±5 yr, MMK vs TFPW, index weights (RRI and decision) | §14 | `outputs/tables/T12_sensitivity.csv` | implemented |
| Figures (8 main + supplementary), tables (CSV + DOCX), key numbers | §15–17 | `outputs/figures/*`, `outputs/tables/*`, `outputs/key_numbers.json` | implemented |

## Deviations from the methodology (with reasons)
- **D1 – GPCC 2021–2025 splice.** The methodology says GPCC is "extended to 2025 with the GPCC monitoring product" but does not
  say how. The Monitoring values are rescaled with district × calendar-month ratios from the 2011–2020 overlap, to avoid an
  artificial jump between products of different resolution. Overlap data were downloaded only for this purpose.
- **D2 – ONI over 1901–2025.** The official ONI starts in 1950. To cover the full record, the Niño-3.4 anomaly was computed
  directly from the ERSSTv5 grid (5°N–5°S, 170°–120°W, 1961–1990 base), which is the same SST basis as the ONI. The AMO
  (Kaplan) series ends in January 2023, so AMO coherence uses data to 2022.
- **D3 – Decision layer coverage.** The vulnerability and exposure tables (Census 2023, Agricultural Census 2024, MPI 2016) do
  not cover Gilgit-Baltistan and Azad Jammu & Kashmir, and a few other districts lack one indicator. These districts are excluded
  from TOPSIS, value-at-risk and allocation rather than imputed. The number ranked is in `key_numbers.json`
  (`decision_n_districts`).
- **D4 – Wheat price.** An official support-price series for 1982–2025 could not be compiled from the sources on disk. Values
  exist only for 2013-14 to 2022-23, and the two sources disagree for 2021-22 (`data_raw/wheat_prices_official.csv`). Losses
  are therefore valued at one constant price, the 2022-23 support price of PKR 3,900 per 40 kg, on which both official sources
  agree. This also avoids mixing nominal prices across four decades. Rain-fed wheat area is approximated as wheat area × the
  district rain-fed share of cultivated land.
- **D5 – Future outlook.** "Recomputed with NEX-GDDP-CMIP6 rainfall" is implemented as a delta approach. Multi-model median
  changes in the raw RRI components (model 2041–2070 minus model 1985–2014) are added to the observed 2001–2025 components and
  normalised with the observed bounds. This removes residual model bias in absolute RRI values. Exposure and vulnerability are
  held at present-day values.
- **D6 – Rabi-season SAI sensitivity (disclosed addition).** The value-at-risk regression follows the methodology (annual SAI).
  Because wheat is grown in October–April, the same regression was repeated with the Rabi-season SAI and is reported as a
  sensitivity only (`var_rabi_total_bn_pkr`). No other method was added.
- **D8 – Wavelet-coherence significance.** pycwt's built-in AR(1) estimator returned 0, 1 or NaN for some seasonal series. Its
  significance cache is keyed without the surrogate count, so it would have reused values computed with 20 surrogates during
  development. The AR(1) coefficients are therefore estimated directly (lag-1 autocorrelation, clipped to [0, 0.95]), and
  significance is computed with 300 Monte Carlo surrogates and the pycwt cache disabled. To keep the run feasible, levels are
  memoised within the run for AR(1) pairs rounded to 0.05, with a floor of 0.01, because pycwt's red-noise generator fails at
  exactly 0 (it calls the non-existent `numpy.randn`). The wavelet-power test uses the same AR(1) estimate.
- **D7 – Homogeneity critical values.** The methodology names the tests but not how p-values are obtained. The SNHT, Buishand
  and von Neumann critical values come from 20 000 Monte Carlo series; the Pettitt p-value uses the standard approximation.

# From Rainfall Records to Resilience Decisions — Pakistan, 160 districts, 1901–2025

Code, derived data and results for the paper:

> **From Rainfall Records to Resilience Decisions: A 125-Year District Rainfall-Risk Index to Prioritise Climate-Adaptation Finance in Pakistan (1901–2025)**
> Owais Ali and Muhammad Shahid Iqbal† — Department of Space Science, Institute of Space Technology, Islamabad, Pakistan.
> Submitted to *Environment Systems and Decisions* (Springer Nature).
> †Corresponding author: shahid.iqbal@grel.ist.edu.pk · ORCID (Owais Ali): [0000-0002-8414-8453](https://orcid.org/0000-0002-8414-8453)

![Graphical abstract](docs/Graphical_Abstract.png)

## What the study does
- Aggregates CRU TS 4.10 and GPCC v2022 monthly precipitation (1901–2025) to all **160 districts** of Pakistan with partial-cell area weights. CHIRPS, ERA5-Land, CPC and IMERG are added for 1981–2025.
- **Screens every district-year for gauge support** (CRU station counts and GPCC gauge counts within the district + 0.5°) and derives a reliable-start year per district.
- Tests homogeneity with four tests: Pettitt, SNHT, Buishand range and the von Neumann ratio.
- Estimates trends for six seasons, the full period and three sub-periods (1901–1950, 1951–2000, 2001–2025) with:
  - Mann–Kendall, modified MK (Hamed–Rao) and TFPW tests;
  - Sen's slope;
  - innovative trend analysis;
  - Benjamini–Hochberg false-discovery-rate control;
  - moving-window trend matrices.
- Quantifies variability (CV, PCI, SAI) and a transparent **Rainfall Resilience Index** (reliability, stability, evenness, recovery, trend safety). Spatial clusters are tested with LISA.
- Links interannual variability to ENSO (Niño-3.4), the IOD, the PDO and the AMO with wavelet power and coherence.
- Builds a **decision layer**:
  - hazard × exposure × vulnerability criteria;
  - entropy-weighted TOPSIS priority with 10 000 Dirichlet weight draws;
  - rain-fed wheat **value-at-risk**;
  - comparison of four rules for allocating a PKR 10 billion adaptation budget;
  - NEX-GDDP-CMIP6 outlook for 2041–2070.

## Repository structure
```
notebooks/Paper18_Analysis.ipynb   the complete analysis, executed top to bottom with outputs (seed 42)
notebook_src/p00 … p09             notebook source in jupytext percent format (one file per stage)
scripts/                           download_p18.py (official downloads, clipping, SHA256 log), build_notebook.py,
                                   data_audit.py, check_numbers.py, graphical_abstract.py, methodology figures
outputs/key_numbers.json           every number quoted in the manuscript
outputs/hypothesis_verdicts.json   verdicts for hypotheses H1–H7 with the evidence
outputs/tables/                    all tables (CSV)
outputs/district_results/          per-district results: seasonal totals for all datasets (parquet), trends,
                                   gauge support, homogeneity, RRI, LISA, decision priority, value-at-risk, future outlook
outputs/figures/                   Figures (600 dpi PNG and vector PDF); manuscript numbering in docs/figure_numbering.md
data/                              DOWNLOAD_LOG.csv (source URLs, SHA256, access dates), DATA_AUDIT.csv, wheat_prices_official.csv
docs/Methodology_Compliance.md     each methodology step → notebook section → output file; documented deviations
```

## Main data products
| File | Content |
|---|---|
| `outputs/district_results/district_<season>_totals_all_datasets.parquet` | District seasonal/annual rainfall (mm), 160 districts, for CRU (1901–2025), GPCC (1901–2025), CHIRPS, ERA5-Land, CPC (1981–2025) and IMERG (2001–2025) |
| `outputs/district_results/gauge_support_by_district.csv` | Reliable-start year and share of gauge-supported years |
| `outputs/district_results/trends_all_districts_seasons_periods.csv` | MK, modified MK, TFPW, Sen, ITA and Pettitt for every district × season × period × dataset × screening, with FDR q-values |
| `outputs/district_results/rri_by_district.csv` | Rainfall Resilience Index per sub-period and its change |
| `outputs/district_results/decision_priority_districts.csv` | Criteria, TOPSIS closeness, top-quintile probability, value-at-risk, validation variables |
| `outputs/district_results/future_priority_2041_2070.csv` | Priority under SSP2-4.5 and SSP5-8.5 (33 GCMs) |

District codes are the OCHA COD-AB 2022 administrative level 2 p-codes (PK101–PK729).

## Reproducing the analysis
1. Create the environment: `pip install -r requirements.txt` (Python 3.12).
2. Download the inputs. `python scripts/download_p18.py` fetches and clips CRU TS 4.10, GPCC Full Data and Monitoring v2022, and the PDO/AMO/ONI/DMI indices from the official servers, logging SHA256 checksums. The other inputs are listed in `data/DATA_AUDIT.csv`; they were prepared for earlier studies by the authors and are public, see *Data sources*.
3. Set the paths in the configuration cell (§0) of the notebook, then run `python scripts/build_notebook.py --execute`. Heavy steps are cached in `outputs/cache/`.
4. `outputs/key_numbers.json` is regenerated at the end. `scripts/check_numbers.py` checks that every number in a manuscript file traces to it.

## Data sources (all open)
CRU TS 4.10 (Harris et al. 2020, https://doi.org/10.1038/s41597-020-0453-3; Open Government Licence) ·
GPCC Full Data and Monitoring v2022 (Schneider et al. 2014; DWD, CC BY 4.0) ·
CHIRPS v2.0 (Funk et al. 2015) · ERA5-Land (Muñoz-Sabater et al. 2021; Copernicus licence) · CPC Unified (NOAA PSL) ·
IMERG V07 (NASA GES DISC) · GHCN-Daily (NOAA NCEI) · NEX-GDDP-CMIP6 (Thrasher et al. 2022) ·
ERSSTv5, DMI, PDO, AMO (NOAA PSL) · OCHA COD-AB boundaries (HDX) ·
Population Census 2023, Agricultural Census 2024 and crop statistics (Pakistan Bureau of Statistics) ·
Relative Wealth Index (Chi et al. 2022).

## Licence
- Code (`*.py`, `*.ipynb`): MIT, see `LICENSE`.
- Derived data, tables and figures: CC BY 4.0, see `LICENSE-CC-BY-4.0.md`. Source datasets remain under their own licences.

## Citation
Please cite the paper and this repository (see `CITATION.cff`).

## Contact
Muhammad Shahid Iqbal (corresponding author) — shahid.iqbal@grel.ist.edu.pk

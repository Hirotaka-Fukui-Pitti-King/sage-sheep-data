# Food import dependence and the transmission of international food-price shocks in Sub-Saharan Africa

Replication package for the final manuscript dated 21 December 2026. The default
R/targets graph reproduces the reported tables and figures using the original
archived posterior results. It does not run Julia, optimize posterior modes, or
resample any chains. The separate full-estimation graph is `_targets_mcmc.R`,
which starts from the archived analysis-ready inputs and reproduces all
numerical stages including Julia MCMC.

## Quick reproduction of the published results

Use R 4.6, rv, Cairo SVG support and Arial or an equivalent installed font.
The repository contains 65 analysis-ready input and reference Parquet tables
and their checksum inventory, plus 340 archived production Parquet files under
`data/production/`: 310 numerical
summary and diagnostic inputs, 28 posterior sample tables (112,000 retained
draws), and two original audit tables. These are exact copies from the original
research repository at commit `502b132c264543eb5ee7ac04ce55bbd7bb02d762`.
All 340 archived Parquet files were checked against the original Git blob hashes
and byte sizes. The local migration audit also confirmed 112,000 retained draws
and byte-identical copies before publication.

```powershell
Set-Location C:\github
git clone https://github.com/Hirotaka-Fukui-Pitti-King/sage-sheep-data.git
Set-Location C:\github\sage-sheep-data
rv.exe sync --locked
rv.exe run --no-sync -e "source('scripts/audit-data-release.R'); audit_frozen_replay(); source('scripts/audit-source.R'); audit_source()"
rv.exe run --no-sync -e "targets::tar_make(store='_targets/replay')"
rv.exe run --no-sync -e "print(targets::tar_read(replication_complete, store='_targets/replay'))"
```

If already cloned, use `git pull --ff-only origin main` rather than cloning.
The replay recalculates the calibration, posterior-based aggregated results,
interpretation results and 94 display-table datasets. It compares numbers
to the archived paper tables, checks the 4,569 display cells and recreates
88 exhibit SVGs plus 13 interpretation SVGs. It verifies the exact original
production input MD5 hashes, 112,000 saved posterior draws, unique chain
and iteration keys, and FEVD reference values. It does not claim to rerun the
original MCMC or rederive the stored IRF summaries from individual IRF draws.
The 709 MB of intermediate full IRF samples is not duplicated in this repository.

The archive and resolved Julia environment are already published. The following
command records the author-only archival procedure for provenance; readers
should not run it. It validates the approximately 28 MB archived results before
copying and committing, without overwriting archived data or estimating the model.

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File scripts/publish-frozen-results.ps1 -OriginalRepository C:\github\sage-sheep
```

The replay outputs are written under `output/redesign/replication_calibration/`,
`replication_exhibits/`, `replication_interpretation/` and `display_tables/`.
Previously generated MCMC output under `output/redesign/nuts_conventional/`
is not consumed or removed.

## Full reproduction including Julia MCMC (optional, computationally expensive)

Run this only when independently reproducing the estimation itself, in a
separate clone so that outputs and caches from the publication replay cannot
overwrite one another. It is not required for checking the submitted paper's
saved results.

Use Julia 1.12.6, R 4.6, rv (at least 0.22), Cairo SVG support and Arial or an
equivalent font. The original Julia `Project.toml` and `Manifest.toml` are
archived in `environment/original/`. The additional Parquet I/O dependency is
resolved with PRESERVE_ALL and every original numerical package is verified.
The resolved `Project.toml` and `Manifest.toml` are published in
`environment/replication/`: all 291 original dependency entries retain their
versions and source hashes, and Parquet2 0.2.35 and its additional dependencies
are pinned. `setup-julia.jl` therefore instantiates this environment without
resolving a new one. The deposited CondaPkg/Pixi configuration records the
Windows x86-64 Python/SymPy environment; other operating systems have not been
validated.

```powershell
Set-Location C:\github
git clone https://github.com/Hirotaka-Fukui-Pitti-King/sage-sheep-data.git sage-sheep-data-mcmc
Set-Location C:\github\sage-sheep-data-mcmc
rv.exe sync --locked
julia --startup-file=no scripts/setup-julia.jl
julia --project=environment/replication --startup-file=no scripts/check-julia.jl
rv.exe run --no-sync -e "targets::tar_make(script='_targets_mcmc.R', store='_targets/mcmc')"
rv.exe run --no-sync -e "print(targets::tar_read(replication_complete, store='_targets/mcmc'))"
```

The full graph does not read archived posterior draws. It recomputes all 28
MAP optimizations and production NUTS jobs, each using four chains with 1,000
warmup and 1,000 retained draws. All original seeds, priors, likelihood,
diagnostic thresholds and independent checks are preserved. It regenerates
the 11,200 quantitative draws, 56,000 predictive replicates and all exhibits,
and records differences against the archived research. Source, environment
and input fingerprints protect numerical results; don't delete archived
research output or bypass an invalidated fingerprint.

The complete Julia pipeline is present, but an end-to-end rerun of the newly
packaged code has not been verified. The archived paper mean foreign shares
are 34.6420224% and 30.6852363% for consumption and 1.5991721% and 0.9528318%
for output. This is estimation-to-exhibits replication from analysis-ready
data, not reproduction of upstream original-provider vintage retrieval and
commodity matching. All tabular data and outputs use Parquet.

## Original data sources and vintages

- CEPII **BACI HS92 V202601**, bilateral trade 2010–2023: [BACI](https://www.cepii.fr/DATA_DOWNLOAD/baci/doc/baci_webpage.html).
- World Bank **ICP 2021** household and NPISH food and total expenditure: [ICP](https://www.worldbank.org/en/programs/icp/data).
- **Penn World Table 11.0**, capital stocks, depreciation and growth: [PWT](https://www.rug.nl/ggdc/productivity/pwt/), original dataset DOI [10.34894/FABVLR](https://doi.org/10.34894/FABVLR).
- **External Wealth of Nations**, April 2026 vintage, net foreign assets excluding gold.
- **IMF Primary Commodity Price System**, World Bank Pink Sheet, Statistics Norway and legacy IMF lamb prices: constructed import and export price indices. No bulk vendor source price records are redistributed; only derived indices and the required annual MUV growth are included.
- **IMF WEO**, manufactures unit value; **FAOSTAT**, observed food/general CPI; **World Bank WDI**, national accounts, consumption and external interpretation indicators.
- **Africa Supply and Use Tables**, 2010–2019, seven-country calibrated intermediate input coefficients.

The original frozen source commit is recorded in the file inventory. Vendor data remain subject to their respective attribution and usage terms; the repository's MIT licence applies to original code, not a relicensing of third-party data. The analysis input files are limited to processed data necessary to run this package. Review the source provider terms before redistributing them further. No API credentials, raw vendor archives or private research notes are included.

No GitHub Actions workflow is installed or invoked.

# Food import dependence and the transmission of international food-price shocks in Sub-Saharan Africa

Replication package for the final manuscript dated 21 December 2026. The default `targets` graph runs the original four-sector small-open-economy model, conventional priors, stationary Kalman likelihood, multistart MAP optimization, ForwardDiff NUTS and posterior analysis **from the analysis-ready data**. It does not read previously saved MCMC draws or use an author's private repository.

## Data and computational scope

The repository contains 65 analysis-ready input and numerical reference Parquet tables and a checksum inventory. The inputs include the exact country-specific annual macroeconomic sample (226 observations), disjoint price indices (252 country-years), calibration inputs, prior parameters, original optimization starts (only fixed starting coordinates), a historical numerical regression point, and independent baseline solver comparison tables. Frozen publication reference tables are included for comparison, never as a substitute for a fresh posterior. The precise archived country calibration is used after independently recalculating and verifying it in R, to avoid introducing last-digit changes to the original estimation input.

This is full **estimation-to-exhibits** replication, not a claim that untouched third-party source databases are redistributed here. Original BACI commodity matching, vintage retrieval, and upstream construction of the analysis-ready snapshots predate this package; the frozen analysis inputs avoid substituting different database releases. The independent solver results are validation inputs, not posterior outputs. The data provenance and vintage notes below identify the original providers. The package is not currently a registered DOI deposit.

## Start on Windows (or use equivalent commands on Linux/macOS)

Use Julia 1.12.6, R 4.6, rv (at least 0.22), Cairo SVG support and Arial or an equivalent available font. The original Julia `Project.toml` and `Manifest.toml` are archived in `environment/original/`. A separate environment is prepared by adding Parquet2 with **PRESERVE_ALL** and verifying every original dependency version and source hash. This is a fail-closed setup: a dependency conflict must be resolved explicitly, not by updating the numerical packages. The newly resolved Parquet I/O environment should be committed after a successful local setup; until then the I/O dependency resolution is not fully frozen.

```powershell
Set-Location C:\github
git clone https://github.com/Hirotaka-Fukui-Pitti-King/sage-sheep-data.git
Set-Location C:\github\sage-sheep-data
rv.exe sync --locked
rv.exe run --no-sync -e "source('scripts/audit-data-release.R'); audit_data_release(); source('scripts/audit-source.R'); audit_source()"
julia --startup-file=no scripts/setup-julia.jl
julia --project=environment/replication --startup-file=no scripts/check-julia.jl
rv.exe run --no-sync -e "targets::tar_make()"
rv.exe run --no-sync -e "print(targets::tar_read(replication_complete)); print(nanoparquet::read_parquet('output/redesign/headline-comparison.parquet'))"
```

If already cloned, use `git pull --ff-only origin main` instead of cloning again. The first run is computationally expensive; the default is sequential production jobs, avoiding uncontrolled memory use. Two isolated Julia processes are used during the parallel equivalence probe. Subsequent calls resume the checked local targets store and complete chain results with content signatures. A changed input, source or environment that invalidates a completed numerical fingerprint requires a new output directory/clean clone; never delete the archived research outputs or force a stale fingerprint to pass.

## Dependency graph

1. Audit the frozen inputs, reconstruct the analytical calibration and annual likelihood observations, verify the exact archived production calibration and foreign price processes.
2. Recompute Julia structural and dynamic checks against the independent solver and the 56 baseline/perturbed likelihood checks. Validate the stationary Kalman likelihood, transformed prior and parameter-cache behavior.
3. Optimize all 14 fixed-cost (S1/FP) multistart MAP jobs; then estimate the 14 estimated-cost (S2/EP) MAP jobs using the freshly computed S1 modes as additional starting points. Fixed archived historical starts are optimization coordinates only, not modes reused as answers.
4. Recompute the prior predictive checks for the original five test countries, density/gradient and isolation checks for all 28 jobs, independent-process equivalence checks, BFA smoke and pilot chains, ZAF smoke chains and independent likelihood comparisons. Only the two exactly identified original ZAF prior-tail points may receive the original narrow reviewed treatment after new independent checks; unexpected failures stop execution.
5. Re-run every production NUTS chain: **28 jobs × 4 chains × 1,000 discarded warmup + 1,000 retained draws**. Preserve the original seeds, target acceptance 0.90, depth 10, ForwardDiff, isolated likelihood and diagnostic thresholds. Check the retained log target, rank R-hat, bulk/tail ESS, divergences, depth saturation, and E-BFMI.
6. Using 100 evenly spaced draws per chain, regenerate 400 quantitative draws per job, IRFs, FEVD, stationary and predictive moments, with 5 predictive replicates per selected draw. ZAF also requires all 400 independent likelihood checks for each specification. Total: 112,000 retained draws, 11,200 quantitative draws, 56,000 predictive replicates.
7. Rebuild numerical exhibit tables (20), SVG figures (88), interpretation tables (14) and figures (13), and the 94 submission display-table datasets. Record differences against frozen publication values, including the mean country posterior-median foreign shares of long-run growth variance.

All generated tables, draws, diagnostics, manifests, and comparison reports are Parquet; no CSV is generated. The original model/priors/sampler are not modified for a different substantive specification. The archived numerical results must not be overwritten by new runs; stochastic or machine-dependent differences are reported, even when the rounded headline is unchanged.

## Reading the results

- `output/redesign/nuts_conventional/ForwardDiff/production/`: new chains, posterior samples, sampler checks and post-estimation outputs.
- `output/redesign/production-inventory.parquet`: new production output checksums.
- `output/redesign/replication_calibration/`: recalculated equilibrium and calibration checks.
- `output/redesign/replication_exhibits/` and `replication_interpretation/`: freshly generated figures, tables and cellwise comparison reports.
- `output/redesign/display_tables/`: 94 labeled display datasets, with original and recomputed display strings and cellwise agreement across 4,569 cells.
- `output/redesign/headline-comparison.parquet`: fresh percentages, paper percentages and percentage-point differences.

The archived paper values are 34.6420224% and 30.6852363% for consumption; 1.5991721% and 0.9528318% for output. Fresh runs must meet the statistical diagnostics, and any differences in the headline or paper cells require review. A successful source or data audit is not a successful MCMC replication. The newly adapted Julia/Parquet graph has not yet been executed in the author's environment.

The optional historical replay graph is `_targets_frozen.R`. It requires the original additional frozen production summary Parquets in `data/production`; it is not required for the default graph. The author-only `_targets_import.R` is supplied for importing those snapshots from the original local checkout into a separate checkout. The optional archival posterior results must be distinguished from new outputs.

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

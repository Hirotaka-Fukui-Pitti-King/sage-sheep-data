# Food import dependence and international food-price shocks: replication material

Replication resources for **Food import dependence and the transmission of international food-price shocks in Sub-Saharan Africa**, final manuscript `sage-sheep-20261221-v08`.

**Data release status (22 December 2026): The code and import workflow are available; the numerical Parquet datasets have not yet been uploaded.** This repository does not currently constitute a public deposit of the data underlying the paper. The associated datasets and replication code can be requested from the corresponding author, subject to the source providers' terms. No dataset DOI has been minted. Do not describe the data as openly deposited until the files are present and independently checked.

## Scope of reproduction

The `targets` graph is designed to regenerate, from the **original frozen, checked Parquet snapshots**:

- Seven independently recalculated calibration tables, plus country-specific estimation observations and source checks.
- Twenty numerical exhibit tables and 88 SVG figures.
- Fourteen external interpretation/mechanism tables and thirteen SVG figures.
- The audited full-country posterior FEVD summaries from the 28 original specification/country production jobs.

The two model specifications are S1 (fixed portfolio adjustment costs) and S2 (estimated portfolio adjustment costs); the submission text calls them FP and EP, respectively. Fourteen countries are analyzed: BFA, CIV, CMR, ETH, GHA, GIN, GMB, KEN, MDG, MRT, SEN, TZA, UGA, and ZAF.

**Boundary:** The included pipeline replays the paper's *post-estimation* calculations and verifies the original analytical calibration. It does **not** re-run Julia's MCMC estimation, construct the original BACI commodity concordances from untouched vendor files, or regenerate posterior draws from raw observations. Those steps rely on the original research pipeline and frozen inputs. An actual raw-data-to-posterior full replication would require a separate Parquet-only Julia estimation interface and rerunning the chains. No reproducibility claim is made for steps that have not been executed.

## Folder roles

| Folder | Contents |
| --- | --- |
| `R/`, `_targets.R` | Processing, data verification, calibration, figures, interpretation, targets dependency graph |
| `scripts/import-local-snapshots.R` | Read the author's original external CSV snapshots, convert to checked Parquet; copy original Parquet summary files without altering the originals |
| `scripts/audit-source.R` | R parser and inventory checks; does not start GitHub Actions |
| `data/source/` | Fourteen uniquely named input snapshots, in Parquet |
| `data/reference/` | Forty-three frozen numerical comparison tables, in Parquet |
| `data/production/` | 310 frozen summary Parquet files from 28 production jobs, plus two audit Parquets |
| `output/redesign/` | Rebuilt products: Parquet tables, audits, and SVG figures |

The last four paths are intentionally ignored in Git **until data provenance, licensing, checksums, and release scope are reviewed**. The `.gitattributes` file configures Git LFS for any Parquet files subsequently approved for public distribution. An empty directory in GitHub is not evidence that the data have been deposited.

## Reproduce on Windows

Requires the [rv](https://github.com/A2-ai/rv) R environment manager, R 4.6 compatible with the checked-in `rv.lock`, and the original local `sage-sheep` checkout containing **completed and validated** source snapshots and frozen production results. The original study's Julia environment is not needed to replay the existing posterior summaries.

```powershell
Set-Location C:\github\sage-sheep-data
rv.exe run -e "source('scripts/audit-source.R'); audit_source()"
$env:SAGE_SHEEP_ORIGINAL_REPO = "C:/github/sage-sheep"
rv.exe run -e "targets::tar_make(script='_targets_import.R', store='_targets/import')"
rv.exe run -e "source('scripts/audit-data-release.R'); audit_data_release()"
rv.exe run -e "targets::tar_make()"
rv.exe run -e "targets::tar_read(calibration_complete); targets::tar_read(exhibit_figures_verified); targets::tar_read(interpretation_complete)"
```

The isolated `_targets_import.R` stage calls the importer without interfering with the analysis `_targets.R` store. The importer checks that all inputs exist **before writing anything**, leaves the originals untouched, writes no CSV files, round-trip-validates numeric and textual values, records row/column counts and MD5 hashes in `data/metadata/input-inventory.parquet`, and verifies copied frozen production files byte-for-byte. It requires the 310 production summaries and the full migration/FEVD audits from the original completed run. If the original files are not present, the import fails rather than inventing numerical results or downloading a different data vintage.

After import, `scripts/audit-data-release.R` independently checks the 369 local Parquet files against the recorded inventory and checks the 310 original production hashes. The `targets` graph then verifies the numerical results against the frozen Parquet comparison tables, including the original 14-country means of foreign long-run variance shares (consumption: 34.6420224% and 30.6852363%; output: 1.5991721% and 0.9528318%). A source parsing audit is not a successful numerical rerun; execute the commands above on the author's workstation and preserve the complete logs.

## Original data sources and release/vintage constraints

- **BACI HS92 V202601**, CEPII: commodity-level bilateral trade, 2010–2023 for calibration. [CEPII BACI](https://www.cepii.fr/DATA_DOWNLOAD/baci/doc/baci_webpage.html). The exact HS product matching and lagged gross trade weights must be retained; using a newer release or HS classification would change the study.
- **ICP 2021**, World Bank, household/NPISH nominal food and total consumption expenditures: [ICP data](https://www.worldbank.org/en/programs/icp/data).
- **Penn World Table 11.0**, capital-output ratios, depreciation and growth, published 7 October 2025: [PWT 11.0](https://www.rug.nl/ggdc/productivity/pwt/) (dataset DOI [10.34894/FABVLR](https://doi.org/10.34894/FABVLR); **this is PWT's DOI, not this study's data DOI**).
- **External Wealth of Nations**, April 2026 vintage: net foreign assets excluding gold. Keep the 2010–2023 country coverage and vintage from the paper.
- **IMF Primary Commodity Price System**, World Bank Pink Sheet, Statistics Norway salmon-price series, and legacy IMF lamb prices: international commodity prices and backcasts. These have distinct reporting vintages and provenance. The IMF's copyright and usage terms can restrict bulk redistribution; do not publish IMF source records or reconstructed bulk price datasets without checking the applicable permission: [IMF copyright terms](https://www.imf.org/en/About/copyright-and-terms).
- **IMF WEO**, manufactures unit value index; **FAOSTAT** food-price series; **World Bank WDI**, relevant national accounts and real consumption.
- **Africa Supply and Use Tables (ASUT)**, 2010–2019, seven-country calibrated intermediate coefficients.

The paper and supplementary appendix document the exact transformations, indicator codes, periods, and bibliographic sources. World Bank datasets generally use CC BY 4.0 unless specific metadata say otherwise; PWT 11.0 is CC BY 4.0; CEPII BACI is identified in World Bank reproducibility catalog records as Etalab Open Licence 2.0. This does **not** establish that every source snapshot or merged derivative may be redistributed under the same terms. Check the exact source's licence and attribution conditions before making any files public.

## Preparing a public data deposit

1. Run the importer, then `tar_make()` to completion in the original locked R environment. Save the complete success log and `data/metadata/input-inventory.parquet`.
2. Review the source licences for redistributed material, especially derived trade weights and composite source data. Preserve provider references, original years/vintages, and the format/type/NA validation records.
3. Publish only the approved Parquet snapshots via Git LFS or a durable data archive with a stable DOI, and update this README's release status and the manuscript's Data Availability Statement **after** the files and downloads have actually been verified. Do not post raw vendor copies, institutional credentials, secrets, unpublished personal data, or the original private research repository.
4. Verify a fresh clone against published dataset hashes and run the pipeline in a clean local checkout. A link to this repository is currently a **code and data-access-instructions location**, not a DOI or proof that the datasets have been deposited.

The original author's manuscript, data and simulation results in the private `sage-sheep` repository are not changed by these scripts. No GitHub Actions workflow is installed or invoked.

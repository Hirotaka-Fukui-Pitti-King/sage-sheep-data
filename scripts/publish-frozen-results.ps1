# Run after stopping any previous full-MCMC pipeline. No numerical estimation.
param([string]$OriginalRepository = "C:\github\sage-sheep")
$ErrorActionPreference = "Stop"
Set-Location (Split-Path -Parent $PSScriptRoot)
function Invoke-CheckedGit {
    param([Parameter(Mandatory = $true)][string[]]$Arguments)
    & git @Arguments
    if ($LASTEXITCODE -ne 0) { throw "git failed: $Arguments" }
}
$branch = (Invoke-CheckedGit -Arguments @("branch", "--show-current"))
if ($branch -ne "main") { throw "Use the public repository's main branch." }
$staged = @(Invoke-CheckedGit -Arguments @("diff", "--cached", "--name-only"))
if ($staged.Count -ne 0) { throw "Resolve unrelated staged changes before publishing." }
$env:SAGE_SHEEP_ORIGINAL_REPO = (Resolve-Path $OriginalRepository).Path
try {
    & rv.exe run --no-sync -e "source('scripts/import-frozen-results.R'); import_frozen_results(Sys.getenv('SAGE_SHEEP_ORIGINAL_REPO'))"
    if ($LASTEXITCODE -ne 0) { throw "Parquet import or verification failed." }
} finally {
    Remove-Item Env:SAGE_SHEEP_ORIGINAL_REPO -ErrorAction SilentlyContinue
}
# The 340 files are small enough for ordinary Git (no LFS pointer).
Invoke-CheckedGit -Arguments @("add", "--", "data/production")
$project = "environment/replication/Project.toml"
$manifest = "environment/replication/Manifest.toml"
if ((Test-Path $project) -and (Test-Path $manifest)) {
    Invoke-CheckedGit -Arguments @("add", "--", $project, $manifest)
}
$staged = @(Invoke-CheckedGit -Arguments @("diff", "--cached", "--name-only"))
if ($staged.Count -gt 0) {
    Invoke-CheckedGit -Arguments @("commit", "-m", "Publish archived posterior draws and validated publication results")
}
Invoke-CheckedGit -Arguments @("push", "origin", "main")
Write-Host "Archived results published; no MCMC was run."

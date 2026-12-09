param(
    [Parameter(Mandatory = $true)]
    [string]$CifSourcePath,

    [Parameter(Mandatory = $true)]
    [string]$SourceName,

    [float]$MinRelativeIntensity = 5.0,
    [float]$TwoThetaMin = 5.0,
    [float]$TwoThetaMax = 90.0,
    [int]$MaxFiles = 0,
    [switch]$PublishToData,
    [string]$OverridesPath = ""
)

$ErrorActionPreference = "Stop"

$projectRoot = Split-Path -Parent (Split-Path -Parent $MyInvocation.MyCommand.Path)
$downloadRoot = Join-Path $projectRoot "downloaded_cifs"
$generatedRoot = Join-Path $projectRoot "generated"
$logRoot = Join-Path $projectRoot "generated_logs"
$dataRoot = Join-Path $projectRoot "data"
$targetDownloadDir = Join-Path $downloadRoot $SourceName
$sourcePath = (Resolve-Path $CifSourcePath).Path
$outputJson = Join-Path $generatedRoot ("reference_" + $SourceName + ".json")
$skippedLog = Join-Path $logRoot ("reference_" + $SourceName + "_skipped.txt")

New-Item -ItemType Directory -Path $downloadRoot -Force | Out-Null
New-Item -ItemType Directory -Path $generatedRoot -Force | Out-Null
New-Item -ItemType Directory -Path $logRoot -Force | Out-Null

$extension = [System.IO.Path]::GetExtension($sourcePath).ToLowerInvariant()
$buildInputDir = $sourcePath

if ($extension -eq ".zip") {
    if (Test-Path $targetDownloadDir) {
        Remove-Item -LiteralPath $targetDownloadDir -Recurse -Force
    }
    New-Item -ItemType Directory -Path $targetDownloadDir | Out-Null
    Write-Host "Extracting ZIP to $targetDownloadDir"
    Expand-Archive -LiteralPath $sourcePath -DestinationPath $targetDownloadDir -Force
    $buildInputDir = $targetDownloadDir
}
elseif (-not (Test-Path $sourcePath -PathType Container)) {
    throw "CifSourcePath must be a folder or a .zip archive."
}

$command = @(
    ".\scripts\build_reference_from_cif.py",
    "`"$buildInputDir`"",
    "--recursive",
    "--source-name", "`"$SourceName`"",
    "--output", "`"$outputJson`"",
    "--skipped-log", "`"$skippedLog`"",
    "--min-relative-intensity", "$MinRelativeIntensity",
    "--two-theta-min", "$TwoThetaMin",
    "--two-theta-max", "$TwoThetaMax"
)

if ($MaxFiles -gt 0) {
    $command += @("--max-files", "$MaxFiles")
}

if ($OverridesPath) {
    $resolvedOverrides = (Resolve-Path $OverridesPath).Path
    $command += @("--overrides", "`"$resolvedOverrides`"")
}

Push-Location $projectRoot
try {
    Write-Host "Building reference JSON for $SourceName"
    Invoke-Expression ("python " + ($command -join " "))

    Write-Host ""
    Write-Host "Current generated library summary"
    python .\scripts\summarize_reference_libraries.py .\generated

    if ($PublishToData) {
        Copy-Item -LiteralPath $outputJson -Destination (Join-Path $dataRoot ([System.IO.Path]::GetFileName($outputJson))) -Force
        Write-Host ""
        Write-Host "Published to data folder:"
        Write-Host (Join-Path $dataRoot ([System.IO.Path]::GetFileName($outputJson)))
    }
}
finally {
    Pop-Location
}

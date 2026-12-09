$ErrorActionPreference = "Stop"

$projectRoot = Split-Path -Parent $MyInvocation.MyCommand.Path
$releaseRoot = Join-Path $projectRoot "release"
$appName = "XRD Peak Analyzer"
$appRoot = Join-Path $releaseRoot $appName
$distRoot = Join-Path $projectRoot "dist"
$buildRoot = Join-Path $projectRoot "build"

Push-Location $projectRoot

try {
Write-Host "Installing PyInstaller if needed..."
python -m pip install pyinstaller

foreach ($path in @($buildRoot, $distRoot, $appRoot)) {
    if (Test-Path $path) {
        $resolved = (Resolve-Path $path).Path
        if ($resolved.StartsWith($projectRoot)) {
            try {
                Remove-Item -LiteralPath $resolved -Recurse -Force
            }
            catch {
                if ($resolved -eq $appRoot) {
                    $timestamp = Get-Date -Format "yyyyMMdd_HHmmss"
                    $appRoot = Join-Path $releaseRoot "$appName $timestamp"
                }
                else {
                    throw
                }
            }
        }
    }
}

Write-Host "Building exe..."
python -m PyInstaller `
    --noconfirm `
    --clean `
    --onefile `
    --windowed `
    --name $appName `
    .\launch_gui.py

New-Item -ItemType Directory -Path $appRoot | Out-Null
New-Item -ItemType Directory -Path (Join-Path $appRoot "data") | Out-Null
New-Item -ItemType Directory -Path (Join-Path $appRoot "docs") | Out-Null
New-Item -ItemType Directory -Path (Join-Path $appRoot "examples") | Out-Null
New-Item -ItemType Directory -Path (Join-Path $appRoot "inputs") | Out-Null
New-Item -ItemType Directory -Path (Join-Path $appRoot "outputs") | Out-Null

Copy-Item `
    -LiteralPath (Join-Path $distRoot "$appName.exe") `
    -Destination (Join-Path $appRoot "$appName.exe")

Copy-Item `
    -Path (Join-Path $projectRoot "data\*.json") `
    -Destination (Join-Path $appRoot "data")

Copy-Item `
    -Path (Join-Path $projectRoot "examples\*.txt") `
    -Destination (Join-Path $appRoot "examples")

Copy-Item `
    -Path (Join-Path $projectRoot "docs\*") `
    -Destination (Join-Path $appRoot "docs")

Write-Host ""
Write-Host "Build complete."
Write-Host "App folder: $appRoot"
}
finally {
    Pop-Location
}

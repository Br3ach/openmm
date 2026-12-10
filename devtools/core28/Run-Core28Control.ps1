[CmdletBinding()]
param(
    [Parameter(Mandatory)] [string] $Bundle,
    [Parameter(Mandatory)] [string] $Fixture,
    [Parameter(Mandatory)] [string] $Stage,
    [Parameter(Mandatory)] [string] $Evidence,
    [Parameter(Mandatory)] [ValidateRange(0, 3600)] [int] $TimeoutSeconds,
    [Parameter(Mandatory)] [ValidateScript({ $_ -ge 0 })] [long] $ObservedPrivateLimitBytes
)

$ErrorActionPreference = 'Stop'
$Bundle = (Resolve-Path -LiteralPath $Bundle).Path
$Fixture = (Resolve-Path -LiteralPath $Fixture).Path
$Stage = (New-Item -ItemType Directory -Path $Stage -ErrorAction Stop).FullName
$Evidence = (New-Item -ItemType Directory -Path $Evidence -ErrorAction Stop).FullName
$work = (New-Item -ItemType Directory -Path (Join-Path $Stage 'work')).FullName
$unit = (New-Item -ItemType Directory -Path (Join-Path $work 'fixture')).FullName
Get-ChildItem -LiteralPath $Bundle -File |
        Where-Object { $_.Name -in 'FahCore_28.exe', 'core-meta.json' -or
                ($_.Extension -eq '.dll' -and $_.BaseName -notlike '* - Copy') } |
        Copy-Item -Destination $Stage

$core = Join-Path $Stage 'FahCore_28.exe'
$coreHash = (Get-FileHash -LiteralPath $core).Hash
if ($coreHash -ne '9E27F4493C83A31E8FB0403248629909A67F8FC9C3A7AC6A41AFA6DC93133436') {
    throw 'The staged executable does not match the authenticated Core28 8.3.1 build.'
}
$inputPath = Join-Path $unit 'wudata_01.dat'
Copy-Item -LiteralPath $Fixture -Destination $inputPath
$fixtureHash = (Get-FileHash -LiteralPath $inputPath).Hash
if ($fixtureHash -ne (Get-FileHash -LiteralPath $Fixture).Hash) { throw 'Fixture copy mismatch.' }

$arguments = @('-dir', 'fixture', '-suffix', '01', '-version', '8.5.6', '-lifeline', "$PID",
        '-gpu-vendor', 'nvidia', '-cuda-device', '0')
$launch = @{
    FilePath = $core
    ArgumentList = $arguments
    WorkingDirectory = $work
    WindowStyle = 'Hidden'
    PassThru = $true
    RedirectStandardOutput = Join-Path $Evidence 'stdout.log'
    RedirectStandardError = Join-Path $Evidence 'stderr.log'
}
$timer = [Diagnostics.Stopwatch]::StartNew()
$tempDirectory = (New-Item -ItemType Directory -Path (Join-Path $Stage 'temp')).FullName
$driverCache = (New-Item -ItemType Directory -Path (Join-Path $Stage 'cuda-cache')).FullName
$kernelCache = (New-Item -ItemType Directory -Path (Join-Path $Stage 'openmm-cache')).FullName
$previous = @{
    PATH = $env:PATH
    OPENMM_PLUGIN_DIR = $env:OPENMM_PLUGIN_DIR
    OPENMM_CACHE_DIR = $env:OPENMM_CACHE_DIR
    CUDA_CACHE_PATH = $env:CUDA_CACHE_PATH
    TEMP = $env:TEMP
    TMP = $env:TMP
}
try {
    $env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
    $env:OPENMM_PLUGIN_DIR = $Stage
    $env:OPENMM_CACHE_DIR = $kernelCache
    $env:CUDA_CACHE_PATH = $driverCache
    $env:TEMP = $tempDirectory
    $env:TMP = $tempDirectory
    $process = Start-Process @launch
}
finally {
    foreach ($name in $previous.Keys) {
        $environmentPath = "Env:$name"
        if ($null -eq $previous[$name]) {
            Remove-Item -LiteralPath $environmentPath -ErrorAction SilentlyContinue
        }
        else {
            Set-Item -LiteralPath $environmentPath -Value $previous[$name]
        }
    }
}
$modules = @{}
$observedPrivate = 0L
$observedWorkingSetPeak = 0L
$stopReason = $null
$moduleReadError = $null
try {
    while (-not $process.WaitForExit(500)) {
        $process.Refresh()
        $observedPrivate = [Math]::Max($observedPrivate, $process.PrivateMemorySize64)
        $observedWorkingSetPeak = [Math]::Max($observedWorkingSetPeak, $process.PeakWorkingSet64)
        try {
            foreach ($module in $process.Modules) {
                if ($module.FileName.StartsWith("$Stage\", [StringComparison]::OrdinalIgnoreCase)) {
                    $modules[$module.ModuleName] = $module.FileName
                }
            }
        }
        catch {
            $moduleReadError = $_.Exception.Message
        }
        if ($ObservedPrivateLimitBytes -gt 0 -and $observedPrivate -gt $ObservedPrivateLimitBytes) {
            $stopReason = 'Observed private-commit limit'
            break
        }
        if ($TimeoutSeconds -gt 0 -and $timer.Elapsed.TotalSeconds -ge $TimeoutSeconds) {
            $stopReason = 'Wall-time limit'
            break
        }
    }
}
finally {
    if (-not $process.HasExited) { $process.Kill(); $process.WaitForExit() }
}

$status = [ordered]@{
    arguments = $arguments
    processId = $process.Id
    exitCode = $process.ExitCode
    stopReason = $stopReason
    timeoutSeconds = if ($TimeoutSeconds -gt 0) { $TimeoutSeconds } else { $null }
    observedPrivateLimitBytes = if ($ObservedPrivateLimitBytes -gt 0) { $ObservedPrivateLimitBytes } else { $null }
    seconds = $timer.Elapsed.TotalSeconds
    fixtureSha256 = $fixtureHash
    observedPrivateBytes = $observedPrivate
    observedPeakWorkingSetBytes = $observedWorkingSetPeak
    moduleReadError = $moduleReadError
    loadedModules = @(foreach ($name in $modules.Keys) {
        [ordered]@{ name = $name; path = $modules[$name]; sha256 = (Get-FileHash -LiteralPath $modules[$name]).Hash }
    })
}
$status | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $Evidence 'status.json')
Get-ChildItem -LiteralPath $unit -Filter 'science.log' -Recurse -File |
        Copy-Item -Destination (Join-Path $Evidence 'science.log')
$status | ConvertTo-Json -Depth 5
if ($process.ExitCode -ne 100 -or $null -ne $stopReason) { exit 1 }

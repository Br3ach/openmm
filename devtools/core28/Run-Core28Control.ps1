[CmdletBinding()]
param(
    [Parameter(Mandatory)] [string] $Bundle,
    [Parameter(Mandatory)] [string] $Fixture,
    [Parameter(Mandatory)] [string] $Stage,
    [Parameter(Mandatory)] [string] $Evidence,
    [Parameter(Mandatory)] [ValidateRange(0, 3600)] [int] $TimeoutSeconds,
    [Parameter(Mandatory)] [ValidateScript({ $_ -ge 0 })] [long] $ObservedPrivateLimitBytes,
    [string] $ResumeSnapshot,
    [ValidateSet('25000', '125000')] [int] $ResumeStep = 25000,
    [switch] $ShortReplay,
    [string] $CaptureCheckpoint,
    [switch] $PrepareOnly,
    [switch] $UsePreparedStage,
    [ValidateSet('Inherit', 'Default', 'Disabled')] [string] $BarostatCheckpointMode = 'Inherit'
)

$ErrorActionPreference = 'Stop'
if (($PrepareOnly -or $UsePreparedStage) -and -not $ResumeSnapshot) {
    throw 'Preparing or using an existing stage requires a resume snapshot.'
}
if ($BarostatCheckpointMode -ne 'Inherit' -and -not $ShortReplay) {
    throw 'An explicit barostat checkpoint mode requires an offline short replay.'
}
if ($ShortReplay -or $CaptureCheckpoint) {
    if (-not $ShortReplay -or $env:CODEX_SANDBOX_NETWORK_DISABLED -ne '1' -or
            [bool]$CaptureCheckpoint -eq [bool]$ResumeSnapshot -or $ResumeStep -ne 25000) {
        throw 'Short replay requires offline execution and exactly one of a capture destination or step 25000 resume snapshot.'
    }
    if ($CaptureCheckpoint -and $BarostatCheckpointMode -ne 'Inherit' -and (Test-Path -LiteralPath $CaptureCheckpoint)) {
        throw 'Barostat checkpoint verification requires a fresh capture destination.'
    }
    . (Join-Path $PSScriptRoot 'Core28ShortReplay.ps1')
}
$requiredFiles = @('01\checkpoint', '01\checkpt.crc', '01\stepsDone', '01\numRetries',
    '01\positions.xtc', '01\science.log', '01\core.xml', '01\integrator.xml',
    '01\state.xml.bz2', '01\system.xml.bz2', 'wuinfo_01.dat')
$Bundle = (Resolve-Path -LiteralPath $Bundle).Path
$Fixture = (Resolve-Path -LiteralPath $Fixture).Path
$bundleFiles = Get-ChildItem -LiteralPath $Bundle -File | Where-Object {
    $_.Name -in 'FahCore_28.exe', 'core-meta.json' -or
    ($_.Extension -eq '.dll' -and $_.BaseName -notlike '* - Copy')
}
if ($UsePreparedStage) {
    $Stage = (Resolve-Path -LiteralPath $Stage).Path
    $Evidence = (Resolve-Path -LiteralPath $Evidence).Path
    $work = Join-Path $Stage 'work'
    $unit = Join-Path $work 'fixture'
    if (-not (Test-Path -LiteralPath (Join-Path $Evidence 'resume-input.json')) -or
            (Test-Path -LiteralPath (Join-Path $Evidence 'stdout.log')) -or
            (Test-Path -LiteralPath (Join-Path $unit 'wudata_01.lock'))) {
        throw 'Expected a prepared stage that has never been launched.'
    }
    foreach ($file in $bundleFiles) {
        $stagedFile = Join-Path $Stage $file.Name
        if ((Get-FileHash -LiteralPath $stagedFile).Hash -ne (Get-FileHash -LiteralPath $file.FullName).Hash) {
            throw "Prepared bundle member has changed: $($file.Name)"
        }
    }
} else {
    $Stage = (New-Item -ItemType Directory -Path $Stage -ErrorAction Stop).FullName
    $Evidence = (New-Item -ItemType Directory -Path $Evidence -ErrorAction Stop).FullName
    $work = (New-Item -ItemType Directory -Path (Join-Path $Stage 'work')).FullName
    $unit = (New-Item -ItemType Directory -Path (Join-Path $work 'fixture')).FullName
    $bundleFiles | Copy-Item -Destination $Stage
}

$core = Join-Path $Stage 'FahCore_28.exe'
$coreHash = (Get-FileHash -LiteralPath $core).Hash
if ($coreHash -ne '9E27F4493C83A31E8FB0403248629909A67F8FC9C3A7AC6A41AFA6DC93133436') {
    throw 'The staged executable does not match the authenticated Core28 8.3.1 build.'
}
$inputPath = Join-Path $unit 'wudata_01.dat'
if (-not $UsePreparedStage) { Copy-Item -LiteralPath $Fixture -Destination $inputPath }
$fixtureHash = (Get-FileHash -LiteralPath $inputPath).Hash
if ($fixtureHash -ne (Get-FileHash -LiteralPath $Fixture).Hash) { throw 'Fixture copy mismatch.' }

if ($ResumeSnapshot) {
    if ($env:CODEX_SANDBOX_NETWORK_DISABLED -ne '1') {
        throw 'A resume test requires the network-disabled execution profile.'
    }
    $snapshot = (Resolve-Path -LiteralPath $ResumeSnapshot).Path
    $manifestPath = Join-Path $snapshot 'snapshot.json'
    $manifest = Get-Content -LiteralPath $manifestPath -Raw | ConvertFrom-Json
    if ($manifest.checkpointStep -ne $ResumeStep -or $manifest.signedInputSha256 -ne $fixtureHash) {
        throw "The step $ResumeStep snapshot does not match the signed fixture."
    }
    if (-not $PrepareOnly -and $manifest.launchReady -eq $false) {
        throw 'The interrupted snapshot must be aligned before launch.'
    }
    $listed = @($manifest.files | ForEach-Object path)
    if ($listed.Count -ne $requiredFiles.Count -or (Compare-Object $requiredFiles $listed)) {
        throw 'The snapshot file list differs from the verified resume inputs.'
    }
    if (-not $UsePreparedStage) { $null = New-Item -ItemType Directory -Path (Join-Path $unit '01') }
    foreach ($entry in $manifest.files) {
        $source = Join-Path (Join-Path $snapshot 'fixture') $entry.path
        $destination = Join-Path $unit $entry.path
        if (-not $UsePreparedStage) { Copy-Item -LiteralPath $source -Destination $destination }
        if ((Get-Item -LiteralPath $destination).Length -ne $entry.bytes -or
                (Get-FileHash -LiteralPath $destination).Hash -ne $entry.sha256) {
            throw "Staged resume input differs from the snapshot: $($entry.path)"
        }
    }
    $marker = (Get-Content -LiteralPath (Join-Path $unit '01\stepsDone') -Raw).Trim()
    if ($marker -ne [string]$ResumeStep) { throw "The staged checkpoint step marker is not $ResumeStep." }
    [ordered]@{
        checkpointStep = $manifest.checkpointStep
        snapshotSha256 = (Get-FileHash -LiteralPath $manifestPath).Hash
        fixtureSha256 = $fixtureHash
        files = $manifest.files
    } | ConvertTo-Json -Depth 6 | Set-Content -LiteralPath (Join-Path $Evidence 'resume-input.json')
}
if ($PrepareOnly) { return }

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
if ($BarostatCheckpointMode -ne 'Inherit') {
    $previous['OPENMM_CORE28_BAROSTAT_CHECKPOINT'] = $env:OPENMM_CORE28_BAROSTAT_CHECKPOINT
}
try {
    $env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
    $env:OPENMM_PLUGIN_DIR = $Stage
    $env:OPENMM_CACHE_DIR = $kernelCache
    $env:CUDA_CACHE_PATH = $driverCache
    $env:TEMP = $tempDirectory
    $env:TMP = $tempDirectory
    switch ($BarostatCheckpointMode) {
        'Default' { Remove-Item -LiteralPath 'Env:OPENMM_CORE28_BAROSTAT_CHECKPOINT' -ErrorAction SilentlyContinue }
        'Disabled' { $env:OPENMM_CORE28_BAROSTAT_CHECKPOINT = '0' }
    }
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
$milestoneError = $null
$replayFrame = $null
$nextReplayCheck = 0.0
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
        if ($ShortReplay -and $timer.Elapsed.TotalSeconds -ge $nextReplayCheck) {
            $nextReplayCheck = $timer.Elapsed.TotalSeconds + 2
            try {
                $replayFrame = Save-Core28ReplayMilestones -Unit $unit -Evidence $Evidence -Capture $CaptureCheckpoint `
                    -InputPaths $requiredFiles -FixtureHash $fixtureHash -IsResume:([bool]$ResumeSnapshot) `
                    -BarostatCheckpointMode $BarostatCheckpointMode
                if ($replayFrame) {
                    $stopReason = 'Planned stop after complete step 30000 trajectory frame'
                    break
                }
            }
            catch {
                $milestoneError = $_.Exception.Message
                $stopReason = 'Short replay evidence collection failed'
                break
            }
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
    barostatCheckpointMode = $BarostatCheckpointMode
    observedPrivateBytes = $observedPrivate
    observedPeakWorkingSetBytes = $observedWorkingSetPeak
    moduleReadError = $moduleReadError
    milestoneError = $milestoneError
    replayFrame = $replayFrame
    loadedModules = @(foreach ($name in $modules.Keys) {
        [ordered]@{ name = $name; path = $modules[$name]; sha256 = (Get-FileHash -LiteralPath $modules[$name]).Hash }
    })
}
$status | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $Evidence 'status.json')
Get-ChildItem -LiteralPath $unit -Filter 'science.log' -Recurse -File |
        Copy-Item -Destination (Join-Path $Evidence 'science.log')
$status | ConvertTo-Json -Depth 5
if ($ShortReplay -and $replayFrame -and $stopReason -eq 'Planned stop after complete step 30000 trajectory frame') { return }
if ($process.ExitCode -ne 100 -or $null -ne $stopReason) { exit 1 }

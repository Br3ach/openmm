[CmdletBinding()]
param(
    [Parameter(Mandatory)] [string] $Reference,
    [Parameter(Mandatory)] [string] $Candidate,
    [Parameter(Mandatory)] [string] $WorkDir
)

$ErrorActionPreference = 'Stop'
$Reference = (Resolve-Path -LiteralPath $Reference).Path
$Candidate = (Resolve-Path -LiteralPath $Candidate).Path
$WorkDir = (New-Item -ItemType Directory -Path $WorkDir -ErrorAction Stop).FullName
$env:PATH = "$env:SystemRoot\System32;$env:SystemRoot"
$raw = Join-Path $WorkDir 'runs.jsonl'

function Invoke-CheckpointCase($directory, $test, $precision, $mode, $file) {
    $env:OPENMM_PLUGIN_DIR = $directory
    $env:CUDA_CACHE_PATH = Join-Path $WorkDir ("jit-cache-" + (Split-Path -Leaf $directory))
    $exe = Join-Path $directory "$test.exe"
    Push-Location -LiteralPath $directory
    try {
        $output = & $exe $precision $mode $file 2>&1
        $status = $LASTEXITCODE
    }
    finally {
        Pop-Location
    }
    $line = $output | Where-Object { "$_" -match '^\{' } | Select-Object -Last 1
    $parsed = if ($line) { $line | ConvertFrom-Json }
    $record = [pscustomobject]@{
        directory = $directory
        test = $test
        precision = $precision
        mode = $mode
        file = $file
        exitCode = $status
        data = $parsed
        output = @($output | ForEach-Object ToString)
    }
    Add-Content -LiteralPath $raw -Value ($record | ConvertTo-Json -Depth 7 -Compress)
    $record
}

$rows = foreach ($test in 'TestCudaCheckpointChunks', 'TestCudaMoleculeGroups', 'TestCudaSettleSnapshots') {
    foreach ($precision in 'single', 'mixed', 'double') {
        $referenceFile = Join-Path $WorkDir "$test-$precision-reference.chk"
        $candidateFile = Join-Path $WorkDir "$test-$precision-candidate.chk"
        $referenceSave = Invoke-CheckpointCase $Reference $test $precision save $referenceFile
        $candidateSave = Invoke-CheckpointCase $Candidate $test $precision save $candidateFile
        $referenceToCandidate = if ($referenceSave.exitCode -eq 0) {
            Invoke-CheckpointCase $Candidate $test $precision load $referenceFile
        }
        $candidateToReference = if ($candidateSave.exitCode -eq 0) {
            Invoke-CheckpointCase $Reference $test $precision load $candidateFile
        }
        $key = if ($test -eq 'TestCudaSettleSnapshots') { 'fingerprint' } else { 'state' }
        $success = $referenceSave.exitCode -eq 0 -and $candidateSave.exitCode -eq 0 -and
                $referenceToCandidate.exitCode -eq 0 -and $candidateToReference.exitCode -eq 0
        $exactState = $success -and $null -ne $referenceSave.data.$key -and
                $referenceSave.data.$key -eq $candidateSave.data.$key -and
                $referenceSave.data.$key -eq $referenceToCandidate.data.$key -and
                $referenceSave.data.$key -eq $candidateToReference.data.$key
        $exactRngCheckpoint = if ($test -eq 'TestCudaCheckpointChunks' -and $success) {
            (Get-FileHash -LiteralPath $referenceFile).Hash -eq (Get-FileHash -LiteralPath $candidateFile).Hash
        }
        [pscustomobject]@{
            test = $test
            precision = $precision
            successfulExchange = $success
            exactState = $exactState
            exactRngCheckpoint = $exactRngCheckpoint
            pass = $exactState -and ($test -ne 'TestCudaCheckpointChunks' -or $exactRngCheckpoint)
        }
    }
}
$rows | ConvertTo-Json | Set-Content -LiteralPath (Join-Path $WorkDir 'summary.json')
$rows | Format-Table -AutoSize
if ($rows | Where-Object { -not $_.pass }) { exit 1 }

function Read-Core28SharedBytes([string] $Path) {
    $stream = [IO.File]::Open($Path, [IO.FileMode]::Open, [IO.FileAccess]::Read, [IO.FileShare]::ReadWrite)
    $buffer = [IO.MemoryStream]::new()
    try { $stream.CopyTo($buffer); return ,$buffer.ToArray() }
    finally { $buffer.Dispose(); $stream.Dispose() }
}

function Get-Core28XtcProgress([byte[]] $Bytes) {
    $offset = 0
    $step = 0
    while ($Bytes.Length - $offset -ge 92) {
        $magic = [Net.IPAddress]::NetworkToHostOrder([BitConverter]::ToInt32($Bytes, $offset))
        $atoms = [Net.IPAddress]::NetworkToHostOrder([BitConverter]::ToInt32($Bytes, $offset + 4))
        $nextStep = [Net.IPAddress]::NetworkToHostOrder([BitConverter]::ToInt32($Bytes, $offset + 8))
        $coords = [Net.IPAddress]::NetworkToHostOrder([BitConverter]::ToInt32($Bytes, $offset + 52))
        $payload = [Net.IPAddress]::NetworkToHostOrder([BitConverter]::ToInt32($Bytes, $offset + 88))
        if ($magic -ne 1995 -or $atoms -ne 6393 -or $coords -ne $atoms -or $nextStep -ne $step + 5000 -or $payload -le 0) {
            throw "Unexpected XTC header at byte $offset."
        }
        $frameEnd = $offset + 92 + [long]([Math]::Ceiling($payload / 4.0) * 4)
        if ($frameEnd -gt $Bytes.Length) { break }
        $step = $nextStep
        $offset = $frameEnd
    }
    @{ step = $step; complete = $offset -eq $Bytes.Length }
}

function Test-Core28ReplayBarostatRecord([string] $Path, [string] $Mode) {
    # This fixture has one isotropic barostat, whose version 1 record ends the file.
    $recordLength = 59
    $stream = [IO.File]::OpenRead($Path)
    $reader = [IO.BinaryReader]::new($stream)
    try {
        if ($stream.Length -lt $recordLength) { throw 'The archived checkpoint is too short to verify.' }
        $stream.Position = $stream.Length - $recordLength
        $tail = $reader.ReadBytes($recordLength)
    }
    finally { $reader.Dispose() }

    $hasRecord = $tail[0] -eq 248 -and [Text.Encoding]::ASCII.GetString($tail, 1, 22) -ceq 'OpenMM-Core28-Barostat'
    if ($Mode -eq 'Default' -and (-not $hasRecord -or [BitConverter]::ToUInt32($tail, 23) -ne 1 -or
            [BitConverter]::ToUInt32($tail, 27) -ne 1 -or [BitConverter]::ToInt32($tail, 31) -ne 5 -or
            [BitConverter]::ToInt32($tail, 35) -ne 25)) {
        throw 'With the override unset, the checkpoint must include the expected isotropic barostat record.'
    }
    if ($Mode -eq 'Disabled' -and $hasRecord) {
        throw 'With the override set to 0, the checkpoint must omit the isotropic barostat record.'
    }
    return $hasRecord
}

function Save-Core28ReplayCheckpoint {
    param([string] $Unit, [string] $Capture, [string[]] $InputPaths, [string] $FixtureHash,
        [string] $BarostatCheckpointMode = 'Inherit')
    $live = Join-Path $Unit '01'
    $marker = Join-Path $live 'stepsDone'
    $checkpoint = Join-Path $live 'checkpoint'
    $checkpointTime = (Get-Item -LiteralPath $checkpoint).LastWriteTimeUtc
    if ((Get-Content -LiteralPath $marker -Raw).Trim() -ne '25000') { throw 'Unexpected live checkpoint step marker.' }
    $pending = "$Capture.pending-$PID"
    $null = New-Item -ItemType Directory -Path (Join-Path $pending 'fixture\01')
    $files = foreach ($name in $InputPaths) {
        $source = Join-Path $Unit $name
        $target = Join-Path $pending "fixture\$name"
        $before = Get-Item -LiteralPath $source
        $read = [IO.File]::Open($source, [IO.FileMode]::Open, [IO.FileAccess]::Read, [IO.FileShare]::ReadWrite)
        try {
            $write = [IO.File]::Open($target, [IO.FileMode]::CreateNew, [IO.FileAccess]::Write)
            try { $read.CopyTo($write) }
            finally { $write.Dispose() }
            $read.Position = 0
            $hash = (Get-FileHash -InputStream $read).Hash
        }
        finally { $read.Dispose() }
        $after = Get-Item -LiteralPath $source
        if ($after.Length -ne $before.Length -or $after.LastWriteTimeUtc -ne $before.LastWriteTimeUtc -or
                (Get-Item -LiteralPath $target).Length -ne $before.Length -or (Get-FileHash -LiteralPath $target).Hash -ne $hash) {
            throw "Checkpoint file changed during capture: $name"
        }
        [ordered]@{ path = $name; bytes = $before.Length; sha256 = $hash; lastWriteUtc = $before.LastWriteTimeUtc.ToString('o') }
    }
    $xtc = Get-Core28XtcProgress ([IO.File]::ReadAllBytes((Join-Path $pending 'fixture\01\positions.xtc')))
    $science = Get-Content -LiteralPath (Join-Path $pending 'fixture\01\science.log') -Raw
    $progress = [regex]::Matches($science, '(?m)^Completed (\d+) out of 500000 steps')
    if (-not $xtc.complete -or $xtc.step -ne 25000 -or $progress.Count -eq 0 -or $progress[-1].Groups[1].Value -ne '25000' -or
            $science -notmatch '(?m)^Checkpoint completed at step 25000\b' -or
            (Get-Content -LiteralPath (Join-Path $pending 'fixture\01\stepsDone') -Raw).Trim() -ne '25000' -or
            (Get-Item -LiteralPath $checkpoint).LastWriteTimeUtc -ne $checkpointTime) {
        throw 'The archived checkpoint records disagree at step 25000.'
    }
    $manifest = [ordered]@{
        checkpointStep = 25000
        checkpointWriteUtc = $checkpointTime.ToString('o')
        signedInputSha256 = $FixtureHash
        launchReady = $true
        files = @($files)
    }
    if ($BarostatCheckpointMode -ne 'Inherit') {
        $manifest.barostatCheckpointMode = $BarostatCheckpointMode
        $manifest.barostatRecordPresent = Test-Core28ReplayBarostatRecord (Join-Path $pending 'fixture\01\checkpoint') $BarostatCheckpointMode
    }
    $manifest | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $pending 'snapshot.json')
    Rename-Item -LiteralPath $pending -NewName (Split-Path -Leaf $Capture)
}

function Save-Core28ReplayMilestones {
    param([string] $Unit, [string] $Evidence, [string] $Capture, [string[]] $InputPaths, [string] $FixtureHash,
        [switch] $IsResume, [string] $BarostatCheckpointMode = 'Inherit')
    $live = Join-Path $Unit '01'
    $sciencePath = Join-Path $live 'science.log'
    if (-not (Test-Path -LiteralPath $sciencePath)) { return }
    $scienceBytes = Read-Core28SharedBytes $sciencePath
    $science = [Text.Encoding]::UTF8.GetString($scienceBytes)
    if ($Capture -and -not (Test-Path -LiteralPath $Capture) -and $science -match '(?m)^Checkpoint completed at step 25000\b') {
        Save-Core28ReplayCheckpoint $Unit $Capture $InputPaths $FixtureHash $BarostatCheckpointMode
    }
    if ($science -notmatch '(?m)^Completed 30000 out of 500000 steps') { return }
    if ($IsResume -and $science -notmatch '(?m)^  Binary checkpoint read\. Resuming from step 25000\b') {
        throw 'The resumed science log does not confirm loading the 25000 checkpoint.'
    }
    if ($Capture -and -not (Test-Path -LiteralPath (Join-Path $Capture 'snapshot.json'))) { throw 'The 25000 checkpoint was not captured.' }
    $xtc = Read-Core28SharedBytes (Join-Path $live 'positions.xtc')
    $progress = Get-Core28XtcProgress $xtc
    if ($progress.step -gt 30000) { throw 'The intended 30000-step stop window passed.' }
    if (-not $progress.complete -or $progress.step -ne 30000) { return }
    $xtcPath = Join-Path $Evidence 'positions-30000.xtc'
    [IO.File]::WriteAllBytes($xtcPath, $xtc)
    [IO.File]::WriteAllBytes((Join-Path $Evidence 'science-30000.log'), $scienceBytes)
    @{ step = 30000; frameCount = 6; trajectorySha256 = (Get-FileHash -LiteralPath $xtcPath).Hash }
}

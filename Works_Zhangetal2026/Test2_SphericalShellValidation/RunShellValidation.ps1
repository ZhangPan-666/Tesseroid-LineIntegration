param([Parameter(Mandatory)][string]$OutputDir)
$ErrorActionPreference='Stop'
$root = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..\..')).Path
$out = [IO.Path]::GetFullPath($OutputDir)
$null = New-Item -ItemType Directory -Path $out -Force
$exe = Join-Path $out 'shell_sample.exe'
$source = Join-Path $PSScriptRoot 'Test2.cpp'
if (!(Get-Command icx-cl.exe -ErrorAction SilentlyContinue)) {
    & $env:ComSpec /d /c 'call "C:\Program Files (x86)\Intel\oneAPI\setvars.bat" >nul 2>&1 && set' |
        ForEach-Object {
            if ($_ -match '^([^=]+)=(.*)$') { [Environment]::SetEnvironmentVariable($Matches[1], $Matches[2]) }
        }
}
$compiler = (Get-Command icx-cl.exe -ErrorAction Stop).Source
$flags = '/nologo','/O2','/fp:precise','/Qopenmp','/std:c++17','/EHsc','/DTLI_SHELL_SAMPLE'
if ([System.Runtime.Intrinsics.X86.Avx2]::IsSupported -and [System.Runtime.Intrinsics.X86.Fma]::IsSupported) {
    $flags += '/arch:AVX2'
}
$obj = Join-Path $out 'shell_sample.obj'
& $compiler @flags $source "/Fo:$obj" "/Fe:$exe"
if ($LASTEXITCODE) { throw 'Shell sample compilation failed.' }
Remove-Item -LiteralPath $obj
$env:OMP_WAIT_POLICY = 'PASSIVE'

$files = [ordered]@{}
foreach ($path in @($source, $PSCommandPath, $exe)) {
    $key = [IO.Path]::GetRelativePath($root, $path).Replace('\','/')
    $files[$key] = (Get-FileHash -LiteralPath $path -Algorithm SHA256).Hash.ToLowerInvariant()
}

$log = Join-Path $out 'run_log.txt'
$errorLog = Join-Path $out 'run_stderr.tmp'
$start = [DateTimeOffset]::Now
$p = Start-Process -FilePath $exe -ArgumentList ('"{0}"' -f $out) -WindowStyle Hidden -PassThru -RedirectStandardOutput $log -RedirectStandardError $errorLog
try { $p.PriorityClass = 'BelowNormal' } catch { }
$peakBytes = 0L
$minimumAvailable = [long]::MaxValue
while (!$p.HasExited) {
    $p.Refresh()
    if (!$p.HasExited) { $peakBytes = [Math]::Max($peakBytes,$p.PeakWorkingSet64) }
    $available = (Get-CimInstance Win32_OperatingSystem).FreePhysicalMemory * 1024L
    $minimumAvailable = [Math]::Min($minimumAvailable,$available)
    Start-Sleep -Seconds 5
}
$p.WaitForExit()
$end = [DateTimeOffset]::Now
if ($p.ExitCode -ne 0) { throw (Get-Content -LiteralPath $errorLog -Raw) }
Remove-Item -LiteralPath $errorLog
$lines = Get-Content -LiteralPath $log
$caseSeconds = @($lines | ForEach-Object {
    if ($_ -match '^Test [678] completed in ([\d.]+) s$') {
        [double]::Parse($Matches[1],[Globalization.CultureInfo]::InvariantCulture)
    }
})
if ($caseSeconds.Count -ne 3 -or
    @($lines | Where-Object {$_ -match '539 direct points, 15 OpenMP threads$'}).Count -ne 3) {
    throw 'Unexpected shell execution record.'
}
foreach ($item in Get-ChildItem -LiteralPath $out -File) {
    if ($item.Name -like 'ResultsPan_*.dat' -or $item.Name -like 'ShellDirect_*.dat' -or $item.Name -eq 'run_log.txt') {
        $key = [IO.Path]::GetRelativePath($root,$item.FullName).Replace('\','/')
        $files[$key] = (Get-FileHash -LiteralPath $item.FullName -Algorithm SHA256).Hash.ToLowerInvariant()
    }
}
$meta = [ordered]@{
    started_local = $start.ToString('o')
    ended_local = $end.ToString('o')
    compiler = (& $compiler --version | Select-Object -First 1)
    flags = $flags -join ' '
    threads = 15
    g = 1
    rho = 1
    abs_tol = 0
    rel_tol = 0
    height_km = @(1,-31,-15)
    wall_seconds_by_height = $caseSeconds
    direct_points_per_height = 539
    expanded_grid_points_per_height = 64800
    source_grid_points = 64800
    longitude_sampling = '0.5 degrees east, all 180 latitudes; remaining 359 longitudes at latitude index (37*i)%180'
    peak_working_set_mib = [Math]::Round($peakBytes / 1MB,2)
    min_available_memory_mib = [Math]::Round($minimumAvailable / 1MB,2)
    files = $files
}
$meta | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath (Join-Path $out 'shell_run_manifest.json') -Encoding utf8
$lines

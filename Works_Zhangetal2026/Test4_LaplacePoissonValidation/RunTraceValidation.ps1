param(
    [string] $OutDir = (Join-Path ([IO.Path]::GetTempPath()) ('TLI-trace-' + (Get-Date -Format 'yyyyMMdd-HHmmss'))),
    [string] $MatlabExe = 'matlab.exe'
)
$ErrorActionPreference = 'Stop'
if (Test-Path -LiteralPath $OutDir) { throw "Choose a new output directory: $OutDir" }
$MatlabExe = (Get-Command -Name $MatlabExe -CommandType Application -ErrorAction Stop | Select-Object -First 1).Source
$oneapi = if ($env:TLI_ONEAPI_ROOT) { $env:TLI_ONEAPI_ROOT } else { 'C:\Program Files (x86)\Intel\oneAPI' }
$env:Path = (Join-Path $oneapi 'compiler\latest\bin') + ';' + $env:Path
$env:OMP_WAIT_POLICY = 'PASSIVE'
$env:OMP_THREAD_LIMIT = '15'
$env:KMP_BLOCKTIME = '0'

$OutDir = (New-Item -ItemType Directory -Path $OutDir).FullName
$exe = Join-Path $OutDir 'Test4_Work1_GravityEstimate.exe'
$object = Join-Path $OutDir 'Test4_Work1_GravityEstimate.obj'
Push-Location -LiteralPath (Join-Path $PSScriptRoot 'Cpp')
try {
    $flags = '/nologo /O2 /fp:precise /std:c++17 /EHsc /MD /Qopenmp'
    $command = 'call "{0}\setvars.bat" >nul 2>&1 && icx-cl {1} /Fo:"{2}" /Fe:"{3}" Test4_Work1_GravityEstimate.cpp' -f $oneapi, $flags, $object, $exe
    & cmd.exe /d /s /c $command
    if ($LASTEXITCODE -ne 0) { throw 'Trace driver compilation failed.' }
} finally {
    Pop-Location
    if (Test-Path -LiteralPath $object) { Remove-Item -LiteralPath $object }
}

foreach ($height in '1', '-31', '-15') {
    $inputFile = Join-Path $PSScriptRoot "TFG_${height}km.ForPar"
    $outputFile = Join-Path $OutDir "ResultsPan_${height}km.dat"
    $stdout = Join-Path $OutDir "trace_${height}km.log"
    $stderr = Join-Path $OutDir "trace_${height}km.err"
    $arguments = @{
        FilePath = $exe
        ArgumentList = '"{0}" "{1}"' -f $inputFile, $outputFile
        PassThru = $true
        WindowStyle = 'Hidden'
        RedirectStandardOutput = $stdout
        RedirectStandardError = $stderr
    }
    $process = Start-Process @arguments
    try {
        $process.PriorityClass = 'BelowNormal'
    } catch {
        if (!$process.HasExited) { throw }
    }
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) {
        Get-Content -LiteralPath $stderr
        throw "Trace validation failed at $height km with exit code $($process.ExitCode)."
    }
    Get-Content -LiteralPath $stdout -Tail 1
}

$sourceArg = $PSScriptRoot.Replace('\','/').Replace("'", "''")
$outArg = $OutDir.Replace('\','/').Replace("'", "''")
$analysis = "addpath('$sourceArg'); AnalyzeLaplaceError('$outArg','$outArg','ResultsPan_','$sourceArg');"
$log = Join-Path $OutDir 'matlab.log'
& $MatlabExe -singleCompThread -noFigureWindows -batch $analysis -wait -logfile $log
if ($LASTEXITCODE -ne 0) { throw "Trace analysis failed. See $log." }
Write-Output $OutDir

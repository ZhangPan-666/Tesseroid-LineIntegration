param(
    [string]$CompilerBin = 'C:\Program Files (x86)\Intel\oneAPI\compiler\latest\bin',
    [string]$VcVars = 'C:\Program Files\Microsoft Visual Studio\18\Community\VC\Auxiliary\Build\vcvars64.bat',
    [string]$Matlab = 'matlab.exe',
    [string]$AnalyticalFolder,
    [switch]$Smoke
)

$ErrorActionPreference = 'Stop'
$stage = Join-Path ([IO.Path]::GetTempPath()) ('TLI-Polar-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $stage | Out-Null
$compiler = Join-Path $CompilerBin 'icx-cl.exe'
$exe = Join-Path $stage 'polar_cpp_validation.exe'
$object = Join-Path $stage 'polar_cpp_validation.obj'
$csv = Join-Path $stage 'polar_cpp_results.csv'
$previousPath = $env:PATH
$previousStage = $env:TLI_POLAR_STAGE
$previousAnalytical = $env:TLI_POLAR_ANALYTICAL
Push-Location -LiteralPath $PSScriptRoot
try {
    $flags = '/nologo /std:c++17 /O2 /fp:precise /arch:AVX2 /Qopenmp /EHsc'
    $command = 'call "{0}" >nul && "{1}" {2} /I"..\..\C++Codes" polar_cpp_validation.cpp /Fe"{3}" /Fo"{4}"' -f $VcVars, $compiler, $flags, $exe, $object
    & cmd.exe /d /s /c $command
    if ($LASTEXITCODE -ne 0) { throw "Compiler exit code $LASTEXITCODE" }

    $env:PATH = "$CompilerBin;$previousPath"
    $arguments = @($csv)
    if ($Smoke) { $arguments += '--smoke' }
    $started = [datetimeoffset]::Now.ToString('o')
    $driverLog = & $exe @arguments
    if ($LASTEXITCODE -ne 0) { throw "Polar validation exit code $LASTEXITCODE" }
    $driverLog
    if ($Smoke) { return }

    Write-Output "Polar validation staging: $stage"
    $env:TLI_POLAR_STAGE = $stage
    $env:TLI_POLAR_ANALYTICAL = $AnalyticalFolder
    $matlabLog = Join-Path $stage 'matlab.log'
    & $Matlab -wait -singleCompThread -sd $PSScriptRoot -logfile $matlabLog -batch "Test3_PolarValidation(getenv('TLI_POLAR_STAGE'), getenv('TLI_POLAR_ANALYTICAL'));"
    $matlabExit = $LASTEXITCODE
    if ($matlabExit -ne 0) {
        if (Test-Path -LiteralPath $matlabLog) { Get-Content -LiteralPath $matlabLog }
        throw "MATLAB exit code $matlabExit"
    }

    $testPrefix = 'Works_Zhangetal2026/Test3_PolarValidation'
    $sources = [ordered]@{}
    Get-ChildItem -LiteralPath '../../C++Codes' -Filter '*.h' | Sort-Object Name | ForEach-Object {
        $sources["C++Codes/$($_.Name)"] = (Get-FileHash -LiteralPath $_.FullName).Hash.ToLowerInvariant()
    }
    foreach ($file in 'polar_cpp_validation.cpp', 'Test3_PolarValidation.m', 'RunPolarValidation.ps1') {
        $sources["$testPrefix/$file"] = (Get-FileHash -LiteralPath $file).Hash.ToLowerInvariant()
    }
    $outputs = @('results/polar_cpp_results.csv', 'results/polar_summary.csv', 'results/polar_validation.mat')
    $outputs += @(foreach ($geometry in 'Normal', 'Small', 'Thin', 'ZonalBand') {
        foreach ($plot in 'AbsoluteError', 'RelativeError', 'Values') { "Test3_${geometry}_$plot.png" }
    })
    $published = [ordered]@{}
    foreach ($file in $outputs) {
        $stagedFile = Join-Path $stage (Split-Path -Leaf $file)
        $published["$testPrefix/$file"] = (Get-FileHash -LiteralPath $stagedFile).Hash.ToLowerInvariant()
    }
    $details = Get-Content -Raw -LiteralPath (Join-Path $stage 'reference.json') | ConvertFrom-Json
    $reference = [ordered]@{
        decimal_digits = $details.decimal_digits
        reused_heights_per_case = $details.reused_heights_per_case
        evaluated_heights_per_case = $details.evaluated_heights_per_case
    }
    $reference.mode = if ($details.evaluated_heights_per_case -eq 0) { 'reused' }
                      elseif ($details.reused_heights_per_case -eq 0) { 'regenerated' }
                      else { 'extended' }
    if ($details.reused_heights_per_case -gt 0) {
        $reference.input_mat_sha256 = (Get-FileHash -LiteralPath 'results/polar_validation.mat').Hash.ToLowerInvariant()
    }
    if ($details.function_file) {
        $reference.function_sha256 = (Get-FileHash -LiteralPath $details.function_file).Hash.ToLowerInvariant()
    }
    $metrics = ConvertFrom-StringData -StringData ($driverLog -replace ' ', "`n")
    $metadata = [ordered]@{
        started = $started
        compiler = (& $compiler --version | Select-Object -First 1)
        compiler_flags = $flags
        native_seconds = [double]$metrics.elapsed_seconds
        points = [int]$metrics.points
        threads = [int]$metrics.threads
        unconverged_comparisons = [int]$metrics.unconverged_comparisons
        reference = $reference
        source_sha256 = $sources
        output_sha256 = $published
    }
    $metadata | ConvertTo-Json -Depth 4 | Set-Content -LiteralPath (Join-Path $stage 'polar_run.json') -Encoding utf8
    foreach ($file in ($outputs + 'results/polar_run.json')) {
        Copy-Item -LiteralPath (Join-Path $stage (Split-Path -Leaf $file)) -Destination (Join-Path $PSScriptRoot $file)
    }
} finally {
    $env:PATH = $previousPath
    $env:TLI_POLAR_STAGE = $previousStage
    $env:TLI_POLAR_ANALYTICAL = $previousAnalytical
    Pop-Location
    Get-ChildItem -LiteralPath $stage -File | ForEach-Object { Remove-Item -LiteralPath $_.FullName }
    Remove-Item -LiteralPath $stage
}

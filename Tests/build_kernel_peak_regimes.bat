@echo off
call "C:\Program Files\Microsoft Visual Studio\18\Community\Common7\Tools\VsDevCmd.bat" -arch=x64 -host_arch=x64
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++17 /O2 /EHsc kernel_peak_regimes.cpp /Fe:kernel_peak_regimes.exe
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++17 /O2 /EHsc peak_location_study.cpp /Fe:peak_location_study.exe
if errorlevel 1 exit /b %errorlevel%
cl /nologo /std:c++17 /O2 /EHsc radial_peak_profiles.cpp /Fe:radial_peak_profiles.exe
exit /b %errorlevel%

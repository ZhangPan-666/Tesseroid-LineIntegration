@echo off
setlocal
call "C:\Program Files\Microsoft Visual Studio\18\Community\Common7\Tools\VsDevCmd.bat" -arch=x64 -host_arch=x64
if errorlevel 1 exit /b %errorlevel%
call :build_and_run smoke_tli
if errorlevel 1 exit /b %errorlevel%
call :build_and_run smoke_mmsi /DTLI_SMOKE_MMSI
exit /b %errorlevel%

:build_and_run
cl /nologo /std:c++17 /O2 /EHsc %~2 smoke_test.cpp /Fo:%~1.obj /Fe:%~1.exe
if errorlevel 1 exit /b %errorlevel%
%~1.exe
set TEST_STATUS=%errorlevel%
del /q %~1.exe %~1.obj 2>nul
exit /b %TEST_STATUS%

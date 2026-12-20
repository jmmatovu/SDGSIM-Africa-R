@echo off
rem Double-click to start SDGSIM Studio (R / Shiny). Optional: start_app.bat [port] [--no-browser]
setlocal
cd /d "%~dp0"
for %%I in ("%~dp0.") do set "FOLDER=%%~nxI"
title SDGSIM Studio - %FOLDER%
echo ============================================================
echo  SDGSIM Studio - %FOLDER%   (R / Shiny)
echo  The first start may install R packages (internet needed).
echo  The app then opens in your browser. Keep this window open
echo  while you use the app; close it to stop the app.
echo ============================================================

rem --- find Rscript: PATH, else the newest R under C:\Program Files\R or C:\R,
rem --- else the version registered in Windows (several R versions can coexist)
set "RSCRIPT="
set "BEST="
for /f "delims=" %%p in ('where Rscript 2^>nul') do if not defined RSCRIPT set "RSCRIPT=%%p"
if not defined RSCRIPT for /d %%d in ("%ProgramFiles%\R\R-*" "C:\R\R-*") do (
  if exist "%%d\bin\Rscript.exe" call :newer "%%~nxd" "%%d\bin\Rscript.exe"
)
if not defined RSCRIPT for %%k in (HKLM HKCU) do if not defined RSCRIPT (
  for /f "tokens=2,*" %%a in ('reg query "%%k\SOFTWARE\R-core\R" /v InstallPath 2^>nul ^| find "InstallPath"') do (
    if exist "%%b\bin\Rscript.exe" set "RSCRIPT=%%b\bin\Rscript.exe"
  )
)
if not defined RSCRIPT goto nor
echo Using R: %RSCRIPT%

set "PORT=%~1"
if "%PORT%"=="" set "PORT=8070"
"%RSCRIPT%" start_app.R %PORT% %2
if errorlevel 1 goto apperror
echo.
echo The app has stopped.
pause
exit /b 0

:apperror
echo.
echo ERROR: the app stopped with an error - see the messages above.
echo If a package is missing, run:  "%RSCRIPT%" install_packages.R
echo If port %PORT% is in use, start with another port:  start_app.bat 8071
pause
exit /b 1

:newer
rem keep the candidate if its folder name (R-x.y.z) sorts after the best so far
if not defined BEST goto take
if "%~1" GTR "%BEST%" goto take
exit /b 0
:take
set "BEST=%~1"
set "RSCRIPT=%~2"
exit /b 0

:nor
echo.
echo ERROR: R was not found on this computer.
echo Install R 4.4 or newer from https://cloud.r-project.org/bin/windows/base/
echo then start this file again.
pause
exit /b 1

@echo off
setlocal
cd /d "%~dp0"
if not exist hanoi_benchmark.exe (
  echo ERROR: compile first using compile_windows.bat
  exit /b 1
)
if not exist results mkdir results
if /i "%~1"=="smoke" goto smoke
if /i "%~1"=="pilot" goto pilot
if /i "%~1"=="main" goto main
if /i "%~1"=="pack" goto pack
if /i "%~1"=="analyze" goto analyze
echo Usage: run_projection_windows.bat smoke^|pilot^|main^|analyze^|pack
exit /b 1
:smoke
call machine_info_windows.bat
hanoi_benchmark.exe --mode smoke --horizon independent --variants trio --projection-max 3 --time 30 --lp-time 30 --seeds 1 --out results\projection_smoke.csv
if errorlevel 1 exit /b %errorlevel%
python analyze_projection_results.py results\projection_smoke.csv
exit /b %errorlevel%
:pilot
hanoi_benchmark.exe --mode pilot --horizon independent --variants trio --projection-max 3 --time 120 --lp-time 30 --seeds 1 --out results\projection_pilot.csv
if errorlevel 1 exit /b %errorlevel%
python analyze_projection_results.py results\projection_pilot.csv
exit /b %errorlevel%
:main
hanoi_benchmark.exe --mode study --horizon independent --variants trio --projection-max 3 --time 120 --lp-time 30 --seeds 1,2,3 --out results\projection_main.csv
if errorlevel 1 exit /b %errorlevel%
python analyze_projection_results.py results\projection_main.csv
exit /b %errorlevel%
:analyze
if exist results\projection_main.csv (
  python analyze_projection_results.py results\projection_main.csv
) else (
  python analyze_projection_results.py results\projection_pilot.csv
)
exit /b %errorlevel%
:pack
powershell -NoProfile -Command "$files=@(Get-ChildItem -Path 'results' -Filter '*.csv' -ErrorAction SilentlyContinue); if(Test-Path 'results\machine_info.txt'){$files+=Get-Item 'results\machine_info.txt'}; if($files.Count -eq 0){throw 'No output files found'}; Compress-Archive -LiteralPath $files.FullName -DestinationPath 'results\hanoi_projection_outputs.zip' -Force"
if errorlevel 1 exit /b 1
echo Results are in results\hanoi_projection_outputs.zip
exit /b 0
@echo off
setlocal
if not exist results mkdir results
(
echo HANOI PROJECTION BENCHMARK - SYSTEM INFORMATION
echo DATE AND TIME: %date% %time%
echo GUROBI_HOME=%GUROBI_HOME%
echo PROCESSOR_IDENTIFIER=%PROCESSOR_IDENTIFIER%
echo NUMBER_OF_PROCESSORS=%NUMBER_OF_PROCESSORS%
echo.
where cl
cl /Bv
where gurobi_cl
gurobi_cl --version
) > results\machine_info.txt 2>&1
powershell -NoProfile -Command "Get-CimInstance Win32_OperatingSystem | Select-Object Caption,Version,TotalVisibleMemorySize | Format-List | Out-File -Append -Encoding utf8 'results\machine_info.txt'; Get-CimInstance Win32_Processor | Select-Object Name,NumberOfCores,NumberOfLogicalProcessors | Format-List | Out-File -Append -Encoding utf8 'results\machine_info.txt'"
echo Hardware information saved in results\machine_info.txt
exit /b 0
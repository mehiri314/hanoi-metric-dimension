@echo off
setlocal
REM Open from the x64 Native Tools Command Prompt for Visual Studio.
if not defined GUROBI_HOME set "GUROBI_HOME=C:\gurobi1303\win64"
if not exist "%GUROBI_HOME%\include\gurobi_c.h" (
  echo gurobi_c.h not found: check GUROBI_HOME
  exit /b 1
)
cl /nologo /std:c++17 /O2 /EHsc /DNDEBUG /MD hanoi_benchmark.cpp /I"%GUROBI_HOME%\include" /link /LIBPATH:"%GUROBI_HOME%\lib" gurobi130.lib /OUT:hanoi_benchmark.exe
if errorlevel 1 exit /b 1
echo Compilation successful.
@echo off
rem Configure and build with Intel oneAPI. Extra arguments go to the CMake configure step.
rem GSL_ROOT_DIR must point at a GSL install built for MSVC (include\gsl, lib\gsl.lib).
setlocal
rem setvars.bat calls scripts in the current directory; some shells disable that.
set "NoDefaultCurrentDirectoryInExePath="
if "%ONEAPI_ROOT%"=="" set "ONEAPI_ROOT=C:\Program Files (x86)\Intel\oneAPI"
call "%ONEAPI_ROOT%\setvars.bat" intel64 || exit /b 1
cd /d "%~dp0"
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_C_COMPILER=icx -DCMAKE_CXX_COMPILER=icx -DCMAKE_Fortran_COMPILER=ifx %* || exit /b 1
cmake --build build -- -k 0

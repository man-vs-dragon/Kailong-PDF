@echo off
setlocal DisableDelayedExpansion
set "PYTHONHOME="
set "PYTHONPATH=%~dp0src"
set "PYTHONUTF8=1"
set "OPENBLAS_NUM_THREADS=1"
set "MKL_NUM_THREADS=1"
set "OMP_NUM_THREADS=1"
if not defined KAILONG_GSAS if exist "%~dp0..\App\GSAS-II\" set "KAILONG_GSAS=%~dp0..\App"
if not defined KAILONG_GSAS if defined CONDA_PREFIX if exist "%CONDA_PREFIX%\GSAS-II\" set "KAILONG_GSAS=%CONDA_PREFIX%"
if not defined KAILONG_GSAS for %%D in (C D E F) do if not defined KAILONG_GSAS if exist "%%D:\GSAS-II\App\GSAS-II\" set "KAILONG_GSAS=%%D:\GSAS-II\App"
if not exist "%KAILONG_GSAS%\python.exe" (
    echo Set KAILONG_GSAS to the GSAS-II App folder containing python.exe.
    echo See README.md for supported environments.
    if "%~1"=="" pause
    exit /b 2
)
set "PATH=%KAILONG_GSAS%\Library\bin;%KAILONG_GSAS%;%KAILONG_GSAS%\DLLs;%KAILONG_GSAS%\Scripts;%PATH%"
for %%G in (fit manual joint box --version --doctor --help -h) do if "%~1"=="%%G" goto cli
if /i "%~1"=="--test" goto checks
if /i "%~1"=="--ui-test" goto checks
if /i "%~1"=="--verify" goto checks
"%KAILONG_GSAS%\python.exe" -B -X utf8 "%~dp0src\kailong.py" %*
set "ERR=%ERRORLEVEL%"
if not "%ERR%"=="0" if "%~1"=="" pause
exit /b %ERR%
:cli
"%KAILONG_GSAS%\python.exe" -B -X utf8 "%~dp0src\kailong_cli.py" %*
exit /b %ERRORLEVEL%
:checks
pushd "%~dp0" || exit /b 1
if /i "%~1"=="--test" (
    "%KAILONG_GSAS%\python.exe" -B -X utf8 -m unittest discover -s tests -v
) else if /i "%~1"=="--verify" (
    "%KAILONG_GSAS%\python.exe" -B -X utf8 src\verify_demo.py
) else (
    for %%T in (ui_smoke manual_ui_check joint_ui_check pairs40_ui_check ase40_ui_check box40_ui_check) do (
        "%KAILONG_GSAS%\python.exe" -B -X utf8 "tests\ui\%%T.py" || (popd & exit /b 1)
    )
)
set "ERR=%ERRORLEVEL%"
popd
exit /b %ERR%

@echo off
setlocal
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 (
    echo Failed to initialize MSVC x64 environment.
    exit /b 1
)
set "out=build"
set "width="
if /I "%~1"=="wide" (
    set "out=build\wide"
    set "width=/DHPCSF_MAX_LIMBS=256"
) else if not "%~1"=="" (
    echo Usage: build.bat [wide]
    exit /b 2
)
if not exist "%out%" mkdir "%out%"
cl /nologo /O2 /Oi /Ot /GL /arch:AVX2 /W4 /D_CRT_SECURE_NO_WARNINGS %width% ^
   /Fe:%out%\hpcsf.exe /Fo:%out%\ ^
   src\main.c src\bigint.c src\modmath.c src\trial_rho.c src\ecm.c src\ecm_gpu.c src\linalg.c src\siqs.c src\gnfs_poly.c src\gnfs_fb.c src\gnfs_sieve.c src\gnfs_sqrt.c src\gnfs.c ^
   /link /LTCG
if errorlevel 1 exit /b 1
echo Build succeeded: %out%\hpcsf.exe

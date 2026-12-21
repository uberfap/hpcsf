@echo off
setlocal
call "C:\Program Files\Microsoft Visual Studio\2022\Community\VC\Auxiliary\Build\vcvars64.bat" >nul
if errorlevel 1 (
    echo Failed to initialize MSVC x64 environment.
    exit /b 1
)
if not exist build mkdir build
cl /nologo /O2 /Oi /Ot /GL /arch:AVX2 /W4 /D_CRT_SECURE_NO_WARNINGS ^
   /Fe:build\hpcsf.exe /Fo:build\ ^
   src\main.c src\bigint.c src\modmath.c src\trial_rho.c src\ecm.c src\ecm_gpu.c src\linalg.c src\siqs.c src\gnfs_poly.c src\gnfs_fb.c src\gnfs_sieve.c src\gnfs_sqrt.c src\gnfs.c ^
   /link /LTCG
if errorlevel 1 exit /b 1
echo Build succeeded: build\hpcsf.exe

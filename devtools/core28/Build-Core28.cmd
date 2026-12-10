@echo off
setlocal
if "%~3"=="" (
    echo Usage: Build-Core28.cmd SOURCE_DIR BUILD_DIR CUDA_ROOT_OR_CPU [baseline^|ob3^|avx2^|avx512-256^|avx512-512] 1>&2
    exit /b 2
)
set "SOURCE_DIR=%~f1"
set "BUILD_DIR=%~f2"
set "CUDA_ROOT=%~f3"
set "VSROOT=C:\Program Files\Microsoft Visual Studio\18\Professional"
set "CMAKE_ROOT=%VSROOT%\Common7\IDE\CommonExtensions\Microsoft\CMake"
set "CMAKE=%CMAKE_ROOT%\CMake\bin\cmake.exe"
set "NINJA=%CMAKE_ROOT%\Ninja\ninja.exe"
set "HOST_FLAGS=/O2 /Ob2 /MD /DNDEBUG /fp:precise"
if /i "%~4"=="" goto :profile_ready
if /i "%~4"=="baseline" goto :profile_ready
if /i "%~4"=="ob3" (
    set "HOST_FLAGS=/O2 /Ob3 /MD /DNDEBUG /fp:precise"
    goto :profile_ready
)
if /i "%~4"=="avx2" (
    set "HOST_FLAGS=%HOST_FLAGS% /arch:AVX2"
    goto :profile_ready
)
if /i "%~4"=="avx512-256" (
    set "HOST_FLAGS=%HOST_FLAGS% /arch:AVX512 /vlen=256"
    goto :profile_ready
)
if /i "%~4"=="avx512-512" (
    set "HOST_FLAGS=%HOST_FLAGS% /arch:AVX512 /vlen=512"
    goto :profile_ready
)
echo Unrecognized compiler profile: %~4 1>&2
exit /b 2

:profile_ready
call "%VSROOT%\Common7\Tools\VsDevCmd.bat" -no_logo -arch=x64 -host_arch=x64 -vcvars_ver=14.52.37025 -winsdk=10.0.26100.0
if errorlevel 1 exit /b %errorlevel%
set "CUDA_BUILD=ON"
if /i "%~3"=="CPU" (
    set "CUDA_BUILD=OFF"
    set "CUDA_ROOT="
) else (
    if not exist "%CUDA_ROOT%\bin\nvcc.exe" exit /b 2
    set "PATH=%CUDA_ROOT%\bin;%CUDA_ROOT%\bin\x64;%PATH%"
)
where cl
if errorlevel 1 exit /b %errorlevel%
where link
if errorlevel 1 exit /b %errorlevel%
"%CMAKE%" -S "%SOURCE_DIR%" -B "%BUILD_DIR%" -G Ninja -DCMAKE_MAKE_PROGRAM="%NINJA%" ^
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_TRY_COMPILE_CONFIGURATION=Release -DCMAKE_EXPORT_COMPILE_COMMANDS=ON ^
    "-DCMAKE_CXX_FLAGS_RELEASE=%HOST_FLAGS%" "-DCMAKE_C_FLAGS_RELEASE=%HOST_FLAGS%" ^
    -DOPENMM_BUILD_CUDA_LIB=%CUDA_BUILD% "-DCUDAToolkit_ROOT=%CUDA_ROOT%" ^
    -DOPENMM_BUILD_OPENCL_LIB=OFF -DOPENMM_BUILD_HIP_LIB=OFF -DOPENMM_BUILD_CPU_LIB=OFF ^
    -DOPENMM_BUILD_PYTHON_WRAPPERS=OFF -DOPENMM_BUILD_C_AND_FORTRAN_WRAPPERS=OFF ^
    -DOPENMM_BUILD_EXAMPLES=OFF -DBUILD_TESTING=ON
if errorlevel 1 exit /b %errorlevel%
"%CMAKE%" --build "%BUILD_DIR%" --parallel 8
exit /b %errorlevel%

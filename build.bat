@echo off

echo.
echo  qPCR Analyzer Build Script
echo  ==========================
echo.

set PYTHON=E:\forge\python.exe

echo  [1/3] Checking Python...
%PYTHON% --version
if errorlevel 1 (
    echo  ERROR: Cannot find %PYTHON%
    echo  Please edit build.bat and set the correct path
    pause
    exit /b 1
)

echo  [2/3] Installing dependencies...
%PYTHON% -m pip install PyQt6 matplotlib scipy numpy pyinstaller -i https://mirrors.aliyun.com/pypi/simple/

echo  [3/3] Building (this takes 5-15 minutes)...
echo.

if exist dist rmdir /s /q dist
if exist build rmdir /s /q build

%PYTHON% -m PyInstaller qPCR_Analyzer.spec --clean --noconfirm

echo.
if exist dist\qPCR_Analyzer.exe (
    echo  ========================================
    echo   SUCCESS!
    echo   Output: dist\qPCR_Analyzer.exe
    echo   Double-click to run. No other files needed.
    echo  ========================================
) else (
    echo  ========================================
    echo   BUILD FAILED
    echo   Check the error messages above.
    echo  ========================================
)

echo.
pause

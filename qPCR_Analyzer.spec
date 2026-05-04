# -*- mode: python ; coding: utf-8 -*-
# qPCR_Analyzer.spec - Single-file EXE build config
# Usage: E:\forge\python.exe -m PyInstaller qPCR_Analyzer.spec --clean

import os
import glob

# ============================================================
#  Set this to your conda/forge environment root directory
# ============================================================
CONDA_ENV = r"E:\forge"

# ============================================================
#  Auto-collect all required DLLs
# ============================================================
binaries = []

# 1) All DLLs from conda Library\bin (LAPACK, BLAS, Fortran runtime, etc.)
conda_bin = os.path.join(CONDA_ENV, "Library", "bin")
for dll in glob.glob(os.path.join(conda_bin, "*.dll")):
    binaries.append((dll, "."))

# 2) Python DLL itself
for dll in glob.glob(os.path.join(CONDA_ENV, "python3*.dll")):
    binaries.append((dll, "."))

# 3) scipy bundled .libs directory (openblas, etc.)
scipy_libs = os.path.join(CONDA_ENV, "Lib", "site-packages", "scipy", ".libs")
if os.path.isdir(scipy_libs):
    for dll in glob.glob(os.path.join(scipy_libs, "*.dll")):
        binaries.append((dll, "scipy/.libs"))

print(f"[spec] Collected {len(binaries)} DLLs for bundling")

# ============================================================
#  Hidden imports - modules PyInstaller cannot auto-detect
# ============================================================
hidden = [
    # scipy compiled modules
    "scipy._lib.messagestream",
    "scipy._lib._ccallback_c",
    "scipy.special._ufuncs",
    "scipy.special._cdflib",
    "scipy.special._ellip_harm_2",
    "scipy.sparse.csgraph._validation",
    "scipy.sparse.linalg.dsolve.linsolve",
    "scipy.sparse.linalg.eigen.arpack",
    "scipy.sparse.linalg.eigen.arpack.arpack",
    "scipy.sparse.linalg.eigen.arpack._arpack",
    "scipy.sparse.linalg.isolve.iterative",
    "scipy.sparse.linalg.isolve._iterative",
    "scipy.interpolate.interpnd",
    "scipy.io.matlab.streams",
    "scipy.io.matlab.mio5_utils",
    "scipy.ndimage._nd_image",
    "scipy.spatial.qhull",
    "scipy.spatial.ckdtree",
    "scipy.optimize._minpack",
    "scipy.optimize._zeros",
    "scipy.stats._stats",
    # numpy
    "numpy.core._methods",
    "numpy.lib.format",
    "numpy.random._common",
    "numpy.random._bounded_integers",
    "numpy.random.mtrand",
    # matplotlib
    "matplotlib.backends.backend_qtagg",
    "matplotlib.backends.backend_agg",
    "matplotlib.ft2font",
    "matplotlib._path",
    "matplotlib._image",
    # PyQt6
    "PyQt6.sip",
    "PyQt6.QtWidgets",
    "PyQt6.QtGui",
    "PyQt6.QtCore",
    "PyQt6.QtSvg",
]

# ============================================================
#  Build
# ============================================================
a = Analysis(
    ["qpcr_analyzer.py"],
    pathex=[
        os.path.join(CONDA_ENV, "Library", "bin"),
        os.path.join(CONDA_ENV, "Library", "lib"),
    ],
    binaries=binaries,
    datas=[],
    hiddenimports=hidden,
    hookspath=[],
    hooksconfig={},
    runtime_hooks=[],
    excludes=[
        "tkinter",
        "setuptools", "pip", "pkg_resources",
    ],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    a.binaries,
    a.datas,
    [],
    name="qPCR_Analyzer",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=False,
    runtime_tmpdir=None,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    icon="qpcr-icon.ico",
)

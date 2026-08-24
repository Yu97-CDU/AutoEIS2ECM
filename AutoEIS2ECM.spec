# -*- mode: python ; coding: utf-8 -*-
# AutoEIS2ECM v1.3
# Copyright (c) 2026 Jiang Yu
# Author and maintainer: Jiang Yu <jiangyu@cdu.edu.cn>
# Attribution updated: 2026-08-24

from pathlib import Path
import sys

from PyInstaller.utils.hooks import collect_submodules


block_cipher = None
project_root = Path(SPECPATH).resolve()
env_root = Path(sys.prefix)


def existing(paths):
    """Return PyInstaller tuples only for files that exist in this environment."""
    out = []
    for src, dest in paths:
        src = Path(src)
        if src.exists():
            out.append((str(src), dest))
    return out


runtime_binaries = existing([
    (env_root / "Library" / "bin" / "libblas.dll", "."),
    (env_root / "Library" / "bin" / "libcblas.dll", "."),
    (env_root / "Library" / "bin" / "liblapack.dll", "."),
    (env_root / "Library" / "bin" / "mkl_rt.2.dll", "."),
    (env_root / "Library" / "mingw-w64" / "bin" / "libgfortran-3.dll", "."),
    (env_root / "Library" / "mingw-w64" / "bin" / "libgcc_s_seh-1.dll", "."),
    (env_root / "Library" / "mingw-w64" / "bin" / "libquadmath-0.dll", "."),
    (env_root / "Library" / "mingw-w64" / "bin" / "libwinpthread-1.dll", "."),
])

hidden_imports = (
    collect_submodules("pyDRTtools")
    + collect_submodules("pyimpspec")
    + [
        "impedance.validation",
        "impedance.models.circuits.elements",
        "cvxopt.base",
        "cvxopt.blas",
        "cvxopt.lapack",
        "cvxopt.solvers",
        "sklearn._cyutility",
        "sklearn.externals.array_api_compat.numpy",
        "sklearn.externals.array_api_compat.numpy.fft",
        "sklearn.externals.array_api_compat.numpy.linalg",
    ]
)

excludes = [
    "PyQt6",
    "PySide6",
    "PySide2",
    "tkinter",
    "jax",
    "jaxlib",
    "IPython",
    "ipykernel",
    "jupyter_client",
    "jupyter_core",
    "notebook",
    "pytest",
    "scipy.tests",
    "sklearn.tests",
]

a = Analysis(
    [str(project_root / "extend_GUI_hybrid.py")],
    pathex=[str(project_root)],
    binaries=runtime_binaries,
    datas=[(str(project_root / "pyDRTtools"), "pyDRTtools")],
    hiddenimports=hidden_imports,
    hookspath=[str(project_root)],
    hooksconfig={"matplotlib": {"backends": ["Qt5Agg"]}},
    runtime_hooks=[],
    excludes=excludes,
    noarchive=False,
    optimize=0,
)

pyz = PYZ(a.pure, a.zipped_data, cipher=block_cipher)

exe = EXE(
    pyz,
    a.scripts,
    [],
    exclude_binaries=True,
    name="AutoEIS2ECM",
    debug=False,
    bootloader_ignore_signals=False,
    strip=False,
    upx=True,
    console=False,
    disable_windowed_traceback=False,
    argv_emulation=False,
    target_arch=None,
    codesign_identity=None,
    entitlements_file=None,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    strip=False,
    upx=True,
    upx_exclude=[],
    name="AutoEIS2ECM",
)

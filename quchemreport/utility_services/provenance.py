"""Provenance of a report: which program, libraries, threads and input files made it.

Why (06/12/2026, audit point B1, the maintainer's decisions): the results depend on the versions of
QuChemReport, cclib, QMCkl and the other libraries and on the number of threads (measured by the
snapshot tests since 28/11/2026, tests/snapshot.py), yet a report did not say which ones made it.
The collection was written for the snapshot tests (tests/snapshot_run.py, env.json) and moved here
unchanged, so that the report, quchemreport.log and the tests use one definition.

cclib is identified by a hash of its source files, not only by its version: the laboratory installs a
patched cclib whose version number does not change (on 06/12/2026 it printed 1.8.1.post944+53594d0e,
the base commit, with 9 changes installed on top of it). The QMCkl and TREXIO C libraries are built by
hand (no version in the Python module): identified by the hash of the files the qmckl extension loads.
"""
import hashlib
import importlib
import importlib.metadata
import os
import platform
import subprocess

import numpy as np

# Modules whose version is recorded, in this order
MODULES = ("numpy", "scipy", "qmckl", "vtk", "mayavi", "rdkit", "matplotlib", "PIL", "pylatex", "pydantic", "cclib")
THREAD_VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")


def file_sha256(path):
    """SHA-256 (hexadecimal) of the bytes of a file."""
    digest = hashlib.sha256()
    with open(path, "rb") as fd:
        for block in iter(lambda: fd.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def cclib_sources_sha256():
    """SHA-256 of the names and contents of the .py files of the cclib that is imported."""
    import cclib
    digest = hashlib.sha256()
    base = os.path.dirname(cclib.__file__)
    for d, _, files in sorted(os.walk(base)):
        for f in sorted(files):
            if f.endswith(".py"):
                digest.update(os.path.relpath(os.path.join(d, f), base).encode())
                with open(os.path.join(d, f), "rb") as fd:
                    digest.update(fd.read())
    return digest.hexdigest()


def environment():
    """Versions the results depend on (the keys of the snapshots' env.json).

    Returns
    -------
    dict
        python, the version of each of MODULES ("not importable (...)" when missing),
        cclib_sources_sha256, libqmckl_sha256 and libtrexio_sha256 (or qmckl_libraries
        "not identified (...)"), blas (NumPy build), and the thread variables.
    """
    env = {"python": platform.python_version()}
    for name in MODULES:
        try:
            mod = importlib.import_module(name)
            version = getattr(mod, "__version__", getattr(mod, "VERSION", None))
            env[name] = str(version or importlib.metadata.version(name))
        # an optional module missing is part of the environment
        except (ImportError, importlib.metadata.PackageNotFoundError) as error:
            env[name] = f"not importable ({type(error).__name__})"
    try:
        import qmckl
        folder = os.path.dirname(qmckl.__file__)
        so = [os.path.join(folder, f) for f in os.listdir(folder) if f.startswith("_qmckl") and f.endswith(".so")][0]
        ldd = subprocess.run(["ldd", so], capture_output=True, text=True).stdout
        for line in ldd.splitlines():
            if "libqmckl" in line or "libtrexio" in line:
                lib = os.path.realpath(line.split("=>")[1].split("(")[0].strip())
                env[os.path.basename(lib).split(".")[0] + "_sha256"] = file_sha256(lib)
    except (ImportError, OSError, IndexError, subprocess.SubprocessError) as error:
        env["qmckl_libraries"] = f"not identified ({type(error).__name__})"
    env["cclib_sources_sha256"] = cclib_sources_sha256()
    try:
        env["blas"] = [lib["name"] + " " + lib.get("version", "")
                       for lib in np.show_config(mode="dicts")["Build Dependencies"].values()
                       if isinstance(lib, dict) and "name" in lib]
    except (KeyError, TypeError, AttributeError):
        env["blas"] = "unknown"
    for var in THREAD_VARIABLES:
        env[var] = os.environ.get(var)
    return env


def quchemreport_commit():
    """Git commit of the QuChemReport that runs, with "+ uncommitted changes" when its tracked files
    differ from it; None when it is not a git checkout (or git is missing)."""
    folder = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    try:
        commit = subprocess.run(["git", "-C", folder, "rev-parse", "--short=12", "HEAD"],
                                capture_output=True, text=True, check=True).stdout.strip()
        dirty = subprocess.run(["git", "-C", folder, "status", "--porcelain", "--untracked-files=no"],
                               capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return None
    return commit + (" + uncommitted changes" if dirty else "")

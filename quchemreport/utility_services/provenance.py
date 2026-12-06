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


def renderer_version(povray_executable):
    """"VTK <version>", or "POV-Ray <version>" for the POV-Ray renderer (``povray --version``)."""
    if povray_executable is None:
        try:
            import vtk
            return f"VTK {vtk.vtkVersion.GetVTKVersion()}"
        except ImportError:
            return "VTK (not importable)"
    try:
        out = subprocess.run([povray_executable, "--version"], capture_output=True, text=True, timeout=30)
    except (OSError, subprocess.SubprocessError):
        return f"POV-Ray ({povray_executable}, version not read)"
    found = [line.strip() for line in (out.stdout + out.stderr).splitlines() if line.startswith("POV-Ray ")]
    return found[0] if found else f"POV-Ray ({povray_executable}, version not read)"


def run_provenance(log_paths, yaml_path, nproc, povray_executable):
    """Provenance of a run: what the report and quchemreport.log give.

    Parameters
    ----------
    log_paths : list of str
        Log files of the YAML file, in its order.
    yaml_path : str or None
        YAML file of the run (None when the program is called without one, as by the tests).
    nproc : int
        resources.nproc (threads of the grids and of POV-Ray).
    povray_executable : str or None
        Settings.images.povray (None: VTK pictures).

    Returns
    -------
    dict
        quchemreport (commit), date, python, modules (versions), cclib and cclib_sources_sha256,
        renderer, libraries (QMCkl / TREXIO hashes), blas, threads, logs (file, path, bytes, sha256)
        and yaml (file, sha256) or None.
    """
    import datetime
    env = environment()
    return {
        "quchemreport": quchemreport_commit() or "unknown (not a git checkout)",
        "date": datetime.datetime.now().astimezone().isoformat(timespec="seconds"),
        "python": env["python"],
        "modules": {name: env[name] for name in MODULES if name != "cclib"},
        "cclib": env["cclib"],
        "cclib_sources_sha256": env["cclib_sources_sha256"],
        "renderer": renderer_version(povray_executable),
        "libraries": {k: v for k, v in env.items() if k.startswith("lib") or k == "qmckl_libraries"},
        "blas": env["blas"],
        "threads": {"resources.nproc": nproc, **{v: env[v] for v in THREAD_VARIABLES}},
        "logs": [{"file": os.path.basename(p), "path": p, "bytes": os.path.getsize(p), "sha256": file_sha256(p)}
                 for p in log_paths],
        "yaml": (None if yaml_path is None
                 else {"file": os.path.basename(yaml_path), "sha256": file_sha256(yaml_path)}),
    }


SHORT_HASH = 12   # characters of a SHA-256 shown in the short provenance (the cclib sources)


def as_text(prov):
    """Provenance as lines of text, for quchemreport.log (everything)."""
    lines = [f"QuChemReport {prov['quchemreport']}, run {prov['date']}",
             f"Python {prov['python']}; cclib {prov['cclib']} (sources sha256 {prov['cclib_sources_sha256']}); "
             + "; ".join(f"{k} {v}" for k, v in prov["modules"].items()),
             f"renderer: {prov['renderer']}; BLAS: {prov['blas']}",
             "libraries: " + "; ".join(f"{k} {v}" for k, v in prov["libraries"].items()),
             "threads: " + "; ".join(f"{k} {v}" for k, v in prov["threads"].items())]
    if prov["yaml"]:
        lines.append(f"YAML file {prov['yaml']['file']}: sha256 {prov['yaml']['sha256']}")
    lines += [f"log {log['path']}: {log['bytes']} bytes, sha256 {log['sha256']}" for log in prov["logs"]]
    return "\n".join(lines)

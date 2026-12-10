"""Record of the picture files written by the pictures stage (utility_services.picture_manifest).

The files are recorded where they are written (scene_3d._savefig for the 3D pictures, both points of
view; spectrum_plots for the spectra and the Jablonski diagram; wavefunction.mep_colorbar), so that the
manifest says what is on disk, second views included, without each drawing function having to list
them. Only during generate_visualization (recording); a drawing function called alone, as in the tests,
records nothing. Audit point E1, commit 4/5, 10/12/2026.
"""
import os
from contextlib import contextmanager

_files = None


@contextmanager
def recording():
    """Records the pictures written inside the block; yields the list of their file names."""
    global _files
    _files = []
    try:
        yield _files
    finally:
        _files = None


def record(path: str) -> None:
    """Records the picture written at path (its file name), when recording."""
    if _files is not None and os.path.basename(path) not in _files:
        _files.append(os.path.basename(path))


def forget(path: str) -> None:
    """Removes a temporary picture from the record (the overlay of wavefunction._overlay, deleted)."""
    if _files is not None and os.path.basename(path) in _files:
        _files.remove(os.path.basename(path))

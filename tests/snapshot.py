"""Snapshot tests: full reports compared with a stored reference (tests/snapshots/<case>/).

A snapshot records what a report run produces, so that a change that must not modify the
results (a ``[refactor]``, CONTRIBUTING.md section 1.3) can be checked exactly:

- ``values.json.gz``: every number passed between the stages (LogData of each step,
  ComputedData), compared exactly: results are bit-identical from run to run and from node
  to node (gn02, gn03, cn04 with the same threads; measured on 28/11/2026,
  validation/revue_complete_20261128/references/README.md), so the tolerance is 0;
- ``report.tex``: the LaTeX source of the report, compared line by line (the PDF holds the date
  of the run and is not compared);
- ``files.json``: the sha256 of every picture rendered by VTK, of every text file (spectra) and of
  every POV-Ray scene. POV-Ray pictures are random (soft light, radiosity): only their names are
  compared, their scenes being compared exactly;
- ``env.json``: the versions the values depend on. With another environment the comparison
  means nothing: the test is skipped and says which versions differ (regenerate the snapshot
  in that environment to use it there). Keys listed in the environment variable
  ``QUCHEMREPORT_SNAPSHOT_IGNORE_ENV`` (comma-separated, e.g.
  ``libqmckl_sha256,libtrexio_sha256`` for QMCkl and TREXIO built on another machine) do not
  stop the comparison: it is made, still exactly, and a failure also gives the number of values
  that differ and the largest relative difference, to judge an installation elsewhere (audit
  point C2, 08/12/2026: without it every snapshot was skipped outside the cluster).

The reports run in a subprocess with fixed thread settings (``THREADS``), whatever the caller,
because the number of threads can change the last digits of parallel sums.

Regenerating (never in the commit that changes the code it checks, CONTRIBUTING.md section 1.3):

    tests/run_tests.sh --snapshots-regenerate            # all the cases
    tests/run_tests.sh --snapshots-regenerate o2_g09     # some cases
"""
import copy
import gzip
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile

import yaml

from tests.helpers import ROOT, report_config

SNAPSHOTS = os.path.join(ROOT, "tests", "snapshots")
THREADS = 4          # OMP / OpenBLAS / MKL threads and resources.nproc of every snapshot run

H2CO_G09 = [("gaussian/h2co/OPT.log", "opt"), ("gaussian/h2co/FREQ.log", "freq"),
            ("gaussian/h2co/TD.log", "td"), ("gaussian/h2co/TD_T.log", "td"),
            ("gaussian/h2co/OPT_ES1.log", "opt_es"), ("gaussian/h2co/OPT_ET1.log", "opt_es"),
            ("gaussian/h2co/SPplus.log", "sp"), ("gaussian/h2co/SPminus.log", "sp")]
ALL_SECTIONS = {"output.include.wavefunction.MEP_maps": True,
                "output.include.reactivity.CDFT_indices": True,
                "output.include.reactivity.fukui_functions": True,
                "output.include.optimized_excited_states.transitions": True,
                "output.include.optimized_excited_states.electron_density_difference": True,
                "output.include.excited_states.selection.mode": "relevant"}

# Each case: (solver, [(log of tests/data, type)], options), the first log being the reference
# and every opt_es log the optimization of the first excited state. Why each case exists (what
# no other report run goes through, coverage measured on 28/11/2026, tests/README.md):
CASES = {
    # open-shell (UKS) reference: alpha/beta MO diagram, <S2> column, IR-inactive molecule;
    # Gaussian S1 optimized with TDA (full TD gives a negative root, REPRISE.md 26/11/2026)
    "o2_g09": ("gaussian", [("gaussian/o2/OPT.log", "opt"), ("gaussian/o2/FREQ.log", "freq"),
                            ("gaussian/o2/TD.log", "td"), ("gaussian/o2/SPplus.log", "sp"),
                            ("gaussian/o2/SPminus.log", "sp"), ("gaussian/o2/OPT_ES1_TDA.log", "opt_es")],
               ALL_SECTIONS),
    "o2_orca": ("orca", [("orca6/o2/OPT_FREQ.out", ["opt", "freq"]), ("orca6/o2/TD.out", "td"),
                         ("orca6/o2/SPplus.out", "sp"), ("orca6/o2/SPminus.out", "sp"),
                         ("orca6/o2/OPT_ES1.out", "opt_es")],
                ALL_SECTIONS),
    # chiral molecule (CD spectrum, magnetic transition dipoles), with output options at
    # values other than the defaults: two views, spectra in nm on a given range. Pictures of
    # 600 pixels with the grid reductions of a user's report (2 and 1, config.py), where the
    # other cases have the small and fast ones of tests.helpers (300 pixels, 3 and 2). Why
    # (30/11/2026, before step 5 of the review): no other case drew a picture on the full grid
    # (reduction 1, the default of the sensitive pictures), nor at another size.
    "hcfclbr_g09": ("gaussian", [("gaussian/hcfclbr/OPT.log", "opt"), ("gaussian/hcfclbr/FREQ.log", "freq"),
                                 ("gaussian/hcfclbr/TD.log", "td"), ("gaussian/hcfclbr/TD_T.log", "td"),
                                 ("gaussian/hcfclbr/SPplus.log", "sp"), ("gaussian/hcfclbr/SPminus.log", "sp")],
                    {**ALL_SECTIONS, "output.camera_views": 2, "output.spectrum_axis": "wavelength",
                     "output.spectrum_range": [120, 300], "output.image_size": 600,
                     "output.image_grid_reduction": 2, "output.image_grid_reduction_sensitive": 1}),
    # chiral molecule with ORCA spin-orbit coupling; spectra in eV, other colours, less gloss
    "hcfclbr_orca": ("orca", [("orca6/hcfclbr/OPT_FREQ.out", ["opt", "freq"]),
                              ("orca6/hcfclbr/TD_SOC.out", "td"), ("orca6/hcfclbr/SPplus.out", "sp"),
                              ("orca6/hcfclbr/SPminus.out", "sp")],
                     {**ALL_SECTIONS, "output.spectrum_axis": "energy", "output.specular": 0.2,
                      "output.colors": {"MO": {"positive": "#1F77B4", "negative": "#FFEBDC"},
                                        "EDD": {"positive": "#2CA02C", "negative": "#FFEBDC"}}}),
    # the two other verbosities (every other report is "full")
    "h2co_si": ("gaussian", H2CO_G09, {**ALL_SECTIONS, "output.verbosity": "si"}),
    "h2co_text": ("gaussian", H2CO_G09, {**ALL_SECTIONS, "output.verbosity": "text"}),
    # a report without any grid picture, every picture option off (the coverage the text verbosity gave,
    # removed after this case was added: validation/audits_20261206/point_layout/PLAN.md, 10/12/2026); the
    # grids of the excited states are still computed for Lambda, d_CT and q_CT
    "h2co_nopictures": ("gaussian", H2CO_G09, {**ALL_SECTIONS, "output.verbosity": "si",
                                               "output.include.wavefunction.MO_analysis.MO_diagrams": False,
                                               "output.include.wavefunction.MEP_maps": False,
                                               "output.include.reactivity.fukui_functions": False,
                                               "output.include.excited_states.electron_density_difference": False,
                                               "output.include.optimized_excited_states.electron_density_difference": False}),
    # transition state: one imaginary frequency
    "hcn_ts": ("gaussian", [("gaussian/hcn_ts/OPT_FREQ.log", ["opt", "freq"])],
               {"output.include.wavefunction.MEP_maps": True}),
    # emission and phosphorescence spectra (added 29/11/2026): acetone S1 has f = 8.6e-4 at its
    # optimized geometry, whereas every other optimized S1 of tests/data has f = 0 (H2CO and O2:
    # symmetry-forbidden, the emission is then skipped); T1 optimized with ORCA spin-orbit
    # coupling gives the phosphorescence. Achiral: the CPL is requested and not drawn.
    "acetone_orca": ("orca", [("orca6/acetone_soc/OPT_FREQ.out", ["opt", "freq"]),
                              ("orca6/acetone_soc/OPT_ES1.out", "opt_es"),
                              ("orca6/acetone_soc/OPT_ET1_SOC.out", "opt_es")],
                     {**ALL_SECTIONS, "output.include.optimized_excited_states.emission_spectrum": True,
                      "output.include.optimized_excited_states.CPL_spectrum": True}),
    # CPL spectrum (added 07/12/2026, audit point E4): the only chiral molecule of tests/data
    # with an optimized S1, so the only case where the CPL is drawn ((1R,4R)-camphor, S1 n->pi*,
    # f = 1.4e-3 and R(length) = +2.1e-40 cgs at its optimized geometry, PBE0/6-31G(d)); the
    # Gaussian opt + freq job is one log with two Link1 steps.
    "camphor_g09": ("gaussian", [("gaussian/camphor/OPT.log", ["opt", "freq"]),
                                 ("gaussian/camphor/TD.log", "td"),
                                 ("gaussian/camphor/OPT_ES1.log", "opt_es")],
                    {**ALL_SECTIONS, "output.include.optimized_excited_states.emission_spectrum": True,
                     "output.include.optimized_excited_states.CPL_spectrum": True}),
    # the same with ORCA (PBE0/def2-SVP; f = 1.9e-3 and R(length) = +3.1e-40 cgs), whose
    # magnetic transition dipoles are read by another parser. R(velocity) = -3.7e-40 cgs at this
    # geometry: the two gauges disagree in sign; cclib reads the length gauge (tests/data/README.md)
    "camphor_orca": ("orca", [("orca6/camphor/OPT_FREQ.out", ["opt", "freq"]),
                              ("orca6/camphor/TD.out", "td"),
                              ("orca6/camphor/OPT_ES1.out", "opt_es")],
                     {**ALL_SECTIONS, "output.include.optimized_excited_states.emission_spectrum": True,
                      "output.include.optimized_excited_states.CPL_spectrum": True}),
    # NTO pictures (added 09/12/2026, audit point E1, before their grids and iso-values move out
    # of the pictures stage): natural_transition_orbitals is off by default and in every other
    # case, so no reference drew them (only tests/test_real_calculations.py checked that the
    # files exist). Singlets (TD.log) and triplets (TD_T.log: T<n> names), Gaussian amplitudes.
    "h2co_nto": ("gaussian", [e for e in H2CO_G09 if e[1] in ("opt", "freq", "td")],
                 {"output.include.excited_states.natural_transition_orbitals.enabled": True,
                  "output.include.excited_states.selection.mode": "relevant"}),
    # POV-Ray renderer: the scenes are compared, not the (random) pictures
    "h2co_pov": ("gaussian", [e for e in H2CO_G09 if e[1] != "opt_es"],
                 {**ALL_SECTIONS, "output.renderer": "povray"}),
}


def case_config(name):
    """YAML configuration (dict) of a case: example.yaml with small pictures (tests.helpers)."""
    solver, logs, options = CASES[name]
    entries = []
    for i, (path, kind) in enumerate(logs):
        entry = {"path": path, "type": kind}
        if i == 0:
            entry["reference"] = True
        if kind == "opt_es":
            entry["excited_state_number"] = 1
        entries.append(entry)
    cfg = report_config(entries, solver, **copy.deepcopy(options))
    cfg["output"]["molecule_designated_name"] = name
    cfg["output"]["if_exists"] = "overwrite"
    cfg["resources"]["nproc"] = THREADS
    return cfg


def run_case(name, run_dir):
    """Run the report of a case in run_dir (subprocess); returns (exit status, console output)."""
    os.makedirs(run_dir, exist_ok=True)
    cfg = case_config(name)
    path = os.path.join(run_dir, "report.yaml")
    with open(path, "w") as fd:
        yaml.safe_dump(cfg, fd, sort_keys=False)
    env = {**os.environ, "PYTHONPATH": ROOT + os.pathsep + os.environ.get("PYTHONPATH", ""),
           **{v: str(THREADS) for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")}}
    data_dir = os.path.dirname(os.path.dirname(os.path.dirname(cfg["logfiles"][0]["path"])))
    proc = subprocess.run([sys.executable, "-W", "ignore", os.path.join(ROOT, "tests", "snapshot_run.py"),
                           path, run_dir, data_dir], cwd=run_dir, env=env,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    return proc.returncode, proc.stdout


def _sha(path):
    with open(path, "rb") as fd:
        return hashlib.sha256(fd.read()).hexdigest()


def collect(name, run_dir):
    """What is compared, from a run directory: (env, values, report.tex text, files)."""
    pov = CASES[name][2].get("output.renderer") == "povray"
    out = os.path.join(run_dir, "output")
    files, tex = {}, None
    for d, _, names in os.walk(out):
        for f in names:
            rel = os.path.relpath(os.path.join(d, f), out)
            # quchemreport.log (since 06/12/2026, review step 12.3): every message with its time,
            # different at each run; left out, so that the snapshots made before it still apply
            # (tests/test_messages.py checks its content)
            if f == "quchemreport.log":
                continue
            if f.endswith(".pdf"):
                files[rel] = "pdf, not compared (date of the run)"
            elif f.endswith(".png") and pov and os.path.exists(os.path.join(run_dir, "pov_scenes", f[:-4] + ".pov")):
                files[rel] = "POV-Ray picture, not compared (random); scene compared"
            else:
                files[rel] = _sha(os.path.join(d, f))
            if f.endswith(".tex"):
                with open(os.path.join(d, f)) as fd:
                    tex = without_provenance(fd.read())
                files[rel] = hashlib.sha256(tex.encode()).hexdigest()
            # The JSON export (report_generator.export_json, 08/12/2026): compared without its
            # provenance (date, host, paths of the run), as the report source
            if f.endswith("_results.json"):
                with open(os.path.join(d, f)) as fd:
                    exported = json.load(fd)
                exported.pop("provenance", None)
                files[rel] = hashlib.sha256(json.dumps(exported, sort_keys=True).encode()).hexdigest()
    scenes = os.path.join(run_dir, "pov_scenes")
    if os.path.isdir(scenes):
        for f in os.listdir(scenes):
            files["pov_scenes/" + f] = _sha(os.path.join(scenes, f))
    with open(os.path.join(run_dir, "env.json")) as fd:
        env = json.load(fd)
    with gzip.open(os.path.join(run_dir, "values.json.gz"), "rt") as fd:
        values = drop_provenance(json.load(fd))
    return env, values, tex, dict(sorted(files.items()))


# The provenance of a run (audit point B1, 06/12/2026: commit, date, hashes of the logs written in a
# temporary folder) changes at every run: left out of the comparison like quchemreport.log, so that
# the snapshots made before it still apply; tests/test_provenance.py checks its content.
def without_provenance(tex):
    """The LaTeX text without the provenance section (report_generator.provenance markers)."""
    from quchemreport.report_generator.provenance import PROVENANCE_BEGIN, PROVENANCE_END
    start, end = tex.find(PROVENANCE_BEGIN), tex.find(PROVENANCE_END)
    if start < 0 or end < 0:
        return tex
    rest = tex[end + len(PROVENANCE_END):]
    return tex[:start] + (rest[2:] if rest.startswith("%\n") else rest)   # pylatex ends each element with "%\n"


def drop_provenance(values):
    """The values without metadata.provenance of the computed data, at any depth."""
    if isinstance(values, dict):
        return {k: drop_provenance(v) for k, v in values.items()
                if not (k == "provenance" and values.get("__class__") == "Metadata")}
    if isinstance(values, list):
        return [drop_provenance(v) for v in values]
    return values


def save_reference(name, run_dir):
    env, values, tex, files = collect(name, run_dir)
    ref = os.path.join(SNAPSHOTS, name)
    shutil.rmtree(ref, ignore_errors=True)
    os.makedirs(ref)
    with open(os.path.join(ref, "env.json"), "w") as fd:
        json.dump(env, fd, indent=1, sort_keys=True)
    with gzip.GzipFile(os.path.join(ref, "values.json.gz"), "wb", mtime=0) as fd:
        fd.write(json.dumps(values, sort_keys=True, indent=0).encode())
    with open(os.path.join(ref, "report.tex"), "w") as fd:
        fd.write(tex or "")
    with open(os.path.join(ref, "files.json"), "w") as fd:
        json.dump(files, fd, indent=1)


def load_reference(name):
    ref = os.path.join(SNAPSHOTS, name)
    with open(os.path.join(ref, "env.json")) as fd:
        env = json.load(fd)
    with gzip.open(os.path.join(ref, "values.json.gz"), "rt") as fd:
        values = json.load(fd)
    with open(os.path.join(ref, "report.tex")) as fd:
        tex = fd.read()
    with open(os.path.join(ref, "files.json")) as fd:
        files = json.load(fd)
    return env, values, tex, files


def differences(a, b, path="", out=None, limit=20):
    """First differences between two JSON values (exact comparison), as 'path: a / b'."""
    out = [] if out is None else out
    if len(out) >= limit:
        return out
    if type(a) is not type(b) and not (isinstance(a, (int, float)) and isinstance(b, (int, float))
                                       and not isinstance(a, bool) and not isinstance(b, bool)):
        out.append(f"{path}: {str(a)[:80]} / {str(b)[:80]}")
    elif isinstance(a, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append(f"{path}.{k}: {'present' if k in a else 'absent'} / {'present' if k in b else 'absent'}")
            else:
                differences(a[k], b[k], f"{path}.{k}", out, limit)
    elif isinstance(a, list):
        if len(a) != len(b):
            out.append(f"{path}: length {len(a)} / {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                differences(x, y, f"{path}[{i}]", out, limit)
    elif a != b:
        out.append(f"{path}: {str(a)[:80]} / {str(b)[:80]}")
    return out


IGNORE_ENV_VARIABLE = "QUCHEMREPORT_SNAPSHOT_IGNORE_ENV"


def environment_differences(ref_env, env, ignored=()):
    """Differences of env.json as 'key: reference ..., here ...', the keys of ignored left out."""
    return [f"{k}: reference {ref_env.get(k)!r}, here {env.get(k)!r}"
            for k in sorted(set(ref_env) | set(env)) if ref_env.get(k) != env.get(k) and k not in ignored]


def ignored_environment_keys():
    """Keys of env.json named in QUCHEMREPORT_SNAPSHOT_IGNORE_ENV (empty by default)."""
    return {k.strip() for k in os.environ.get(IGNORE_ENV_VARIABLE, "").split(",") if k.strip()}


def numeric_summary(a, b):
    """(number of numbers that differ, largest relative difference) between two JSON values of the
    same structure; the relative difference is |a - b| / max(|a|, |b|)."""
    count, largest = 0, 0.0
    if isinstance(a, dict) and isinstance(b, dict):
        for k in set(a) & set(b):
            c, m = numeric_summary(a[k], b[k])
            count, largest = count + c, max(largest, m)
    elif isinstance(a, list) and isinstance(b, list):
        for x, y in zip(a, b):
            c, m = numeric_summary(x, y)
            count, largest = count + c, max(largest, m)
    elif isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool) and a != b:
        count, largest = 1, abs(a - b) / max(abs(a), abs(b))
    return count, largest


def compare(name, run_dir, ignored=()):
    """(environment differences, list of result differences) between a run and the reference; the
    environment keys of ignored do not count (ignored_environment_keys). When some of them differ,
    the first problem is a summary of the numbers that differ (numeric_summary)."""
    ref_env, ref_values, ref_tex, ref_files = load_reference(name)
    env, values, tex, files = collect(name, run_dir)
    env_diff = environment_differences(ref_env, env, ignored)
    problems = [f"values {d}" for d in differences(ref_values, values)]
    differing_ignored = [d for d in environment_differences(ref_env, env) if d not in env_diff]
    if differing_ignored and problems:
        count, largest = numeric_summary(ref_values, values)
        problems.insert(0, f"environment differs in ignored keys ({'; '.join(differing_ignored)}): "
                           f"{count} numbers differ, largest relative difference {largest:.2e}")
    for f in sorted(set(ref_files) | set(files)):
        if f not in files:
            problems.append(f"file missing: {f}")
        elif f not in ref_files:
            problems.append(f"new file: {f}")
        elif ref_files[f] != files[f]:
            problems.append(f"file changed: {f}")
    if ref_tex != (tex or ""):
        a, b = ref_tex.splitlines(), (tex or "").splitlines()
        first = next((i for i, (x, y) in enumerate(zip(a, b)) if x != y), min(len(a), len(b)))
        problems.append(f"report.tex differs from line {first + 1}: "
                        f"{(a[first] if first < len(a) else '<end>')[:100]!r} / "
                        f"{(b[first] if first < len(b) else '<end>')[:100]!r}")
    return env_diff, problems


def regenerate(names):
    """Run the cases and store their results as the new references (tests/snapshots)."""
    for name in names or sorted(CASES):
        with tempfile.TemporaryDirectory() as tmp:
            status, output = run_case(name, tmp)
            if status != 0:
                print(output[-3000:])
                raise SystemExit(f"{name}: the report failed (exit {status}), reference not written")
            save_reference(name, tmp)
        print(f"{name}: reference written in {os.path.join(SNAPSHOTS, name)}")


if __name__ == "__main__":
    if sys.argv[1:2] != ["regenerate"]:
        raise SystemExit("usage: python -m tests.snapshot regenerate [case ...]")
    regenerate(sys.argv[2:])

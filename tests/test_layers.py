"""Direction of the dependencies between the layers of QuChemReport (review step 4e, 30/11/2026).

The packages form layers, each one using only those before it (CONTRIBUTING.md section 2;
docs/architecture/c4/3_components_current.puml):

    utility_services -> config -> parser_engine -> quality_check_engine -> data_enrichment
    -> visualization_engine -> report_generator -> execution_engine

so that a computation can be tested without VTK or LaTeX, reading a YAML file does not load
the visualization, and changing a picture cannot change a number. Before step 4, config
imported visualization_engine.spectrum_plots (to validate spectrum_axis) and data_enrichment.compute
imported visualization_engine.camera; the imports placed inside functions hid such cycles from
Python (no error at load time), so this test reads every import of every module, including
those inside functions.
"""

import ast
from pathlib import Path

PACKAGE = Path(__file__).resolve().parent.parent / "quchemreport"
LAYERS = ["utility_services", "config", "parser_engine", "quality_check_engine", "data_enrichment",
          "visualization_engine", "report_generator", "execution_engine"]
RANK = {name: rank for rank, name in enumerate(LAYERS)}


def imported_layers(path):
    """(line, imported module) of every import of a quchemreport layer in a file."""
    for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
        if isinstance(node, ast.ImportFrom) and node.module and node.module.startswith("quchemreport."):
            yield node.lineno, node.module
        elif isinstance(node, ast.Import):
            for alias in node.names:
                if alias.name.startswith("quchemreport."):
                    yield node.lineno, alias.name


def test_every_package_is_a_layer():
    packages = {p.name for p in PACKAGE.iterdir() if p.is_dir() and (p / "__init__.py").exists()}
    assert packages <= set(LAYERS), f"packages without a layer: {packages - set(LAYERS)}"


def test_no_import_against_the_layers():
    backward = []
    for path in sorted(PACKAGE.rglob("*.py")):
        layer = path.relative_to(PACKAGE).parts[0]
        if layer not in RANK:
            continue
        for line, module in imported_layers(path):
            target = module.split(".")[1]
            if target in RANK and RANK[target] > RANK[layer]:
                backward.append(f"{path.relative_to(PACKAGE)}:{line} imports {module}")
    assert not backward, "imports against the direction of the layers:\n" + "\n".join(backward)


def test_the_report_computes_nothing():
    """report_generator takes from data_enrichment only types (classes) and constants: no function, no
    whole module (audit point E1, 10/12/2026; rule 6 of CLAUDE.md, every number is computed in
    data_enrichment). Before, the report called chiroptics.largest_rotatory_strength and
    wavefunction.degenerate_partners and imported mep_surface whole; their results are now in
    ComputedData. Each imported name is checked by importing it (an AST cannot tell a constant from a
    function). The pictures stage is left out on purpose (Thomas Cauchy, 10/12/2026): isovalues.cutoffs,
    nto_pictures_drawn and the NTO grids evaluated again are drawing decisions, not printed numbers."""
    import importlib
    import inspect
    calls = []
    for path in sorted((PACKAGE / "report_generator").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            where = f"{path.relative_to(PACKAGE)}:{node.lineno}" if hasattr(node, "lineno") else ""
            if isinstance(node, ast.Import):
                calls += [f"{where} imports {a.name} whole" for a in node.names
                          if a.name.startswith("quchemreport.data_enrichment")]
            elif isinstance(node, ast.ImportFrom) and (node.module or "").startswith("quchemreport.data_enrichment"):
                module = importlib.import_module(node.module)
                for alias in node.names:
                    value = getattr(module, alias.name, None)
                    if value is None:     # a submodule: from quchemreport.data_enrichment import x
                        value = importlib.import_module(f"{node.module}.{alias.name}")
                    if inspect.ismodule(value):
                        calls.append(f"{where} imports the module {node.module}.{alias.name} whole")
                    elif callable(value) and not inspect.isclass(value):
                        calls.append(f"{where} imports the function {node.module}.{alias.name}")
    assert not calls, "the report computes (data_enrichment functions or modules):\n" + "\n".join(calls)

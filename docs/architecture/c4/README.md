# C4 diagrams of QuChemReport

The architecture drawn with the [C4 model](https://c4model.com) (context, containers,
components), in PlantUML text files with the C4-PlantUML library, so that they can be edited
and compared with `git diff`. The rendered SVG files are versioned next to the sources.

| File | Shows |
|---|---|
| `common.puml` | Every element's name and description, defined once and used by all diagrams |
| `1_system_context.puml` | The user, QuChemReport and the external software |
| `2_containers.puml` | The report application (one process) and the files it reads and writes |
| `3_components_current.puml` | The stages as the code is today, with what still departs from the rules of CONTRIBUTING.md section 2: no import against the layer order since 2026-12-08, computations still made outside data_enrichment (audit point E1) |
| `4_dynamic_pipeline.puml` | The order of the stages for one report and where they stop |

There is no target diagram: `3_components_target` was removed on 2026-12-08 (the maintainer's
decision: a drawn target fixed choices not made yet and had arrows the code never had, e.g. Settings
passed to the parser, RDKit called by the parser and data_enrichment instead of utility_services).
The target is the set of rules of CONTRIBUTING.md section 2; when the structure changes, the
current diagram is updated in the same commit.

These diagrams replace the PDF diagrams of the first version (system context, container, and
two component diagrams), whose sources were lost. Main differences: orbkit replaced by QMCkl,
POV-Ray, Open Babel, LaTeX and the Gaussian/ORCA programs added, the two former "containers"
shown as components of one process, the data passed between stages on the arrows, no logging
container and no docx export (neither exists).

Conventions (2026-11-28):
- The external software is grouped by theme (reading the logs, identity of the molecule,
  wavefunction on grids, pictures, report document), one arrow per use.
- orbkit is no longer drawn: QMCkl replaces it (faster, reliable, maintained); the remaining
  orbkit code was removed on 2026-11-29.
- Open Babel is no longer drawn: RDKit replaced it on 2026-11-28 (bonds, formula, InChI,
  SMILES, mass, equivalent atoms).
- Files are drawn as plain boxes, not as the C4 "database" cylinder: QuChemReport has no
  database.

## Rendering

Needs Java and the PlantUML jar (1.2024.8 was used; it includes the C4 library, and its
`smetana` layout engine replaces Graphviz):

    java -Djava.awt.headless=true -jar plantuml-1.2024.8.jar -tsvg docs/architecture/c4/[1-4]_*.puml

The jar is available from https://github.com/plantuml/plantuml/releases.

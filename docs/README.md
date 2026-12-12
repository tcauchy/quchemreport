# QuChemReport documentation

QuChemReport turns the output files of quantum chemistry calculations on one molecule
(Gaussian, ORCA) into a PDF report: computational details, orbitals, electrostatic potential,
reactivity, excited states and their spectra, with consistency checks between the
calculations.

For users:

1. [The manual](manual/manual.md): preparing the calculations, the YAML file, running, the report
   section by section with its conventions and thresholds, the checks, the limits; illustrated
   with acetone and camphor (PDF: `manual/build.sh manual/manual.md`).
2. [Capabilities and limits](capabilities.md): what QuChemReport does, and what it does not do.
3. [Running QuChemReport](running.md): command line, batch jobs, output files, installation
   elsewhere.
4. [The YAML configuration file](configuration.md): every option.
5. [Troubleshooting](troubleshooting.md): messages and what to do.
6. [Known errors](known_errors.md): values known to be wrong.

For AI agents helping a user run QuChemReport: [Instructions for AI agents](for_ai_agents.md)
(agents that change the code read `CLAUDE.md` and `CONTRIBUTING.md`).

For developers:

- [Development plan](roadmap.md): what is planned, with its state.
- [Architecture](architecture.md): stages, data models, conventions, tests.
- The code itself: every module and function has a docstring (NumPy style), and the reasons of
  the non-obvious choices are written where they are made.

# QuChemReport

QuChemReport turns the output files of quantum chemistry calculations on one molecule into a
PDF report. From Gaussian or ORCA calculations (optimization, frequencies, single points of the
ions, excited states, optimized excited states), it checks that they describe the same molecule
at the same level of theory, then reports:

- computational details, energies and thermochemistry, IR vibrations;
- molecular orbitals, molecular electrostatic potential on the molecular surface with its
  minima and maxima, population analysis;
- conceptual DFT indices and Fukui functions;
- excited states: transitions, absorption, CD, emission and CPL spectra, electron density
  differences, charge-transfer indices, natural transition orbitals;
- with ORCA, spin-orbit couplings between singlets and triplets, Jablonski-Perrin diagram and
  phosphorescence (radiative rates and lifetime of the T1 sublevels).

## Quick start (MOLTECH-Anjou cluster)

```bash
cp /applis/quchemreport/example.yaml report.yaml     # then edit the log files and options
quchemreport -c report.yaml
```

The alias `quchemreport` of the cluster profile stands for `xvfb-run -a
/applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py` (no `conda activate`);
in a Slurm job, give that full command and add `#SBATCH --constraint=avx2`: on cn05 to cn08 the
pictures cannot be drawn. The report is written in `<output_path>/<molecule_designated_name>/`.
What the log files must contain, the YAML file, the report section by section and the checks:
the [manual](docs/manual/manual.md).

## Documentation

See [docs/](docs/README.md):

- [The manual](docs/manual/manual.md): preparing the calculations, the YAML file, running, the
  report section by section, the checks, the limits (example inputs and YAML files in `examples/`);
- [Capabilities and limits](docs/capabilities.md), and the [development plan](docs/roadmap.md);
- [Running QuChemReport](docs/running.md);
- [The YAML configuration file](docs/configuration.md);
- [Troubleshooting](docs/troubleshooting.md);
- [Architecture](docs/architecture.md), for developers. Tests: `tests/README.md`.

## Requirements

Python 3.12 with NumPy, SciPy, pydantic, PyYAML, cclib, RDKit, QMCkl, Mayavi/VTK, matplotlib,
pylatex, and a LaTeX distribution (`pdflatex`).

cclib: use its development version (GitHub master); the release 1.8.1 cannot read ORCA 6 outputs.
Some cclib changes made for QuChemReport are not merged yet. Without them the reports are still
made (tested with cclib master on the whole test suite), with these losses:

| cclib change | Without it |
|---|---|
| core electrons with ECPs (PR #1972) | no MEP map for molecules with effective core potentials (skipped with a message) |
| dispersion model (PR #1973), with the Petersson-Frisch model of APFD | the dispersion is not compared: B3LYP and B3LYP-D3(BJ) logs are not told apart |
| Gaussian de-excitation amplitudes Y | transition densities from the X amplitudes only (marked approximate) |
| ORCA transition dipoles | ORCA: transition dipoles computed from the amplitudes |
| ORCA velocity and magnetic transition dipoles | ORCA: no magnetic dipole arrow and no R(velocity) |
| ORCA negative RPA weights | ORCA `tda false` with `tprint` below the default: cclib stops |
| total energy of the double hybrids | Gaussian double hybrids (B2PLYP...): the SCF energy is reported as the total energy, without a message |
| origin of the ORCA moments | ORCA 6 and 7: the ground-state dipole arrow is drawn from (0, 0, 0) instead of the centre of mass (the dipole of an ion depends on its origin) |
| ORCA 7.0 MOIST solvation | ORCA 7.0 implicit solvent of the MOIST module (`IEFPCM SOLVENT(water)`, `%moist` block) shown as gas phase; `CPCM(water)` with a MOIST option shown as unknown |
| total MP2 energy of ORCA MP3 and coupled cluster outputs | none in the report (it uses the highest method); cclib's `mpenergies` holds the MP2 correlation energy |
| solute coordinates of ORCA openCOSMO-RS outputs | none in the report (the output, which has no SCF energy, is refused); cclib reads the coordinates of the solvent |
| DFT integration grid, RI and auxiliary basis sets (PR #1988) | rows absent from the computational details (the default grid of Gaussian 09 is still mentioned) |
| `<S^2>` after the SCF (`spinexpect`, PR #1990) | no spin contamination of the ions and of open-shell references: no value, no warning |
| solvation regime of the excited states (`excited_states_solvation`), of the SCF (`scf_solvation`) and state-specific energies (`state_specific_solvation`) | in a solvent, no Stokes shift (the report says that the regime is not printed) and the emission of the optimization, in equilibrium, even with a `td_es` log; no cLR and external-iteration rows, and an `sp_es` log gives no emission |
| rotational symmetry number, ORCA point group and quasi-RRHO model of the thermochemistry (`rotational_symmetry_number`, `thermochemistry_point_group`, `vibrational_entropy_model`) | the line of conventions under the thermochemistry table has no symmetry number, no point group for ORCA, and says that the model of the ORCA vibrational entropy is not stated |
| frequency scale factors of the thermochemistry and of the printed frequencies (`thermochemistry_frequency_scale_factor`, `vibfreqs_scale_factor`) | the line of conventions, the 0-0 caption and the JSON file say "frequency scale factor not printed by the program" (null) for every log, even unscaled |
| UHF and ROHF references of Gaussian read as Hartree-Fock | Gaussian MP2 and coupled cluster ions are taken for Hartree-Fock: the level of theory check lets them pass with a Hartree-Fock reference, and refuses them with a reference of their own method |

The installation of the laboratory (`/applis/cclib`) has all of them.

## History

The project was started in 2010 by Thomas CAUCHY, assistant professor in the MOLTECH-Anjou
laboratory of the University of Angers (France). At first a computational chemistry program
maintained by Thomas CAUCHY and Yohann MORILLE, the project boomed with the involvement of
Benoit DA MOTA, computer scientist and assistant professor in the LERIA laboratory of the
University of Angers.

Repository: https://github.com/tcauchy/QuChemReport

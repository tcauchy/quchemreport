# Troubleshooting

QuChemReport stops with `Error: ...` when the set of log files or the YAML file cannot give a
consistent report, and goes on with a `Warning:` when only one output cannot be produced (a
`Note:` is information, nothing is missing). The messages below are those printed in the
terminal; all of them, with the details of `logging.level: debug`, are also in the file
`quchemreport.log` of the report folder. The progress of the computation goes to the standard output; the errors, warnings and
notes go to the standard error, so with `python cli.py -c report.yaml > progress.txt` they still
appear in the terminal, and in a Slurm job they are in the `.err` file when the script sets `--error`
(otherwise Slurm writes both streams in one file, in the order they were printed). After an
error the exit status is 1. A message that starts with `Unexpected error: this is a bug of
QuChemReport` (the program stops) or `... is skipped because of an unexpected error: this is a
bug of QuChemReport` (only that part is missing) is followed by a Python traceback: send it, with
the YAML file and the log files, to the developers.
(Until 06/12/2026 the conformity errors started with `ERROR:` and ended with `Program will
exit.`, the other errors with `engine error:`, and most warnings went to the standard output,
some with `WARNING:` or no prefix.)

## The program stops

**`The YAML file ... has wrong options:`** One line per wrong option, with the allowed values
([The YAML configuration file](configuration.md)). The entries of `logfiles` are counted from 1:
`logfiles entry 2, path: the log file ... does not exist` is a wrong `path` (paths are relative to
the folder where you run the command).

**`The YAML file ... has unknown keys`** One line per key that QuChemReport does not know, with
the closest known key (`output.spectrum_axes (did you mean spectrum_axis?)`): a misspelt option,
or an option in the wrong section. Until 06/12/2026 an unknown key was ignored with a warning
(from 04/12/2026), and the option kept its default value.

**`The YAML file ... does not exist`**, **`... is not valid YAML`**, **`... is empty or is not a
list of options`** The file given with `-c` cannot be read.

**`No completed gaussian calculation found in '...': the termination marker 'Normal termination'
is missing`** (ORCA: `Timings for individual modules:`). The calculation did not finish: look at
the end of the log. An interrupted last step of a multi-step log gives the warning
`the last step of ... has no ... (interrupted job?); it is ignored`; the types of the YAML file must
then be those of the completed steps (a Gaussian `opt freq` job without its frequencies: `opt`),
otherwise the report stops with one of the messages below.

**`'...' does not match its type [...] in the YAML file: read step 1: ...`**, **`'...' has n steps (...) and m
type(s) [...]`**, **`'...': the types [...] of the YAML file and its steps (...): ...`** A type of the YAML file is
not what the log contains, read through cclib: an optimization (route or keywords), frequencies, excited states, or
a single point (neither an optimization nor frequencies; it may have excited states: the TD step of a cLR file is
`td_es`, its single point `sp_es`). Give one type per step, in the order of the steps (a Gaussian `opt freq` job has
two steps: `[opt, freq]`); `sp` and `sp_es` are for a single point only; `nmr` is not checked ([the YAML
configuration file](configuration.md#logfiles-required)). The order of the YAML file is kept whenever it fits. The
warning **`the order read is used`** means that the types were given in another order than the steps, and that only
one order fits them; the message **`several orders fit them, among them ...`** gives two of the orders that fit.

**`Reading of '...' (step k/n) failed in cclib`** The log could not be read. Check
that it is a complete output of the program declared in `program`.

**`'...' has no SCF energy (cclib): it is not the output of an electronic-structure calculation`**
The log holds no energy that cclib reads, for instance the main output of openCOSMO-RS (ORCA), whose
calculations go to other files. Alone or as the reference the report stops; another log file in this
case is left out of the report, with a warning.

**`The reference log: neither the functional nor the method of '...' is read`** The level of theory
of the other log files cannot be checked against that of the reference, and they must not be mixed
with it. Make the report of this log file alone (it is then made, with a warning), or choose another
reference. Another log file in this case is left out of the report, with the warning `neither the
functional nor the method of '...' is read ...: it is left out of the report`.

The conformity errors below list the value of each log file (a multi-step log appears once per
step).

**`The log files come from different programs`** Keep the log files of one program.

**`The log files are not all of the same molecule`** The formulas (without the charge) differ.

**`The log files were not computed at the same level of theory`** The functionals, the methods or
the basis sets differ. The functional includes the dispersion correction: a B3LYP and a B3LYP-D3(BJ)
calculation are not mixed. A log without a functional is compared by its method (HF, MP2, CCSD(T)),
so that an MP2 and a CCSD(T) log are not mixed. The basis sets differ when their numbers of basis functions differ
(also spherical and Cartesian functions: Gaussian `5D 10F` and the default `6D 7F` give 62 and 60
functions for 6-31G(2df) on formaldehyde), when the basis sets printed in the logs differ, or, when a
log does not print its basis set, when their names differ; the reason is given in parentheses.

**`The ground state log files are not at the same geometry`** The nuclear repulsion energies
differ. Start the frequencies, single points and TD from the optimized geometry (Gaussian
`geom=check`, ORCA `* xyzfile`).

**`The geometry of ... is the mirror image of that of ...`** This log was computed on the other
enantiomer: same nuclear repulsion energy, but rotatory strengths, CD and CPL of opposite sign.
Recompute it from the geometry of the reference.

**`... have the same nuclear repulsion energy but are not the same conformer`** Two different
conformers can have the same nuclear repulsion energy: after superposition, their atoms are more
than 0.01 Å apart (root mean square). Recompute the log from the geometry of the reference.

**`The atoms of ... are not in the same order (same formula), and they could not be matched`** The
two logs list the atoms in another order and are not the same conformer (other bonds, other
geometry or mirror image). A log of the same conformer whose atoms are only listed in another order
is accepted: its atoms are put in the order of the reference, with the note `the atoms of ... are
listed in another order than in ...`.

**`The log files other than single points do not have the same charge`**, **`... the same spin
multiplicity`** Declare the cation and anion as `type: sp`.

**`All the log files are single points (type sp)`** The report needs the ground state
optimization as reference.

**`None of the log files is an optimization or a frequency calculation of the ground state`**
Add the optimization or the frequency calculation.

**`No log file is marked as reference`** No entry is of type `opt` or `freq` without an excited-state
type, so none could be chosen: add the ground state optimization. **`Several log files are marked as
reference`** Keep `reference: true` on one entry only.

**`No log file is marked reference: true, and the ground-state logs ... are not at the same geometry
or in the same medium`** The reference is chosen automatically only when the ground-state logs of its charge and
multiplicity have the same nuclear repulsion energy and medium, also with `checks.solvent` or
`checks.nuclear_repulsion` off: mark the one to use with `reference: true`.

**`Fatal Python error: Illegal instruction`** (or the job ends at once with `Illegal instruction
(core dumped)`, return code 132 or -4) when the first picture is drawn: the job ran on a node
without AVX2 (cn05 to cn08). The OpenGL library of these nodes (Mesa 20.3, llvmpipe renderer)
generates instructions their processors do not have (measured on cn08, 29/11/2026). Add
`#SBATCH --constraint=avx2` to the job script ([Running QuChemReport](running.md)).

**`Error: pdflatex failed (exit status N): ...`** The LaTeX compilation failed; the
program exits with status 1, so a Slurm job or a script sees the failure. The message says
whether a PDF was written (it may then be incomplete), gives the path of the LaTeX log (kept,
with the `.tex` file) and its first errors (lines starting with `!`, with the line number
`l.NNN` of the `.tex` file). Run again with `logging.level: debug` to see the whole output of
pdflatex. **`pdflatex could not be started`**: no LaTeX distribution in the `PATH`.
(Before 04/12/2026 a failed compilation printed `Probably a LateX error.`, removed the log and
exited with status 0; until 06/12/2026 the message started with `engine error:`.)

## An output is missing

**`no log file with MO coefficients and basis set matches the reference ... no MO, MEP or Fukui
pictures (the pictures of a TD use its own orbitals)`** Neither the reference nor any log of the same ground state
at its geometry has the orbitals: add `pop=full gfprint` (Gaussian) or `Print[ P_Basis ] 2` and `Print[ P_MOs ] 1`
(ORCA) to the reference ([the manual, section 2](manual/manual.md#2-preparing-the-calculations)), at the same geometry
in the same orientation. A TD that prints its own orbitals still gets its density differences and NTO. (Until
22/12/2026 the message ended "no MO, MEP, Fukui or EDD pictures".)

**`MO data of ... could not be read`** The orbitals of this log are incomplete; its pictures are
skipped.

**`MEP map skipped: ...`** The reason follows: no orbitals, or an electron count inconsistent
with the effective core potentials. **`not enough memory for the MEP map`** (or **`for the electron
density differences`**): the grids of large molecules need a lot of memory; run the report on a
node with more memory (Slurm `--mem`), or disable `MEP_maps`. Until
06/12/2026 a lack of memory for the EDD printed `ERROR: Memory Exception during discretization of
MO used in the transitions`, although the report went on.

**`Fukui functions skipped`** The single points are missing, or have no orbitals, or have an
electron count problem, or the neutral molecule of an ion is in another medium than the orbitals of the
pictures (given in the message).

**`no excitation amplitudes in the log for the state(s) ...`** The program did not print the
excitations of these states: no density difference nor charge-transfer indices for them.

**`...: no EDD, transition density, NTO, Lambda, d_CT or q_CT: no orbitals in the TD log: ...`** The TD log has no
orbitals, and those of the other logs may have other signs or another order than those of its amplitudes: ORCA redoes
the SCF of a TD; Gaussian may start it from its own guess, read a checkpoint file of another calculation, or swap two
degenerate orbitals even with `guess=read` (O2). Print the orbitals in the TD (Gaussian `pop=full gfprint`, ORCA
`Print[ P_Basis ] 2` and `Print[ P_MOs ] 1`). What needs no orbitals is still given when the log has it: the table
(energies, f, R; the main excitations need signed amplitudes, which ORCA without TDA does not print) and the spectra
(none for the last cycle of an external iteration).

**`...: the orbitals of the TD log are not at the geometry of ...`** The TD has its orbitals, at another geometry or
orientation than the reference, whose atoms the pictures are drawn with: run the TD at the geometry of the reference
(Gaussian `geom=check`, ORCA the `.xyz` of the optimization).

**`printed X amplitudes are incomplete`** The NTO weights and shapes are approximate: with
Gaussian, add `IOp(9/40=4)` to the TD route; with ORCA, `tprint 1e-8` in the `%tddft` block.

**`amplitudes below ... not printed`** The log prints only the amplitudes above a cutoff: above
|c| = 1e-3 the density differences, Lambda, d_CT and NTO are approximate, above 1e-4 the transition
densities. Print every amplitude: Gaussian `IOp(9/40=4)`, ORCA `tprint 1e-8`.

**`logfiles entry N (...): excited_state_number K, but this log has M excited states`** The
`excited_state_number` of an `opt_es` or `freq_es` entry is not among the states of its log: the
report has no emission spectrum, emission EDD, emission table nor energy of the optimized state for
that log. The number is the rank among all the excited states of the log, singlets and triplets
together, in increasing energy ([The YAML configuration file](configuration.md)). Until 06/12/2026
the same problem was printed up to five times, three of them as `Incoherent excited state
optimization detected. Problem with root number`, and only after the grid computations.

**`the medium of ... is unknown (the input asks for ..., model not read)`** The input asks for a
solvent model that cclib does not read (Gaussian `scrf=dipole`, ORCA `COSMORS`): the report shows
the medium as unknown, and the energies may include a solvent that the report does not name. Check
the solvent model in the log; a program can also ignore a keyword (ORCA 6.1 accepts
`DDCOSMO(water)` and computes in the gas phase). Prefer a model that cclib reads (Gaussian PCM,
CPCM, SMD; ORCA CPCM, SMD).

**`some labels are invalid for ...`** An orbital of `MO_list` does not exist (e.g. `homo+1`,
`lumo-1`, or beyond the printed orbitals); the others are kept.

## ORCA stops in `MPI_Init`

Not a QuChemReport problem, but frequent: an ORCA job with `%pal` that stops at once with
`MPI_Init ... NULL communicator` and `[mpiexec@...] HYDT_...` lines uses the `mpirun` of an
MPICH installed in a conda environment. Add `export PATH=/usr/bin:$PATH` to the job script
before calling ORCA.

# Instructions for AI agents helping a user run QuChemReport

You are an AI agent (Claude Code, Codex or another) helping a chemist turn their own Gaussian or
ORCA results into a QuChemReport report. These instructions are for **using** QuChemReport. If
you are asked to change its code, stop here and read `CLAUDE.md` and `CONTRIBUTING.md` at the root
of the repository instead.

The human version of this procedure is [the manual](manual/manual.md). Before the first run, read
it and these pages, which are the reference for every option and message: quote them, do not
paraphrase from memory:

- [The manual, section 2](manual/manual.md#2-preparing-the-calculations): what the logs must contain;
- [The YAML configuration file](configuration.md): every key;
- [Troubleshooting](troubleshooting.md): every message and its fix.

Read [the manual, sections 5-7](manual/manual.md#5-the-report-section-by-section), [Capabilities and limits](capabilities.md) and
[Known errors](known_errors.md) when the user asks about the content of a report.

To make an agent read this page, the user adds one line to the instruction file their agent reads
in their working folder (`CLAUDE.md` for Claude Code, `AGENTS.md` for Codex and others):

    Before helping with QuChemReport, read /applis/quchemreport/docs/for_ai_agents.md

## Rules

1. **Do not touch the installation.** Never edit, install or delete anything in
   `/applis/quchemreport`, `/applis/conda_envs/quchemreport` or `/applis/cclib`. Work only in the
   user's folders.
2. **Do not touch the log files.** Never edit, rename, truncate or regenerate a log. If a log is
   wrong, say what is wrong and what calculation would fix it; the user decides whether to rerun it.
3. **Look only where the user points.** Search for log files in the folders the user names, never
   in other users' home directories.
4. **Do not work around a check.** When QuChemReport stops on a consistency check (molecule, level
   of theory, geometry, charge, multiplicity, solvent), the logs do not describe one consistent
   calculation. Do not set a `quality_control.checks` key to `false` to get a report; explain the
   message and let the user decide. If the user chooses to switch a check off, say in your answer
   that the report then mixes calculations the program would have refused.
5. **Ask before using the cluster.** Show the job script and ask before every `sbatch`: the
   cluster is shared. A molecule of up to about 20 atoms may run directly on the front-end, even
   with every part of the report, but only one QuChemReport at a time there (step 3); ask before
   that run too. Larger molecules go to Slurm.
6. **Ask before overwriting.** Do not set `output.if_exists: overwrite` on a folder that already
   holds a report without the user's agreement; use `new`.
7. **Report the report, do not add to it.** Quote numbers from the PDF or from
   `<name>_results.json`, with their units and the name of the key. Do not compute new quantities,
   reinterpret a sign convention or "correct" a value. A value you doubt is a question for the user
   (or the maintainer), with the evidence. Read-only checks of the logs before the run (termination,
   convergence, imaginary frequencies, number of atoms) and of the cluster (`sinfo`, `squeue`) are
   inventory work and are allowed; the inventory reports settings and problems, not results
   (no excitation energies or other values read in the logs before the report exists).
8. **Do not invent.** No keyword, YAML key, message or behaviour that you have not read in these
   pages or seen in the output. When unsure, write "to be confirmed" and ask.

## Procedure

Do the steps in order. Each ends with something you can check. When the inventory finds a problem
that would stop the program, tell the user at once and wait. Otherwise you may put the inventory,
the YAML changes and the job script in one message that ends with the question of step 3.

### 1. Inventory of the log files

For each file the user gives, find the program, whether it finished, the job and the settings.
Gaussian (`.log`):

```bash
tail -n 1 FILE                                  # "Normal termination of Gaussian ..." if finished
grep -c "Normal termination" FILE               # number of steps that finished
grep -A2 '^ #' FILE                             # route section(s): method, basis, opt / freq / td, pop=full gfprint, geom=check, IOp(9/40=4)
grep "Charge =" FILE                            # charge and multiplicity, one line per step
grep -c "Molecular Orbital Coefficients" FILE   # 0: no orbitals printed; 1 or more: printed
grep -m1 "NAtoms=" FILE                         # number of atoms
grep -c "Stationary point found" FILE           # optimizations: 0 = not converged
grep "imaginary frequencies" FILE               # frequencies: nothing printed = no imaginary frequency
```

Reading the route lines:

- A long route is cut over two or three lines (`geom=ch` / `eck`): join them. The lines of digits
  and slashes printed after it (`1/14=-1,18=20,...`) are Gaussian's internal overlays: ignore them.
- An `Opt Freq` job gives 2 "Normal termination" (the log says `Link1:  Proceeding to internal job
  step number  2`, not `--Link1--`) and is one entry of type `[opt, freq]`. Its second route is
  written by Gaussian itself, e.g. `#P Geom=AllCheck Guess=TCheck SCRF=Check GenChk RPBE1PBE/6-31G(d)
  Freq`: `SCRF=Check` there is not a solvent and the `R` of `RPBE1PBE` means restricted. Take the
  method, basis and solvent from the route of the first step.

ORCA (`.out`):

```bash
grep -c "ORCA TERMINATED NORMALLY" FILE
grep -E '^\|\s*[0-9]+>' FILE           # the input: ! line, %tddft (nroots, triplets, iroot, irootmult, tda, dosoc), %output (Print[ P_MOs ]), * xyzfile
grep -E "Total Charge|Multiplicity" FILE
grep -c "MOLECULAR ORBITALS" FILE        # 0: no orbitals printed; 1 or more: printed
grep -m1 "Number of atoms" FILE
grep -c "THE OPTIMIZATION HAS CONVERGED" FILE   # optimizations: 0 = not converged
grep -c "imaginary mode" FILE            # frequencies: 0 = no imaginary frequency
```

Write a table for the user: file, program, finished (yes/no), job (opt, freq, sp, td, opt_es...),
charge and multiplicity, method and basis, orbitals printed (yes/no), all TD amplitudes printed
(Gaussian `IOp(9/40=4)`, ORCA `tprint`; `td` and `opt_es` logs), number of atoms, started from the optimized geometry. For the
last column, read the route (`geom=check`, `* xyzfile`): the log cannot show which checkpoint or
`.xyz` file it read, and QuChemReport itself checks that the `sp` and `td` logs are at the geometry of
the reference (same nuclear repulsion energy, same conformer; the `opt_es` logs are left out). Check
against [the manual, section 2](manual/manual.md#2-preparing-the-calculations):

- all files from one program, with the same method, dispersion, basis and solvent;
- one ground state optimization (or `Opt Freq` job) of the neutral molecule with the orbitals
  printed: it will be the reference;
- the single points of the ions have one electron less (cation) and one more (anion) than the
  reference, at its geometry (for a closed-shell neutral molecule: charges +1 and −1, doublets);
- the other calculations read the optimized geometry (`geom=check`, `* xyzfile`).

Report every problem now, with its consequence (from [Troubleshooting](troubleshooting.md)):
an unfinished log stops the program; a log without orbitals loses its pictures; a different level
of theory stops it. Do not go on with a set you know will stop without telling the user.

A calculation that is simply absent (no ions, no TD, no optimized excited state) is not a problem:
the report has no such part. Say which part is missing and which calculation would add it
([the manual, section 2](manual/manual.md#2-preparing-the-calculations)). With a TD log, switch the NTO on; without all
the TD amplitudes, say that they may be approximate (the report then warns `printed X amplitudes
are incomplete`, X being the excitation amplitudes). Leave the parts that need no extra log
(MEP, CD spectrum...) as in the example: when one cannot be made, the report says why.

### 2. The YAML file

1. Copy the example into the user's report folder: `cp /applis/quchemreport/example.yaml report.yaml`.
2. Change only the keys shown in [the manual, section 3](manual/manual.md#3-the-yaml-file):
   `program`, `logfiles`, `output.output_path`, `output.molecule_designated_name`,
   `output.if_exists`, the switches of `output.include` that match the logs, `resources.nproc`.
   Keep every section of the example, even the ones switched off: they are required. You may add
   short comments to the entries of `logfiles`. Delete what describes the files of the example:
   the comment lines above `logfiles` that name formaldehyde and `examples/h2co`, the commented-out
   `OPT_ES1` entry at the end of the list, and the comments inside the entries you replace.
   `molecule_designated_name` is the user's choice (it is the title of the report and names the
   folder and the PDF): propose a short name without spaces and let the user change it.
3. `logfiles`: paths relative to the folder where the command will run; `reference: true` on the
   ground state optimization (optional, at most one: without it, the `[opt, freq]`, `opt` or `freq`
   entry is taken; mark it when several ground-state logs could serve); a multi-step log is one entry
   with one type per step, in the order of the steps (`[opt, freq]` for a Gaussian `opt freq` job, whose 2
   "Normal termination" are its two steps); an ORCA `! Opt Freq` job is one step, `[opt, freq]` too.
   quchemreport checks each type against the step: types given in another order than the steps are put
   in the only order that fits, with a warning; otherwise, when they disagree, it stops.
4. `excited_state_number` (required for `opt_es`, `freq_es` and `td_es`, forbidden otherwise, `sp_es`
   alone included; `[td_es, sp_es]` in one file takes it) is the rank of the optimized state among
   **all** the excited states of that log, singlets and triplets together, in increasing energy.
   Read [the YAML configuration file](configuration.md#logfiles-required) before choosing it; when
   the TD of the optimization computes both multiplicities, read the energies at the last step of
   the log and tell the user how you chose the number.
5. `output.if_exists`: `new` (or `overwrite`, with the user's agreement). `ask` stops the program
   when the folder already holds a report and no one can answer: in a Slurm job, and in your own
   shell.
6. Show the user the new `logfiles` list and the other keys you changed, as YAML, not the whole
   file; list apart the keys the user should decide even if unchanged (`molecule_designated_name`,
   `output_path`).

There is no dry run. A wrong or unknown key stops the program within seconds, before any
computation: check the `.err` file a minute after the job starts.

### 3. The run

**Small molecule (up to about 20 atoms), on the front-end.** Only one QuChemReport at a time runs
there: check first that none is running, for any user, and use Slurm if one is. Run this command
alone (not chained with others), as it is:

```bash
pgrep -af '^[^ ]*python[^ ]* .*quchemreport/cli\.py'   # nothing printed: free
```

It lists only the Python processes running QuChemReport, not the shell that runs the command.

Then, after the user agrees, from the folder of `report.yaml`:

```bash
xvfb-run -a /applis/conda_envs/quchemreport/bin/python /applis/quchemreport/cli.py -c report.yaml \
    > report.out 2> report.err
```

`report.err` then plays the role of the `.err` file of step 4; `resources.nproc` 4 is enough.
The full path of the Python of the environment replaces `conda activate`; the profile of the
cluster (Gaussian, ORCA, the `quchemreport` alias) is already loaded in a login shell, and the Slurm
script loads it with `source /etc/profile.d/chemistry.sh`.

**Larger molecules, in a Slurm job.** Use the script of [the manual, section 4](manual/manual.md#4-running-quchemreport), in the folder of `report.yaml`.
Keep `#SBATCH --constraint=avx2` (nodes without AVX2 crash at the first picture) and set
`resources.nproc` to `--cpus-per-task`, or leave it out (it then uses the allocated cores). For a molecule larger than the measured cases of that
page, or with many excited states shown, tell the user that the memory may not be enough.

After the user agrees, submit and keep the job id from the command itself:

```bash
JOB=$(sbatch --parsable report.sh) && echo "$JOB"
squeue -j "$JOB"                       # running or pending
```

Do not poll in a tight loop; check back after a few minutes, then at a pace that matches the size
of the molecule (minutes for a small one, hours for a large one with excited states).

### 4. Reading the outcome

When the run has ended:

1. `report-$JOB.err` (Slurm) or `report.err` (front-end): empty means no problem. Otherwise classify every line:
   - `Error: ...`: the program stopped. Find the message in [Troubleshooting](troubleshooting.md)
     and give the user its explanation and fix, quoted.
   - `Warning: ...`: the report was written without one part. Say which part and why.
   - `Note: ...`: information only.
   - `Unexpected error: this is a bug of QuChemReport`: do not try to fix it. Tell the user to send
     the message, the YAML file and the logs to the maintainer.
   - `Illegal instruction`: the job ran on a node without AVX2; the script lacks the constraint.
2. The PDF: `<output_path>/<name>/<name>_full_report.pdf` (`_minimal_` with `output.layout:
   minimal`). Check that it exists.
3. `quchemreport.log` beside it has every message with the details (values the checks compared,
   grids, durations); read it to answer a "why" question, not to second-guess the report.

### 5. What you tell the user

End with a short account, in this order:

1. **Outcome**: report written (path) or stopped (the error, quoted).
2. **What is missing from the report, and why**: one line per warning.
3. **What the user can do**: for each missing part, the calculation or keyword that would add it
   ([the manual, section 2](manual/manual.md#2-preparing-the-calculations)); for an error, the fix. Do not rerun anything
   yourself without asking.
4. **Before using a number in a paper**: point to [Capabilities and limits](capabilities.md) and
   [Known errors](known_errors.md) when a result falls in one of their cases (for instance ORCA
   with degenerate orbitals, linear molecules, ions of charge ±3).

Keep the report folder as it is: the copy of the YAML file and `quchemreport.log` (with the
checksums of the logs) are what makes the report reproducible.

---
name: KPoint_Cutoff Convergence
description: Run and analyze plane-wave cut-off and k-point convergence tests for CASTEP / Materials Studio DFT on any crystal (insulator, semiconductor or metal), reading any .cif structure natively (symmetry expansion included) or a CASTEP .cell. Generates single-point energy sweeps at fixed geometry, writes CASTEP .cell/.param decks, runs serial or MPI jobs, parses .castep outputs, computes DeltaE per atom against a meV/atom tolerance, recommends production cut-off and k-grid, and produces publication-quality convergence plots plus a Markdown/CSV report. Includes a command-line CASTEP engine and a Materials Studio / MCP workflow.
---

# KPoint_Cutoff Convergence

A reusable, system-agnostic convergence-test workflow for CASTEP. Give it one
relaxed structure and it will:

1. generate a cut-off sweep and a k-point sweep as CASTEP input decks,
2. run them (serial or MPI, N jobs in parallel),
3. parse every `.castep` output,
4. compute \(\Delta E\) per atom against the reference,
5. recommend the smallest cut-off and k-grid that meet a meV/atom tolerance,
6. write a Markdown report, CSV table, and 300-dpi PNG/PDF plots.

Nothing is hard-coded to a particular compound, cell, or element.

## 0. TL;DR

```bash
# 1. drop any relaxed .cif (or .cell) next to the config; export .xsd -> .cell first
cp scripts/config.example.yaml config.yaml     # edit structure / command / sweeps
# 2. run the whole pipeline
python scripts/convergence.py -c config.yaml all
# 3. read the answer
cat convergence/convergence_report.md
```

Outputs land in `workdir/`: `convergence_report.md`, `results.csv`,
`analysis.json`, `convergence.png`, `convergence.pdf`.

## 1. The physics contract

**Every point is a single-point (`task : Energy`) calculation on one fixed
relaxed geometry.** Do not re-relax per parameter: relaxation absorbs the
discretisation error and corrupts the test. Relax once at tight settings, then
run the sweeps.

The metric is

\[
\Delta E_i = \frac{E_i - E_\text{ref}}{N}\times 1000 \quad
[\text{meV atom}^{-1}],
\]

with the reference = largest cut-off / densest k-grid in that sweep. A point is
accepted only if it **and every finer point** are within tolerance (this handles
the shell-like, non-monotonic behaviour of plane-wave basis convergence).

Defaults and rationale live in `references/methodology.md`. Read it before
choosing ranges for a new material class.

## 2. Workflow

```
structure (.cell/.cif)  ->  setup  ->  run  ->  collect  ->  analyze  ->  plot
```

| stage | command | what it does |
| --- | --- | --- |
| setup | `convergence.py -c cfg setup` | writes `<seed>.cell` + `<seed>.param` per point and `manifest.json` |
| run | `convergence.py -c cfg run` | launches CASTEP per point, logs `*.stdout/*.stderr` |
| collect | `convergence.py -c cfg collect` | parses `Final energy, E`, ion count, SCF status into `results.csv` |
| analyze | `convergence.py -c cfg analyze` | \(\Delta E\)/atom, per-step change, recommendation |
| plot | `convergence.py -c cfg plot` | two-panel convergence figure (PNG + PDF) |
| all | `convergence.py -c cfg all` | everything above in order |

The stages are independent, so a long run can be resumed: `run` again, then
`collect/analyze/plot` without redoing setup.

### Structure input — any `.cif`, no dependencies

| format | support |
| --- | --- |
| `.cif` | **native parser** (stdlib only): cell parameters, symmetry operations (`_symmetry_equiv_pos_as_xyz` or `_space_group_symop_operation_xyz`) expand the asymmetric unit to the full cell; handles `1/3` fractions and `0.1234(5)` uncertainties; element from `_atom_site_type_symbol` (fallback `_atom_site_label`); warns on partial occupancy; picks the first data block with a cell + sites if several exist. |
| `.cell` | native parser (LATTICE_CART / LATTICE_ABC, POSITIONS_FRAC / POSITIONS_ABS, SPECIES_POT preserved) |
| `.xsd` | not parsed directly — export to `.cell` (Materials Studio: **File > Export > CASTEP cell**) or use the MS workflow in §5 |

CIF notes:

* If a CIF has no symmetry block it is treated as P1 and the listed sites are
  used as-is (common for already-expanded CIFs).
* Partial occupancies cannot be represented in an ordered CASTEP cell; the tool
  treats them as full occupancy and prints a warning.
* ASE is an optional fallback only if the native parser fails on an exotic CIF
  dialect (`pip install ase`); it is never required.

If the source has no `%BLOCK SPECIES_POT`, the writer emits a comment and lets
CASTEP apply its default pseudopotentials. For reproducible results, supply the
same `SPECIES_POT` block used in production.

## 3. Config reference

`scripts/config.example.yaml` is the annotated template; a JSON twin is
provided. All keys and defaults:

| key | default | meaning |
| --- | --- | --- |
| `structure` | — | path to `.cell` / `.cif` |
| `workdir` | `convergence` | output root |
| `castep_command` | `castep.serial` | launcher; a string is shell-split, a list is used verbatim |
| `functional` | `PBE` | `xc_functional` |
| `task` | `Energy` | keep `Energy` for convergence |
| `spin_polarized` | `false` | match production |
| `elec_energy_tol` | `1e-6` | SCF tolerance (eV); keep ≪ target |
| `max_scf_cycles` | `200` | raise for metals / difficult SCF |
| `extra_param` | `{}` | raw `.param` keywords, e.g. smearing for metals |
| `cutoff.values` | `[400..1000]` | cut-off series (eV) |
| `cutoff.fixed_kpoints` | `[6,6,6]` | k-grid held fixed during the cut-off sweep |
| `kpoints.mode` | `grid` | `grid` (MP triplets) or `spacing` (1/Å) |
| `kpoints.values` | `[[2,2,2]..[8,8,8]]` | grids, or separations when `mode: spacing` |
| `kpoints.fixed_cutoff` | `900` | cut-off held fixed during the k sweep |
| `tolerance_mev_per_atom` | `1.0` | acceptance threshold |
| `run.parallel_jobs` | `1` | concurrent jobs |
| `run.timeout_seconds` | `0` | per-job wall clock, 0 = none |

Example for a metal:

```yaml
extra_param:
  smearing_width: 0.1 eV
  metals_method: dm
  fix_occupancy: false
kpoints:
  mode: spacing
  values: [0.08, 0.06, 0.05, 0.04, 0.03, 0.02]
  fixed_cutoff: 900
```

## 4. Command-line CASTEP

```yaml
castep_command: castep.serial          # serial build
# castep_command: "mpirun -np 8 castep.mpi"
# castep_command: "srun -n 32 castep.mpi"
```

* `run.parallel_jobs` runs independent points concurrently. Do **not** also
  oversubscribe cores inside each job; either many serial jobs or one MPI job
  per point, not both.
* Each job runs in `workdir/<seed>/` with `<seed>.cell`, `<seed>.param`,
  `<seed>.castep`, `<seed>.stdout`, `<seed>.stderr`.
* A non-zero exit code or a missing `Final energy, E` is reported as a failure;
  inspect `*.stdout` / `*.castep`.

## 5. Materials Studio / MCP workflow

When CASTEP is driven by Materials Studio (GUI or the `material_studio` MCP
server), you do not need the Python runner. Two options:

### 5a. Export once, then use the Python engine

Export the relaxed structure to `.cell` (File > Export > CASTEP cell) and run
`convergence.py` as in §4 — this gives the full report and plots for free.

### 5b. Drive CASTEP through MaterialsScript

`scripts/ms_convergence.pl` imports one structure and loops
`Modules->CASTEP->Energy->Run` over a cut-off list and a k-point-separation
list, writing `ms_results.csv`:

```bash
RunMatScript.bat scripts/ms_convergence.pl --structure structure.xsd \
  --workdir ms_runs --cutoffs 400,500,600,700,800,900,1000 \
  --kseps 0.08,0.06,0.05,0.04,0.03 --fixed-cutoff 900 --fixed-ksep 0.04
```

Property names (`TotalEnergy`, `KPointSeparation`) can differ slightly between
Materials Studio versions; validate with one short run before launching a long
sweep.

### 5c. Agent-driven MCP loop

If you are an agent with the `material_studio` MCP tools, call
`material_studio_castep_calculate` once per parameter point, all on the same
imported structure, with `task: "Energy"`:

```
for c in cutoffs:      material_studio_castep_calculate(input_file, cutoff_energy_ev=c,
                            kpoint_separation=fixed_k, task="Energy")
for s in k_separations: material_studio_castep_calculate(input_file, cutoff_energy_ev=fixed_cutoff,
                            kpoint_separation=s, task="Energy")
```

The tool exposes `kpoint_separation` (1/Å) rather than an explicit grid; this is
the universal control because it scales with the reciprocal cell. Collect the
returned energies and feed them to the same \(\Delta E\)/atom analysis (or write
a small CSV and reuse the plotting/analysis logic).

## 6. Choosing sweep ranges

| system | cut-off sweep (eV) | k-point sweep |
| --- | --- | --- |
| soft oxides / large cells (>10 Å) | 400–800 | 2×2×2 → 6×6×6, or 0.08 → 0.03 1/Å |
| 3d transition-metal oxides | 600–1000 | 4×4×4 → 10×10×10 |
| H-rich / first-row hydrides | 800–1200 | 4×4×4 → 8×8×8 |
| metals | 600–1000 | 8×8×8 → 16×16×16 + smearing |

Rules of thumb:

* Start the cut-off sweep at the largest `Derived cutoff energies: ... E=` that
  CASTEP prints for the species, and go ~1.5× above it.
* For k-points, target `spacing ≈ 0.02–0.04 1/Å`; a large cell needs fewer
  divisions, a small cell more.
* A coarse screening sweep is fine to find the region; the reported sweep must
  be tight enough to bracket the plateau on both sides.
* If the recommendation is the **coarsest** tested point, the plateau is below
  the sweep — extend downward. If **nothing** converges, extend upward.

## 7. Reading the results

`convergence_report.md` contains, per sweep:

* the reference seed and its energy,
* a table of `E`, `dE (meV/atom)`, and the step between consecutive points,
* the recommended production values.

Acceptance is `|dE| <= tolerance` for the point **and all finer points**. The
`step` column tells you where the curve flattens; a flat step table plus a
small `dE` is the signature of true convergence. Always sanity-check the SCF
column — a converged-looking energy from an unconverged SCF is meaningless.

Typical production choices: **1 meV/atom** total energy; **0.01 eV/Å** forces;
**0.05–0.1 GPa** stress.

## 8. Outputs

| file | content |
| --- | --- |
| `manifest.json` | one record per job: kind, cut-off, k-grid/spacing, paths |
| `results.csv` | tidy table of energies and metadata |
| `analysis.json` | \(\Delta E\)/atom, per-step change, reference, recommendation |
| `convergence_report.md` | human-readable report with tables and recommendation |
| `convergence.png` / `.pdf` | two-panel figure: \(\Delta E\) vs cut-off and vs k-point density |

## 9. Pitfalls

* **Re-relaxing per point** — forbidden; use one fixed geometry.
* **Loose SCF** — `elec_energy_tol` must be ~100× tighter than the target.
* **Mismatched pseudopotentials / functional / smearing** between points.
* **Metals without smearing** — k-point convergence will never stabilise.
* **Non-monotonic cut-off energy** — normal (basis shells); the
  “all finer points within tolerance” rule handles it.
* **Comparing absolute energies across sweeps** — each sweep has its own
  reference; compare \(\Delta E\), not raw \(E\).
* **k-grid shift / symmetry changes** between points — keep them fixed.
* **Extrapolating from the coarse end** — if the recommended point is the
  coarsest tested, the sweep is too narrow.
* **Oversubscribing** — `parallel_jobs × cores_per_job` must fit the machine.

## 10. Files

```
KPoint_Cutoff Convergence/
  SKILL.md
  scripts/
    convergence.py        # canonical engine: setup/run/collect/analyze/plot
    config.example.yaml   # annotated config
    config.example.json   # JSON twin
    ms_convergence.pl     # optional MaterialsScript helper
  references/
    methodology.md        # physics, metrics, tolerances, failure modes
```

## 11. Adapting

* Different executable / scheduler: change `castep_command`; for a scheduler,
  wrap `castep` in your own submit script and keep the same seed-name contract
  (`<seed>.cell`, `<seed>.param`, `<seed>.castep` in the job directory).
* Additional properties: add raw keywords via `extra_param`
  (`calculate_stress`, `pdos_calculate_weights`, ...). Keep them identical
  across the sweep.
* Custom metric: `results.csv` is plain CSV; the `analyze`/`plot` functions are
  short and easy to fork for band-gap, force, or lattice-constant convergence.

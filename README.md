# KPoint_Cutoff Convergence

A reusable, system-agnostic **plane-wave cut-off and k-point convergence test**
workflow for **CASTEP / Materials Studio** DFT — a self-contained tool with a
command-line engine plus an AI-agent skill guide (`SKILL.md`). Give it one
relaxed structure and it produces convergence sweeps, a recommendation, and
publication-quality plots.

## What it does

1. Generates a cut-off-energy sweep and a k-point sweep as CASTEP input decks
   (`.cell` / `.param`)
2. Runs them — serial or MPI, N jobs in parallel — or drives them through
   Materials Studio
3. Parses every `.castep` output
4. Computes ΔE per atom (meV/atom) against the reference
5. Recommends the smallest cut-off and k-grid meeting your tolerance
6. Writes a Markdown report, CSV table, and 300-dpi PNG/PDF plots

Nothing is hard-coded to a particular compound, cell, or element.

## Repository contents

```
kpoint-cutoff-convergence/
  SKILL.md                  # the agent skill guide (workflow documentation)
  README.md
  scripts/
    convergence.py          # canonical engine: setup / run / collect / analyze / plot
    config.example.yaml     # annotated configuration template
    config.example.json     # JSON twin of the config
    ms_convergence.pl       # optional MaterialsScript helper (Materials Studio)
  references/
    methodology.md          # physics, metrics, tolerances, failure modes
```

## Quick start (command-line CASTEP)

```bash
# 1. drop any relaxed .cif (or .cell) next to the config
cp scripts/config.example.yaml config.yaml     # edit structure / command / sweeps
# 2. run the whole pipeline
python scripts/convergence.py -c config.yaml all
# 3. read the answer
cat convergence/convergence_report.md
```

Outputs land in `workdir/`: `convergence_report.md`, `results.csv`,
`analysis.json`, `convergence.png`, `convergence.pdf`.

## Quick start (Materials Studio)

Export the relaxed structure to `.cell` (**File > Export > CASTEP cell**) and
run `convergence.py` as above, or drive CASTEP through MaterialsScript:

```bash
RunMatScript.bat scripts/ms_convergence.pl --structure structure.xsd \
  --workdir ms_runs --cutoffs 400,500,600,700,800,900,1000 \
  --kseps 0.08,0.06,0.05,0.04,0.03 --fixed-cutoff 900 --fixed-ksep 0.04
```

## Installing as an AI-agent skill

`SKILL.md` uses the widely supported skill frontmatter format
(`name` + `description`). Drop the folder into whichever agent you use:

| agent | where |
| --- | --- |
| OpenCode | `~/.config/opencode/skills/` or `<project>/.opencode/skills/` |
| Claude Code | `~/.claude/skills/` or `<project>/.claude/skills/` |
| Cursor | copy `SKILL.md` into a `.cursor/rules/` file |
| any other agent | paste `SKILL.md` into your system prompt, or ask it to read the file |

Or clone it:

```bash
git clone https://github.com/k0pman/kpoint-cutoff-convergence.git
```

No agent is required: the Python engine (`scripts/convergence.py`) runs
standalone from the command line as shown above.

## Requirements

- **CASTEP** (command line) or **BIOVIA Materials Studio** with the CASTEP
  module and license
- Python 3.8+ for the command-line engine (stdlib only; ASE is an optional
  fallback for exotic CIF dialects)
- MPI launcher (e.g. `mpirun`, `srun`) for multi-core runs — optional

## Key physics conventions

- Every point is a **single-point** (`task : Energy`) calculation on one fixed,
  relaxed geometry — never re-relax per parameter.
- The metric is ΔE per atom against the largest cut-off / densest k-grid:
  a point is accepted only if it *and every finer point* are within tolerance
  (handles the non-monotonic, shell-like behavior of plane-wave basis
  convergence).
- Default tolerance: **1 meV/atom** (configurable).

See `references/methodology.md` and `SKILL.md` for full details, sweep-range
guidance per material class, and pitfalls.

## License

MIT — see [LICENSE](LICENSE).

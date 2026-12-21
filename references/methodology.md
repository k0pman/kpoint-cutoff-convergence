# Methodology: plane-wave cutoff and k-point convergence

## 1. What is being converged

Total DFT energy depends on two discretisation parameters:

| parameter | CASTEP keyword | unit | discretises |
| --- | --- | --- | --- |
| plane-wave cut-off | `cut_off_energy` | eV | basis set (real space) |
| k-point sampling | `kpoint_mp_grid` / `kpoint_mp_spacing` | integer triple / 1/Å | Brillouin-zone integral |

Both errors must be driven below the tolerance that matters for the physics
you will compute (energy differences, formation energies, elastic constants,
phonons, ...). A single total energy is never the target of a convergence test;
the target is the **error in the quantity of interest**.

## 2. Fixed-geometry rule

Run every point as a **single-point** calculation (`task : Energy`) on one
fixed, relaxed structure.

* Re-relaxing at each cut-off/k-point mixes the relaxation error with the
  discretisation error and can even hide non-convergence (the geometry absorbs
  the basis-set error).
* Procedure: relax once at deliberately tight settings (cut-off at the top of
  the sweep, dense k-grid), then run the convergence sweeps on that relaxed
  cell.
* If forces or stress are the target, run single-point *force/stress* at each
  point (CASTEP prints them in any SCF calculation with `calculate_stress`),
  or repeat the geometry optimization and compare forces/stresses, not
  energies.

## 3. Metric

For each sweep point \(i\), with \(N\) atoms in the cell:

\[
\Delta E_i = \frac{E_i - E_\text{ref}}{N} \times 1000 \quad [\text{meV atom}^{-1}]
\]

where the reference is the finest/largest point in the sweep (largest cut-off,
densest k-grid). The tool also reports the step between consecutive points,
`step = (E_i - E_{i-1})/N`, which is useful for spotting the plateau.

### Acceptance criterion (`_recommend` in `convergence.py`)

Sort the points from coarse to fine. The recommended parameter is the
**smallest** point such that it *and every finer point* satisfy
\(|\Delta E| \le \text{tolerance}\). This is robust to non-monotonic
oscillations, which are common in cut-off convergence because plane waves
enter the basis in shells.

If the recommended point is the coarsest tested point, the sweep did not
bracket the plateau — extend it downward or upward and repeat.

## 4. Tolerances

| quantity | typical production target | note |
| --- | --- | --- |
| total energy | 1 meV/atom | standard; 5 meV/atom for screening |
| forces | 0.01 eV/Å | geometry-related studies |
| stress | 0.05–0.1 GPa | cell-related studies |

The SCF tolerance (`elec_energy_tol`) must be at least ~2 orders of magnitude
tighter than the energy convergence target; `1e-6` eV is a safe default.
Otherwise SCF noise masquerades as cut-off/k-point noise.

## 5. Cut-off sweep

* The needed cut-off is set by the **hardest pseudopotential** in the cell
  (H, first-row elements, 3d transition metals are hard; OTFG ultrasoft
  potentials are softer than norm-conserving).
* CASTEP prints `Derived cutoff energies: C= M= F= E=` per species and
  `Plane wave basis set cut-off = ... eV`; start at or above the largest
  recommended value.
* Sweep in 50–100 eV steps over roughly 0.6×–1.3× the expected production
  value, e.g. 400→1000 eV (H-containing systems often need 800–1200 eV).
* Keep `finite_basis_corr` and the pseudopotential set identical across the
  sweep. For fixed-cell energy differences `finite_basis_corr : 0` is
  acceptable; for stress use `2`.
* If the cell is held fixed (single point), the basis-set error enters only
  through the plane-wave cutoff.

## 6. k-point sweep

* Use a Monkhorst–Pack grid: `kpoint_mp_grid : n1 n2 n3`. For a cubic cell
  `n n n`; for anisotropic cells keep `n_i a_i` roughly equal, i.e. choose
  `n_i ∝ 1/a_i`.
* Equivalent universal control: `kpoint_mp_spacing : s` (1/Å), which
  automatically scales with the reciprocal lattice. Both modes are supported
  by the config (`kpoints.mode: grid|spacing`).
* For a large cell (> ~10 Å) 2×2×2 or 3×3×3 is often already converged; for a
  small cell 8×8×8 or denser is needed. A practical rule: target
  `spacing ≈ 0.02–0.04 1/Å` for production, sweep 0.08 → 0.02 1/Å.
* Metals need **much** denser k-point sampling than insulators because the
  Fermi surface is sharp; always combine with smearing
  (`smearing_width`, `metals_method`) and check that the Fermi energy and the
  total energy are both stable.
* Symmetry reduces the number of irreducible k-points; CASTEP reports
  `MP grid size for SCF calculation is ...` and the number of k-points. The
  timing asymmetry between grids of similar size can be large.
* Keep the grid shift (if any) fixed across the sweep; default Γ-centred is
  fine for convergence testing.

## 7. Spin, magnetism and other settings

* If the production calculation is spin-polarized, the convergence test must
  be spin-polarized too (it changes the basis and the k-point cost).
* Keep the functional, pseudopotentials, smearing, and `nextra_bands` fixed.
* Do not mix results from different CASTEP versions or pseudopotential files.

## 8. Practical cost control

* `run.parallel_jobs` runs independent jobs concurrently; set it to the number
  of jobs your allocation can hold (do not oversubscribe cores inside a job).
* For MPI jobs set `castep_command` to e.g. `mpirun -np 8 castep.mpi` and
  leave `parallel_jobs: 1`.
* A cheap screening sweep (e.g. 100 eV steps, coarse k) can precede the tight
  reported sweep; never report the screening numbers.
* Converging k-points first at a moderate cut-off, then cut-off at the
  converged k-grid is usually cheaper; the tool supports iterating the two
  configs.

## 9. Common failure modes

| symptom | cause |
| --- | --- |
| `Warning: SCF did not converge` | too few `max_scf_cycles`, too tight mixing, metal needs smearing |
| energy jumps between cut-offs | insufficient SCF tolerance or unconverged SCF |
| recommended = smallest tested point | sweep does not reach the plateau; extend range |
| k-point convergence never reached | metal; need denser grid + smearing |
| different reference energies in the two sweeps | sweeps used different fixed parameters; that is expected — each sweep has its own reference |
| `No SPECIES_POT` | structure lacked pseudopotential block; supply `%BLOCK SPECIES_POT` or let CASTEP defaults apply |

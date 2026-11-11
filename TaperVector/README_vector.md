# Vector marching solver for the tapered fiber (second method)

Your scalar files stay untouched. New files (all in the same folder as your tf_*.m files):

| File | Purpose |
|---|---|
| `tfv_operator.m` | full-vector transverse wave operator for one azimuthal harmonic (circular basis A+- = E_rho +- i E_phi) |
| `tfv_propagate.m` | vector marching solver, same arguments/outputs as `tf_propagate` (+ `It`, Poynting outputs) |
| `tfv_emission.m` | emission profile/direction from the vector solver, same output structure as `tf_emission` |
| `tf_emission_method.m` | `opts.method = 'scalar' | 'vector'` switch (for the GUI) |
| `tfv_exact_beta.m` | exact vector modes of a step-index fiber (validation only) |

Quick use:  `E = tf_emission_method(fb, 12, modes, struct('method','vector','dz',0.5));`  then `tf_tissue_mc(E, fb, tis, ...)`.

## What was checked (Octave)
- Operator vs exact hybrid-mode indices of a step-index fiber: mode counts match; |d n_eff| = 5e-5 (dr 0.02) -> 1.3e-5 (dr 0.01)
  at the cladding/water contrast; 20-40x worse with the vector coupling switched off.
- Coupling off: vector solver = scalar solver to 6e-9 at every grid point.
- Straight fiber: Poynting guided power constant (1.00000); radial/axial flux ~1e-4 inside the core.
- NA 0.22, 12 deg: intensity-based emission centroid scalar 0.637 mm vs vector field with the same proxy 0.641 mm.
- True-Poynting emission centroid, vector: 0.763 (dz 1.0) -> 0.707 (0.5) -> 0.696 mm (0.25); scalar ~0.64-0.66. Median emission angle
  vector 6.9-7.3 deg vs scalar 7.4-7.9 deg (coarse grids).

## Not done / limits
- No back-reflection (one-way marching); the term E_z d(ln eps)/dz is neglected (~1 %).
- Not compared with the paper's full-wave results; NA 0.66 fiber not tested; boundary-flux energy balance closes to ~90 % at dz 0.25.
- Run time: ~5-8x the scalar solver (38-60 s vs 5-11 s at dr 0.04, dz 1; 206 s at dz 0.25).

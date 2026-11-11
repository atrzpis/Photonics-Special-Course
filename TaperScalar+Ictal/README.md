# Tapered-fiber light propagation: MATLAB replication of Mach-Batlle et al. (JLT 2022)

Run order:
1. `validate_fig1`   - LP modes, tilted-Gaussian overlaps, geometry numbers (paper Fig. 1 / text)
2. `validate_solver` - flat-fiber constant-envelope test + grid convergence (stand-in for Fig. 2)
3. `validate_elliptic` - marching solver vs exact elliptic envelope solve vs brute-force full-wave (paper Fig. 2d-e analog; short taper only)
4. `run_tapers(true)` - quick sweep of both fibers; `run_tapers(false)` for production grids
5. `run_fieldmap`    - |E| maps near the tip (Figs. 3-4 analog)

## What is the same as the paper
Cylindrical-harmonic reduction, envelope substitution E = E' exp(-i*beta*z) with beta = input-mode
constant (Eq. 5), LP-mode overlap with a tilted Gaussian beam (Eqs. 1-2), same fibers and outputs.

## What is different
- Scalar field (weakly-guiding, Ey component only), not full-vector. One azimuthal solve per mode (n = l).
  Fresnel coefficients T1, T2 = 1. Inaccurate polarisation effects near the sub-wavelength tip.
- Marched forward in z (validate_elliptic quantifies the error of this on a short taper) (wide-angle Pade CN) instead of solving the elliptic 2D problem all at once
  (that needs COMSOL-scale memory for 3 mm tapers). Back-reflections are neglected.
- Single dominant mode per angle (the paper shows this suffices, Fig. 5d). Multi-mode sums not implemented.
- Reference values in tf_reference.m are rough, read by eye. Digitise the figures for real validation.
- Written and checked via an equivalent Python port; the .m files themselves have not been executed.

## Tissue / ictal application
`run_ictal_taper.m` is the tapered-fiber counterpart of `run_ictal_graphs.m` (bsf branch). Chain:
`tf_emission` (where/how much/which direction the taper emits, nw = tissue index) ->
`tf_tissue_mc` (Monte Carlo around the taper; all absorption states from ONE set of photon paths) -> graphs.
`tf_propagate.m` was extended (opt.emission) - the old version is kept as tf_propagate_v1_backup.m.txt.
Main uncertainty: the emission direction (dirModel). Set dirSensitivity = true to see how much it matters.
Model limits: infinite homogeneous tissue (no brain surface), fiber body treated as a photon sink,
scalar single-mode emission, hemoglobin change applied to all tissue (uniform-tissue assumption).

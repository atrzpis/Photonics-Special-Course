# Light propagation in brain tissue: resting vs ictal states (interactive tool)

**Start:** put this whole folder on the MATLAB path, then run `IctalOpticsApp` (MATLAB R2018b or newer;
App-Designer-free, built with `uifigure`). Without the window, the same code runs as
`cfg = tool_defaults(); R = tool_run(cfg); tool_plot(R, {ax1,ax2,ax3,ax4});`. `test_engine.m` runs every combination once.

## What can be run
| Beam | Model | What it is |
|---|---|---|
| Collimated fiber | Beam-spread function | Yona/Berling BSF (`bsf_model`) |
| Collimated fiber | Monte Carlo | Yona MC: pencil beam -> angular convolution -> fiber disk |
| Point source | Beam-spread function | pencil-beam part of the BSF |
| Point source | Monte Carlo | pencil-beam MC; **tick "Fiber-tract anisotropy"** for Pini's tensor MC (time-resolved reflectance, MSD, D, OFA) |
| Tapered fiber | Monte Carlo | emission from the **vector** or **scalar** taper solver -> tissue MC. (The BSF is for a collimated beam, so it is not offered here.) |

States (Tissue tab): baseline and the ictal states of the chosen preset, plus an optional user "custom" state
(change in total hemoglobin %, change in StO2 points). Only mu_a changes between states.
The Tissue tab shows the values in use (preset values at first); edit any of hemoglobin, StO2, mu_a, mu_s, g, n.

## Cautions (read these)
- **BSF "as published"** down-weights the scattered cone by (1 - cos theta_div); this reproduces Yona/Berling but is a
  normalization inconsistency (see earlier discussion). "Unit-normalized" is offered under Advanced.
- **Monte Carlo noise** ~ 1/sqrt(N). Percent-level differences between states are not resolved at the default 2e5 photons;
  use the BSF (collimated) or the tapered MC (all states share one set of photon paths, so those differences are smooth).
- **Tapered fiber:** the emission direction is the main uncertainty (near-field changes differ up to ~2.6x between direction
  models). Use dz <= 0.5 um with the vector solver. Keep the tissue domain radius >= 3000 um.
- **Ictal states** come from few sources; the human ictal state uses placeholder magnitudes; no postictal state is defined.
  Hemoglobin changes are applied to the whole tissue (no focus/surround geometry).
- **Absorption mode:** "measured mu_a + hemoglobin change" only works at the preset's wavelength; at other wavelengths the tool
  switches to "hemoglobin only", which is a lower bound unless you add a background mu_a.
- **Anisotropy** is only available for the point source with Monte Carlo (semi-infinite medium, normal incidence, n_ext = 1).

## Testing status
The engine (`tool_run`) and plot layer were run for every combination in Octave. The window code was exercised with stand-in
widgets (callbacks, configuration, run), NOT in a real MATLAB figure: layout details and widget behaviour may need small fixes.

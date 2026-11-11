function P = tissue_presets()
% TISSUE_PRESETS  Library of baseline tissues and hemoglobin-driven state modifiers.
%
%   P = tissue_presets();      % struct array, one element per tissue
%   P(1).states{2}             % one state of the first tissue
%
% Each tissue stores a BASELINE (optical properties, hemoglobin) and a list of
% STATES. A state changes only hemoglobin:  dHbT_frac (fractional change of total
% hemoglobin) and dStO2 (absolute change of saturation, fraction). Absorption is
% then   mua_state = mua_ref + [ hb_mu_a(state) - hb_mu_a(baseline) ]
% (see preset_model_params). Scattering is NOT changed by any state.
%
% Evidence levels used in the states:
%   'quantified'      value reported in a published source
%   'direction_only'  only the direction of change is published; the magnitude
%                     here is a PLACEHOLDER chosen by us and must be replaced
%
% Units: mm^-1 for coefficients, micromolar for hemoglobin (tetramer basis unless
% the note says otherwise), StO2 as a fraction. Every value carries a source note.

k = 0;

%% 1. Mouse/rodent cortex, blue light (Yona et al. 2016)
k = k + 1;
P(k).id = 'mouse_cortex_473';
P(k).name = 'Mouse cortex, healthy (473 nm, Yona et al.)';
P(k).species = 'mouse';   P(k).region = 'neocortex';
P(k).lambda_ref = 473;                  % nm
P(k).mua_ref = 0.06;                    % mm^-1
P(k).mua_note = ['Yona et al. Fig. 3 used 0.6 cm^-1 (human gray matter, Yaroslavsky 2002) ' ...
                 'because no better value existed; the cortex fit itself reports no mu_a.'];
P(k).mus = 21.1;                        % mm^-1  (211 cm^-1)
P(k).mus_prime = [];
P(k).g = 0.86;   P(k).n = 1.36;
P(k).mus_tensor = [];
P(k).HbT = 100;  P(k).StO2 = 0.60;
P(k).hb_note = ['Assumed, not measured: rodent intrinsic optical imaging studies conventionally ' ...
                'assume 100 uM total hemoglobin and 50-70% saturation (e.g. Berwick et al. 2002). ' ...
                'The concentration basis of that convention is not stated in the sources retrieved.'];
P(k).source = 'Yona et al. 2016 (eNeuro) Table 1; baselines per rodent IOS convention';
P(k).states = common_states();

%% 2. Brain at 628 nm (value used by Zhang et al. 2025)
k = k + 1;
P(k).id = 'brain_628';
P(k).name = 'Brain, 628 nm (Zhang et al. reference values)';
P(k).species = 'unspecified (Zhang ref. 58)';  P(k).region = 'brain';
P(k).lambda_ref = 628;
P(k).mua_ref = 0.064;
P(k).mua_note = 'Zhang et al. 2025, quoting van der Zee et al. 1993';
P(k).mus = [];
P(k).mus_prime = 2.9;                   % mm^-1 (reduced); g must be supplied by the user
P(k).g = NaN;   P(k).n = 1.36;
P(k).mus_tensor = [];
P(k).HbT = 57.4;  P(k).StO2 = 0.58;
P(k).hb_note = ['Human adult cerebral time-domain NIRS cohort (57.4 +- 15.8 uM, 58 +- 4.2%); ' ...
                'species may not match the mu_a source. Published adult ranges: 42-77 uM (several studies), ' ...
                '82 +- 14 uM and 56 +- 10% (frequency-domain, two-layer fit).'];
P(k).source = 'Zhang et al. 2025 (PNAS); hemoglobin baseline from human NIRS cohort studies';
P(k).states = common_states();

%% 3. Human cortex, hemoglobin baseline only
k = k + 1;
P(k).id = 'human_cortex_nirs';
P(k).name = 'Human adult cortex (NIRS reference hemoglobin)';
P(k).species = 'human';   P(k).region = 'cerebral cortex';
P(k).lambda_ref = [];
P(k).mua_ref = NaN;
P(k).mua_note = 'No tissue mu_a at a reference wavelength in this preset: use mode ''hemoglobin_only''.';
P(k).mus = [];   P(k).mus_prime = [];   P(k).g = NaN;   P(k).n = 1.36;
P(k).mus_tensor = [];
P(k).HbT = 57.4;  P(k).StO2 = 0.58;
P(k).hb_note = 'Time-domain NIRS cohort, global values 57.4 +- 15.8 uM, StO2 58 +- 4.2%.';
P(k).source = 'Cerebral TD-NIRS reproducibility study (PMC5695946)';
P(k).states = common_states();

%% 4. Human white matter, anisotropic (Pini et al. 2025)
k = k + 1;
P(k).id = 'human_wm_820';
P(k).name = 'Human white matter, ex vivo (820 nm, Pini et al., anisotropic)';
P(k).species = 'human (formalin-fixed)';  P(k).region = 'white matter (pericalcarine)';
P(k).lambda_ref = 820;
P(k).mua_ref = 0.022;
P(k).mua_note = 'Fitted absorption, Pini et al. 2025 (0.022 +- 0.008 mm^-1)';
g = 0.97;
P(k).mus = [];   P(k).mus_prime = [];   P(k).g = g;   P(k).n = 1.39;
P(k).mus_tensor = [4.3 3.0 4.3] / (1 - g);   % mm^-1, [x y z], y parallel to fibers (our conversion)
P(k).HbT = NaN;   P(k).StO2 = NaN;
P(k).hb_note = 'Fixed ex vivo tissue: hemoglobin states do not apply.';
P(k).source = 'Pini et al. 2025 (bioRxiv): effective reduced coefficients 4.3 / 3.0 mm^-1, g = 0.97';
P(k).states = { make_state('baseline', 0, 0, 'baseline', 'baseline') };
end

function S = common_states()
S = { ...
  make_state('baseline', 0, 0, 'baseline', 'baseline'), ...
  make_state('ictal focus, rat cortex', +0.072, 0, 'quantified', ...
      ['Zhao et al. J Neurosci 2009: Hbt +7.2 +- 1.5% in the focus within ~0.8 s of onset. ' ...
       'Saturation change not quantified in the retrieved source (set to 0; adjust).']), ...
  make_state('ictal surround, rat cortex', -0.012, 0, 'quantified', ...
      'Zhao et al. J Neurosci 2009: Hbt -1.2 +- 1.8% in the surround, starting ~7 s after onset.'), ...
  make_state('ictal, human cortex (placeholder magnitude)', +0.10, +0.05, 'direction_only', ...
      ['Kassab et al. 2025 / human fNIRS: HbO and HbT increase, HbR decreases in most short seizures. ' ...
       'Magnitudes are PLACEHOLDERS (+10% HbT, +5 points StO2); the source gives directions only here.']) ...
  };
end

function s = make_state(name, dHbT, dStO2, evidence, note)
s = struct('name', name, 'dHbT_frac', dHbT, 'dStO2', dStO2, 'evidence', evidence, 'note', note);
end
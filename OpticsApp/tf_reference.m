function ref = tf_reference()
% Reference values from the paper for validation.
% >>> The numbers below are ROUGH values read by eye from Figs. 5b and 6 (about +/-10%).
% >>> For a real validation, digitise the curves (e.g. WebPlotDigitizer) and paste them
% >>> into the 'digitised' fields: theta (deg), centroid (mm), fed (um).
ref.fiber(1).anchor_theta    = 12;   ref.fiber(1).anchor_centroid_num = 0.60;   % Fig 6a, numerical
ref.fiber(1).anchor_centroid_exp = 0.77;                                         % Fig 6a, experiment
ref.fiber(1).anchor_fed      = 27;                                               % Fig 5b
ref.fiber(2).anchor_theta    = 30;   ref.fiber(2).anchor_centroid_num = 1.75;   % Fig 6b, numerical
ref.fiber(2).anchor_centroid_exp = 1.60;                                         % Fig 6b, experiment
ref.fiber(2).anchor_fed      = 127;                                              % Fig 5b
for k = 1:2
    ref.fiber(k).digitised = struct('theta',[],'centroid_num',[],'centroid_exp',[],'fed',[]);
end
ref.notes = 'Paper also states centroid ~0 mm at 0 deg for NA0.22 (numerical); both metrics grow ~linearly with angle.';
end

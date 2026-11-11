function fb = tf_fibers(which)
% Fiber parameter sets from Mach-Batlle et al., J. Lightwave Technol. 40(1), 2022.
% Lengths in micrometres. psi = FULL taper angle (applied to the cladding).
switch which
    case 1   % NA = 0.22 fiber
        fb = struct('name','NA0.22','n1',1.464,'n2',1.447,'a',50,'b',125,'psi',2.2);
    case 2   % NA = 0.66 fiber
        fb = struct('name','NA0.66','n1',1.63,'n2',1.49,'a',200,'b',230,'psi',3.7);
    otherwise
        error('which must be 1 or 2');
end
fb.dT  = 0.5;      % tip diameter (um)
fb.nw  = 1.33;     % surrounding water
fb.lam = 0.473;    % wavelength (um)
fb.NA  = sqrt(fb.n1^2 - fb.n2^2);
fb.LT  = (fb.b/2 - fb.dT/2) / tand(fb.psi/2);   % taper length (um)
end

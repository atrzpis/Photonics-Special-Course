function E = tf_emission_method(fb, theta_deg, modes, opts)
% TF_EMISSION_METHOD  One entry point for both solvers (for the GUI).
%
%   E = tf_emission_method(fb, theta_deg, modes, opts)
%   opts.method = 'scalar' (default)  -> tf_emission  (scalar, marching; fast)
%                 'vector'            -> tfv_emission (full-vector marching; about 5-8x slower)
% All other opts fields are passed on. The output structure E is identical for both methods
% (E.method records which was used), so tf_tissue_mc works with either.
% Use dz <= 0.5 um with the vector method: at dz = 1 um the emission position drifts by ~10 %.
if nargin < 4, opts = struct(); end
method = 'scalar';
if isfield(opts, 'method'), method = opts.method; end
switch method
    case 'scalar'
        E = tf_emission(fb, theta_deg, modes, opts);  E.method = 'scalar';
    case 'vector'
        E = tfv_emission(fb, theta_deg, modes, opts);
    otherwise
        error('tf_emission_method: opts.method must be ''scalar'' or ''vector''');
end
end

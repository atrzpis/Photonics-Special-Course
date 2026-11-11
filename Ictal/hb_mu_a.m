function [mua, parts] = hb_mu_a(lambda_nm, HbT_uM, StO2, opts)
% HB_MU_A  Absorption coefficient of hemoglobin at any wavelength.
%
%   mua = hb_mu_a(lambda_nm, HbT_uM, StO2)
%   [mua, parts] = hb_mu_a(660, 7.9, 0.7)
%
% Implements Zhang et al. (PNAS 2025) Eq. 25 for an arbitrary wavelength:
%   mua = ln(10) * [ eps_HbO2(lambda) * HbT*StO2 + eps_Hb(lambda) * HbT*(1-StO2) ]
% with eps from Prahl's compilation (hemoglobin_extinction_prahl.csv, 250-1000 nm,
% 2 nm grid, linear interpolation between grid points).
%
% Inputs
%   lambda_nm  wavelength(s) in nm (250-1000)
%   HbT_uM     total hemoglobin concentration [micromolar]
%   StO2       oxygen saturation as a FRACTION (0-1)
%   opts.basis 'tetramer' (default): HbT is per mole of 64,500 g/mol hemoglobin,
%                  the convention of Prahl's epsilon (and of Zhang et al.)
%              'heme': HbT is per mole of heme (4x the tetramer number); the
%                  value is divided by 4 before use.
% Output
%   mua        absorption coefficient [mm^-1]
%   parts      struct with the HbO2 and Hb contributions [mm^-1]
%
% Units: eps [cm^-1 M^-1], C [uM]  ->  mua[mm^-1] = ln(10)*eps*C*1e-6/10.
% Convention warning: published concentrations are not always on the tetramer
% basis. Check the source before combining it with these epsilons.

if nargin < 4, opts = struct(); end
if ~isfield(opts, 'basis'), opts.basis = 'tetramer'; end

persistent T
if isempty(T)
    here = fileparts(mfilename('fullpath'));
    f = fullfile(here, 'hemoglobin_extinction_prahl.csv');
    if exist(f, 'file') ~= 2
        f = which('hemoglobin_extinction_prahl.csv');
    end
    if isempty(f), error('hb_mu_a: hemoglobin_extinction_prahl.csv not found on the path'); end
    T = dlmread(f, ',', 1, 0);          % skip the header line
end

if any(lambda_nm(:) < T(1,1) | lambda_nm(:) > T(end,1))
    error('hb_mu_a: wavelength outside the table range (%g-%g nm)', T(1,1), T(end,1));
end
if any(StO2(:) < 0 | StO2(:) > 1)
    error('hb_mu_a: StO2 must be a fraction between 0 and 1');
end

switch opts.basis
    case 'tetramer', scale = 1;
    case 'heme',     scale = 0.25;
    otherwise, error('hb_mu_a: basis must be ''tetramer'' or ''heme''');
end

epsO = interp1(T(:,1), T(:,2), lambda_nm, 'linear');   % cm^-1 M^-1
epsH = interp1(T(:,1), T(:,3), lambda_nm, 'linear');
C = scale * HbT_uM;
k = log(10) * 1e-6 / 10;                                % -> mm^-1
parts.HbO2 = k * epsO .* (C .* StO2);
parts.Hb   = k * epsH .* (C .* (1 - StO2));
mua = parts.HbO2 + parts.Hb;
end
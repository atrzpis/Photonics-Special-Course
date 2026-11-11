function P = tfv_operator(e, e0, n, rho, dr, k0, coupling)
% TFV_OPERATOR  Full-vector transverse wave operator for ONE azimuthal harmonic n.
%
%   P = tfv_operator(e, e0, n, rho, dr, k0, coupling)
%
% Equation solved for the envelope (E = u exp(-i*beta*z)):   u_zz - 2 i beta u_z + (P - beta^2) u = 0
% with  P u = [ vector Laplacian + grad(E_t . grad ln eps) + k0^2 eps ] u,  the transverse part of
%   del^2 E + del( E . del ln eps ) + k0^2 eps E = 0          (exact for non-magnetic media;
% the term E_z * d(ln eps)/dz is neglected: it is smaller than the kept terms by roughly
% tan(psi/2) * E_z/E_rho, about 1 % for the tapers of the paper).
%
% Unknowns, per radial cell i, in the CIRCULAR basis  A_+ = E_rho + i E_phi,  A_- = E_rho - i E_phi
% (fields ~ exp(i n phi)); they are interleaved: index 2i-1 = A_+(i), index 2i = A_-(i).
% In this basis the vector Laplacian is DIAGONAL: A_+ has azimuthal order n+1, A_- order n-1, so the
% operator is regular on the axis and reduces exactly to two scalar radial operators when the
% permittivity is uniform. Polarization coupling enters only through g = d(ln eps)/d rho:
%     (d_rho - s n/rho) [ g E_rho ],   E_rho = (A_+ + A_-)/2,   s = +1 for A_+ and -1 for A_-.
%
% Inputs: e   complex permittivity per cell (includes the absorber)
%         e0  REAL permittivity per cell, used for g = d ln(eps)/d rho (no absorber)
%         n   azimuthal harmonic;  rho  cell centres (um);  dr (um);  k0 (1/um)
%         coupling  false switches the polarization coupling off (scalar limit; for tests)
N = numel(rho);
rp = rho + dr/2;  rm = rho - dr/2;
cu = rp./(rho*dr^2);  cl = rm./(rho*dr^2);  cc = -(rp + rm)./(rho*dr^2);
m = [n + 1, n - 1];
ii = [];  jj = [];  vv = [];
for s = 1:2
    row = 2*(1:N)' - 2 + s;
    ii = [ii; row;           row(1:N-1); row(2:N)];                          %#ok<AGROW>
    jj = [jj; row;           row(2:N);   row(1:N-1)];                        %#ok<AGROW>
    vv = [vv; cc - m(s)^2./rho.^2 + k0^2*e; cu(1:N-1); cl(2:N)];             %#ok<AGROW>
end
if coupling
    lg = log(e0(:));
    af = zeros(N+1, 1);                         % af(i+1) = a_i = g_{i+1/2}/2 ; a_0 = a_N = 0
    af(2:N) = 0.5*(lg(2:N) - lg(1:N-1))/dr;
    ai  = af(2:N+1);                            % a_i,   i = 1..N
    aim = af(1:N);                              % a_{i-1}
    for s = 1:2
        sn = (3 - 2*s)*n;                       % s = +1 -> +n, s = -1 -> -n
        cup = ai/dr - sn*ai./(2*rho);                         % acts on E_{i+1}
        cdi = (ai - aim)/dr - sn*(ai + aim)./(2*rho);         % acts on E_i
        cdn = -aim/dr - sn*aim./(2*rho);                      % acts on E_{i-1}
        row = 2*(1:N)' - 2 + s;
        for t = 1:2                                           % E = (A_+ + A_-)/2
            ii = [ii; row;                row(1:N-1);             row(2:N)];            %#ok<AGROW>
            jj = [jj; 2*(1:N)'-2+t;       2*(2:N)'-2+t;           2*(1:N-1)'-2+t];      %#ok<AGROW>
            vv = [vv; 0.5*cdi;            0.5*cup(1:N-1);         0.5*cdn(2:N)];        %#ok<AGROW>
        end
    end
end
P = sparse(ii, jj, vv, 2*N, 2*N);
end

function [zs, rho, U, ndof] = tf_elliptic(fb, l, u, L, dr, dz, bref, pad, absw, absz)
% Full elliptic (two-way) scalar solve of the envelope equation (paper Eq. 5, scalar):
%   u_zz - 2 i bref u_z + [d_rr + d_r/r - l^2/r^2 + k0^2 eps - bref^2] u = 0
% bref = beta_lm -> envelope method;  bref = 0 -> brute-force "full-wave" solve (E itself).
% Input port at z=0 (absorbs the reflected input mode), absorbing layers at rho_max and z_end.
% Intended for SHORT tapers only (this is a sparse 2-D solve over the whole domain).
k0 = 2*pi/fb.lam; ac = fb.a/2;
beta = sqrt(k0^2*fb.n1^2 - (u/ac)^2);
rab = fb.b/2 + pad; rmax = rab + absw;
N = round(rmax/dr); rho = ((1:N)' - 0.5)*dr;
Nz = round((L + absz)/dz); zs = (0:Nz-1)'*dz;
sigr = 1.5*((rho - rab)/absw).^2 .* (rho > rab);
rp = rho + dr/2; rm = rho - dr/2;
Lr = spdiags([[rm(2:end)./(rho(2:end)*dr^2); 0], -(rp+rm)./(rho*dr^2) - l^2./rho.^2, ...
              [0; rp(1:end-1)./(rho(1:end-1)*dr^2)]], -1:1, N, N);
% NOTE: spdiags places the sub/super-diagonal entries of columns 1 and 3 shifted by one row.
psi0 = tf_lp_profile(fb, l, u, rho); psi0 = psi0/sqrt(sum(psi0.^2.*rho)*dr);
cp = 1/dz^2 - 1i*bref/dz; cm = 1/dz^2 + 1i*bref/dz;
I = speye(N); blocks = cell(Nz,1); rhs = zeros(Nz*N,1);
for j = 1:Nz
    z = zs(j);
    e = tf_eps(fb, min(z, L), rho, dr) - 1i*sigr;
    if z > L, e = e - 1i*1.5*((z - L)/absz)^2; end
    D = Lr + spdiags(-2/dz^2 + k0^2*e - bref^2, 0, N, N);
    if j == 1                                   % port boundary (ghost-node elimination)
        D = D - 2*dz*cm*1i*(bref + beta)*I;
        rhs(1:N) = -4*dz*1i*beta*cm*psi0;
    end
    blocks{j} = D;
end
A = blkdiag(blocks{:});
A = A + kron(spdiags(cp*ones(Nz,1), 1, Nz, Nz), I) + kron(spdiags(cm*ones(Nz,1), -1, Nz, Nz), I);
A(1:N, N+1:2*N) = A(1:N, N+1:2*N) + cm*I;       % u_1 coefficient at the port row: cp + cm
x = A \ rhs;
U = reshape(x, N, Nz).';                        % U(j,:) = u(rho) at z = zs(j)
ndof = Nz*N;
end

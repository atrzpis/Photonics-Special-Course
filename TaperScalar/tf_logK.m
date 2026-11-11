function y = tf_logK(nu, x)
% log of the modified Bessel function K_nu(x), safe for very large nu.
if nu < 30
    y = log(besselk(nu, x, 1)) - x;
else   % Debye uniform asymptotic expansion (2 terms)
    z = x ./ nu; s = sqrt(1 + z.^2); eta = s + log(z ./ (1 + s)); t = 1 ./ s;
    u1 = (3*t - 5*t.^3) / 24;
    y = 0.5*log(pi/(2*nu)) - nu*eta - 0.5*log(s) + log(1 - u1/nu);
end
end

function P6_beam
% AMCS 504L Lab Project - Problem 6: Deflection of a uniformly loaded beam
% w'' = (S/EI) w + q x (x - l)/(2EI), w(0) = w(l) = 0.  Self-contained.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

l = 180; EI = 2.9e7*800; S = 5000; q = 200/12;     % inches, pounds (200 lb/ft)
r = @(x, q) q*x.*(x - l)/(2*EI);

%% (b) exact solution: w = c1 e^{ax} + c2 e^{-ax} + b x(x-l) + c
a = sqrt(S/EI); bb = -q/(2*S); cc = -q*EI/S^2;
c1 = -cc*(1 - exp(-a*l))/(exp(a*l) - exp(-a*l)); c2 = -cc - c1;
wex = @(x) beam_stable(x, a, l, cc);              % same function, no cancellation (see (d))
fprintf('a = %.6e, b = %.6e, c = %.6e\n', a, bb, cc);
fprintf('c1 = %.6e, c2 = %.6e\n', c1, c2);

%% (a) linear FD every 6 in
[x6, w6] = lin_fd(S/EI, @(x) r(x, q), l, 30);
fprintf('\n(a)   x      w_FD (in)        w_exact (in)     error\n');
for i = 1:16                                      % symmetric about x = 90
    fprintf('   %4.0f  %15.10f  %15.10f  %9.2e\n', x6(i), w6(i), wex(x6(i)), abs(w6(i) - wex(x6(i))));
end
figure; xf = linspace(0, l, 400);
plot(xf, wex(xf), 'k-', x6, w6, 'ro', 'LineWidth', 1.3); grid on; set(gca, 'YDir', 'reverse');
xlabel('x (in)'); ylabel('w (in)'); legend('exact', 'FD, h = 6 in', 'Location', 'eastoutside');
title('Beam deflection (plotted downward)');
print('-dpng', '-r150', fullfile(figdir, 'P6_deflection.png'));

%% (b) errors for h = 6, 3, 1.5
% max norm (as in the lab code) and discrete L2 norm sqrt(h*sum(e.^2))
fprintf('\n(b)   h    max error   ratio   L2 error    ratio\n'); e0 = NaN; E0 = NaN;
for h = [6 3 1.5]
    [xh, wh] = lin_fd(S/EI, @(x) r(x, q), l, round(l/h));
    e = max(abs(wh - wex(xh))); E = sqrt(h*sum((wh - wex(xh)).^2));
    fprintf('   %4.1f  %10.4e  %5.2f  %10.4e  %5.2f\n', h, e, e0/e, E, E0/E); e0 = e; E0 = E;
end

%% (c) exact curvature w'' = (1 + w'^2)^{3/2} [(S/EI) w + r(x)], Newton, h = 6
fprintf('\n(c)\n');
for qq = [q, 1000*q]
    f   = @(x, w, wp) (1 + wp.^2).^1.5 .* (S/EI*w + r(x, qq));
    fy  = @(x, w, wp) (1 + wp.^2).^1.5 * S/EI;
    fyp = @(x, w, wp) 3*wp.*sqrt(1 + wp.^2) .* (S/EI*w + r(x, qq));
    [xn, wn, iters] = nonlin_fd(f, fy, fyp, l, 30, zeros(31, 1), 1e-12);
    [~, wl] = lin_fd(S/EI, @(x) r(x, qq), l, 30);
    fprintf('    q = %g lb/ft: %d Newton iterations, max |w_nonlin - w_lin| = %.4e in\n', ...
            qq*12, iters, max(abs(wn - wl)));
    fprintf('        w(90): linear %.6f, nonlinear %.6f\n', wl(16), wn(16));
end
figure;
plot(xn, wl, 'b-o', xn, wn, 'r-s', 'LineWidth', 1.2); grid on; set(gca, 'YDir', 'reverse');
xlabel('x (in)'); ylabel('w (in)'); legend('linear (small slope)', 'exact curvature', 'Location', 'eastoutside');
title('Load x 1000: linear vs nonlinear curvature model');
print('-dpng', '-r150', fullfile(figdir, 'P6_nonlinear_load1000.png'));

%% (d) round c1, c2, c to six significant figures
sig6 = @(v) str2double(sprintf('%.5e', v));
wr  = @(x) sig6(c1)*exp(a*x) + sig6(c2)*exp(-a*x) + bb*x.*(x - l) + sig6(cc);
wch = @(x) sig6(cc)*(1 - cosh(a*(x - l/2))/cosh(a*l/2)) + bb*x.*(x - l);
wst = @(x) beam_stable(x, a, l, sig6(cc));
fprintf('\n(d)   x     exact        original     cosh form    stable form   (six-figure constants)\n');
for x = 0:30:180
    fprintf('   %4d  %11.8f  %11.8f  %11.8f  %11.8f\n', x, wex(x), wr(x), wch(x), wst(x));
end
xx = 0:1.5:l;
fprintf('    max errors: %.3e  %.3e  %.3e\n', max(abs(wr(xx) - wex(xx))), max(abs(wch(xx) - wex(xx))), max(abs(wst(xx) - wex(xx))));
fprintf('    terms at x = 90: %.4e %.4e %.4e %.4e, sum %.4e\n', c1*exp(a*90), c2*exp(-a*90), bb*90*(90 - l), cc, wex(90));
figure; plot(xx, wex(xx), 'k-', xx, wr(xx), 'r--', 'LineWidth', 1.3); grid on;
xlabel('x (in)'); ylabel('w (in)'); legend('exact', 'six-figure c_1, c_2, c', 'Location', 'eastoutside');
title('Effect of rounding c_1, c_2, c to six significant figures');
print('-dpng', '-r150', fullfile(figdir, 'P6_rounding.png'));
end

%% ===================== local functions =====================
function w = beam_stable(x, a, l, c)
% w = c[g(U) - g(u) - (U^2 - u^2)(cosh U - 1)/2]/cosh U, u = a(x - l/2), U = al/2,
% g(z) = cosh z - 1 - z^2/2. All terms are O(U^4): no cancellation.
u = a*(x - l/2); U = a*l/2;
w = c*(g(U) - g(u) - (U^2 - u.^2)*(g(U) + U^2/2)/2)/cosh(U);
end

function v = g(z)
% cosh z - 1 - z^2/2 from its Taylor series (z is small)
v = zeros(size(z)); term = z.^2/2;
for n = 2:15
    term = term .* z.^2/((2*n - 1)*(2*n)); v = v + term;
end
end

function [x, w] = lin_fd(qc, r, l, N)
% Linear FD for w'' = qc*w + r(x), w(0) = w(l) = 0 (p = 0)
h = l/N; x = (0:N)'*h;
main = (2 + h^2*qc)*ones(N-1, 1); off = -ones(N-1, 1);
w = [0; crout(off, main, off, -h^2*r(x(2:N))); 0];
end

function [x, w, k] = nonlin_fd(f, fy, fyp, l, N, w, TOL)
% Nonlinear FD + Newton (Alg. 11.4) for w'' = f(x, w, w'), w(0) = w(l) = 0
h = l/N; x = (0:N)'*h;
for k = 1:50
    xi = x(2:N); wi = w(2:N); t = (w(3:N+1) - w(1:N-1))/(2*h);
    F = -w(1:N-1) + 2*wi - w(3:N+1) + h^2*f(xi, wi, t);
    v = crout(-1 - h/2*fyp(xi, wi, t), 2 + h^2*fy(xi, wi, t), -1 + h/2*fyp(xi, wi, t), -F);
    w(2:N) = w(2:N) + v;
    if norm(v, Inf) < TOL, return; end
end
end

function x = crout(lo, main, up, d)
% Tridiagonal solve by Crout factorization (lab code)
n = length(main); l = zeros(n,1); u = zeros(n,1); z = zeros(n,1); x = zeros(n,1);
l(1) = main(1); u(1) = up(1)/l(1); z(1) = d(1)/l(1);
for i = 2:n
    l(i) = main(i) - lo(i)*u(i-1);
    if i < n, u(i) = up(i)/l(i); end
    z(i) = (d(i) - lo(i)*z(i-1))/l(i);
end
x(n) = z(n);
for i = n-1:-1:1, x(i) = z(i) - u(i)*x(i+1); end
end

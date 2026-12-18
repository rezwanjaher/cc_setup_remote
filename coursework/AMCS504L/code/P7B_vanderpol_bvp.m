function P7B_vanderpol_bvp
% AMCS 504L Lab Project - Problem 7, Part B: nonlinear BVP (finite differences + Newton)
% Self-contained: all helper functions are at the end of this file.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

%% Part B (c) y'' = mu (y^2 - 1) y' - y, y(0) = 0, y(2) = 2: nonlinear FD + Newton
mu = 0.5; N = 10;
f   = @(t, y, yp) mu*(y.^2 - 1).*yp - y;
fy  = @(t, y, yp) 2*mu*y.*yp - 1;
fyp = @(t, y, yp) mu*(y.^2 - 1);
t = linspace(0, 2, N+1)';
[w1, k1, ok1] = nonlin_fd(f, fy, fyp, N, t, 1e-10);                 % start y = t
[w2, k2, ok2] = nonlin_fd(f, fy, fyp, N, -5*ones(N+1, 1), 1e-10);   % start y = -5
fprintf('\n(c) start y = t : converged = %d in %d iterations\n', ok1, k1);
fprintf('    start y = -5: converged = %d in %d iterations\n', ok2, k2);
fprintf('     t    start y = t    start y = -5\n');
for i = 2:N, fprintf('    %3.1f  %12.8f  %10.4f\n', t(i), w1(i), w2(i)); end
% Burden & Faires (Sec. 11.4): the discrete system has a unique solution if
% h < 2/L, L = max|f_y'|. Evaluate L (and min f_y) on each computed solution.
[L1, m1] = check_L(fy, fyp, t, w1); [L2, m2] = check_L(fy, fyp, t, w2);
fprintf('    h = 0.2, start y = t : L = %7.3f, 2/L = %.4f, min f_y = %8.3f\n', L1, 2/L1, m1);
fprintf('    h = 0.2, start y = -5: L = %7.3f, 2/L = %.4f, min f_y = %8.3f\n', L2, 2/L2, m2);
% Is the y = -5 answer real? Same start on finer grids:
for NN = [20 40 80]
    [ww, kk] = nonlin_fd(f, fy, fyp, NN, -5*ones(NN+1, 1), 1e-10);
    LL = check_L(fy, fyp, linspace(0, 2, NN+1)', ww);
    fprintf('    start -5, h = %.4f: %d iterations, y(1) = %8.5f, L = %7.3f, 2/L = %.4f\n', ...
            2/NN, kk, ww(NN/2 + 1), LL, 2/LL);
end
% Check by shooting: find s = y'(0) with y(2) = 2 (secant method, RKF45)
F = @(t, y) [y(2), f(t, y(1), y(2))];
yend = @(s) shoot(F, s);
s0 = w1(2)/0.2; s1 = 1.02*s0;
for it = 1:30
    s2 = s1 - (yend(s1) - 2)*(s1 - s0)/(yend(s1) - yend(s0)); s0 = s1; s1 = s2;
    if abs(s1 - s0) < 1e-12, break; end
end
fprintf('    shooting: y''(0) = %.10f;  y(1) shooting = %.8f vs FD %.8f\n', s1, shoot(F, s1, 1), w1(6));

figure;
plot(t, w1, 'ro-', t, w2, 'bs--', 'LineWidth', 1.2); grid on; xlabel('t'); ylabel('y(t)');
legend('start y = t', 'start y = -5 (spurious)', 'Location', 'eastoutside');
title('Part B: nonlinear FD, h = 0.2');
print('-dpng', '-r150', fullfile(figdir, 'P7B_bvp.png'));
end

%% ===================== local functions =====================
function [w, k, ok] = nonlin_fd(f, fy, fyp, N, w, TOL)
% Nonlinear FD + Newton (Alg. 11.4) on [0, 2], y(0) = 0, y(2) = 2
h = 2/N; x = (0:N)'*h; w(1) = 0; w(N+1) = 2; ok = false;
for k = 1:100
    xi = x(2:N); wi = w(2:N); t = (w(3:N+1) - w(1:N-1))/(2*h);
    F = -w(1:N-1) + 2*wi - w(3:N+1) + h^2*f(xi, wi, t);
    v = crout(-1 - h/2*fyp(xi, wi, t), 2 + h^2*fy(xi, wi, t), -1 + h/2*fyp(xi, wi, t), -F);
    w(2:N) = w(2:N) + v;
    if norm(v, Inf) < TOL, ok = true; return; end
end
end

function [L, fymin] = check_L(fy, fyp, x, w)
% L = max |f_y'| and min f_y over the interior grid points of solution w
N = length(x) - 1; h = x(2) - x(1);
t = (w(3:N+1) - w(1:N-1))/(2*h);
L = max(abs(fyp(x(2:N), w(2:N), t)));
fymin = min(fy(x(2:N), w(2:N), t));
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

function y = shoot(F, s, tq)
% y(tq) (default tq = 2) for y(0) = 0, y'(0) = s
if nargin < 3, tq = 2; end
[~, Y] = rkf45(F, [0 tq], [0 s], 1e-12, 0.01); y = Y(end, 1);
end

function [T, Y] = rkf45(f, tspan, y, tol, h)
% RKF45 with the lab-code controller
t = tspan(1); T = t; Y = y;
while t < tspan(2)
    h = min(h, tspan(2) - t);
    [y4, y5] = fehlberg(f, t, y, h); E = max(abs(y5 - y4));
    if E <= tol
        t = t + h; y = y5; T = [T; t]; Y = [Y; y];
    end
    h = h * max(0.1, min(0.84*(tol/E)^(1/4), 4));
end
end

function [y4, y5] = fehlberg(f, t, y, h)
k1 = f(t, y);
k2 = f(t + h/4, y + h*k1/4);
k3 = f(t + 3*h/8, y + h*(3*k1 + 9*k2)/32);
k4 = f(t + 12*h/13, y + h*(1932*k1 - 7200*k2 + 7296*k3)/2197);
k5 = f(t + h, y + h*(439/216*k1 - 8*k2 + 3680/513*k3 - 845/4104*k4));
k6 = f(t + h/2, y + h*(-8/27*k1 + 2*k2 - 3544/2565*k3 + 1859/4104*k4 - 11/40*k5));
y4 = y + h*(25/216*k1 + 1408/2565*k3 + 2197/4104*k4 - k5/5);
y5 = y + h*(16/135*k1 + 6656/12825*k3 + 28561/56430*k4 - 9/50*k5 + 2/55*k6);
end

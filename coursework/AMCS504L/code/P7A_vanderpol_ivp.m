function P7A_vanderpol_ivp
% AMCS 504L Lab Project - Problem 7, Part A: Van der Pol oscillator (RKF45)
% Self-contained: all helper functions are at the end of this file.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

%% Part A (a) RKF45 on [0, 40], tol = 1e-8, h0 = 0.1
mus = [0 0.5 4]; cols = {'b-', 'r-', 'k-'};
fprintf('(a)  mu   steps   x(40)         x(40), tol 1e-10\n');
figure(1);
for i = 1:3
    mu = mus(i);
    f = @(t, y) [y(2), mu*(1 - y(1)^2)*y(2) - y(1)];
    [T, Y] = rkf45(f, [0 40], [0.5 0], 1e-8, 0.1);
    [~, Yr] = rkf45(f, [0 40], [0.5 0], 1e-10, 0.1);
    fprintf('    %3.1f  %5d  %12.8f  %12.8f\n', mu, length(T) - 1, Y(end,1), Yr(end,1));
    sol{i} = {T, Y, f};
    subplot(3,1,i); plot(T, Y(:,1), cols{i}, 'LineWidth', 1.2); grid on;
    ylabel('x(t)'); title(sprintf('\\mu = %g', mu));
    if i == 1, set(gca, 'YTick', [-0.5 0 0.5]); else, set(gca, 'YTick', -2:2:2); end
end
xlabel('t'); print('-dpng', '-r150', fullfile(figdir, 'P7A_solutions.png'));
fprintf('    mu = 0 check: 0.5*cos(40) = %.8f\n', 0.5*cos(40));

%% (b) phase portraits; long-time amplitude and period (on 20 <= t <= 40)
figure(2); hold on;
fprintf('\n(b)  mu   amplitude   period\n');
for i = 1:3
    [T, Y, f] = sol{i}{:};
    plot(Y(:,1), Y(:,2), cols{i}, 'LineWidth', 1.2);
    [amp, per] = amp_period(T, Y, f, 20);
    fprintf('    %3.1f  %9.6f  %9.6f\n', mus(i), amp, per);
end
plot(0.5, 0, 'go', 'MarkerFaceColor', 'g'); hold off; grid on; axis equal;
xlabel('x'); ylabel('x'''); legend('\mu = 0', '\mu = 0.5', '\mu = 4', 'start', 'Location', 'eastoutside');
title('Van der Pol phase portraits, 0 <= t <= 40');
print('-dpng', '-r150', fullfile(figdir, 'P7A_phase.png'));
end

%% ===================== local functions =====================
function [amp, per] = amp_period(T, Y, f, t0)
% Period: mean gap between upward zero crossings of x.
% Amplitude: mean |x| at peaks (zeros of x'). Crossings use the cubic
% Hermite interpolant on each step (values and derivatives at both ends).
dY = zeros(size(Y));
for n = 1:length(T), dY(n,:) = f(T(n), Y(n,:)); end
up = []; pk = [];
for n = find(T >= t0, 1):length(T) - 1
    h = T(n+1) - T(n);
    if Y(n,1) < 0 && Y(n+1,1) >= 0                       % x crosses 0 upward
        s = herm_root(Y(n,1), Y(n+1,1), h*dY(n,1), h*dY(n+1,1));
        up(end+1) = T(n) + s*h;
    end
    if sign(Y(n,2)) ~= sign(Y(n+1,2))                     % x' = 0: a peak
        s = herm_root(Y(n,2), Y(n+1,2), h*dY(n,2), h*dY(n+1,2));
        pk(end+1) = abs(herm(s, Y(n,1), Y(n+1,1), h*dY(n,1), h*dY(n+1,1)));
    end
end
per = mean(diff(up)); amp = mean(pk);
end

function v = herm(s, y0, y1, m0, m1)
v = (2*s^3 - 3*s^2 + 1)*y0 + (s^3 - 2*s^2 + s)*m0 + (-2*s^3 + 3*s^2)*y1 + (s^3 - s^2)*m1;
end

function s = herm_root(y0, y1, m0, m1)
a = 0; b = 1;                                            % bisection on [0, 1]
for it = 1:60
    m = (a + b)/2;
    if sign(herm(m, y0, y1, m0, m1)) == sign(y0), a = m; else, b = m; end
end
s = (a + b)/2;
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

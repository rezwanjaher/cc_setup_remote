function P1B_car
% AMCS 504L Lab Project - Problem 1, Part B: Moving car (clamped spline)
% Self-contained: all helper functions are at the end of this file.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

%% Part B: Moving car (clamped spline)
t = [0 3 5 8 13];
D = [0 225 383 623 993];
V = [75 77 80 74 72];
vlim = 55 * 5280 / 3600;                  % 55 mi/h in ft/s
[a, b, c, d] = clamped_spline(t, D, V(1), V(end));
[p10, v10] = spline_eval(t, a, b, c, d, 10);
[tfirst, vmax, tmax] = speed_facts(t, a, b, c, d, vlim);

fprintf('\nPART B: clamped spline coefficients\n');
fprintf('  j   t_j     a_j        b_j          c_j          d_j\n');
for j = 1:4
    fprintf('%3d %4.0f %9.3f %12.5f %12.5f %12.6f\n', j, t(j), a(j), b(j), c(j), d(j));
end
fprintf('  t = 10 s: position %.4f ft, speed %.4f ft/s (%.4f mi/h)\n', p10, v10, v10*3600/5280);
fprintf('  first exceeds 55 mi/h (%.4f ft/s) at t = %.4f s\n', vlim, tfirst);
fprintf('  max speed %.4f ft/s = %.4f mi/h at t = %.4f s\n', vmax, vmax*3600/5280, tmax);
pp = spline(t, [V(1) D V(end)]);          % builtin clamped spline, check only
fprintf('  check vs builtin spline: |difference at t = 10| = %.1e\n', abs(p10 - ppval(pp, 10)));

% Sensitivity: change one datum by 1 ft (distance) or 1 ft/s (end speed)
fprintf('\n  Sensitivity      t_first (s)   vmax (ft/s)   (NaN = never exceeds)\n');
for j = 2:5
    for s = [-1 1]
        D2 = D; D2(j) = D2(j) + s;
        [a2, b2, c2, d2] = clamped_spline(t, D2, V(1), V(end));
        [tf2, vm2] = speed_facts(t, a2, b2, c2, d2, vlim);
        fprintf('  D(%2d) %+d ft     %9.4f    %9.4f\n', t(j), s, tf2, vm2);
    end
end
for s = [-1 1]
    [a2, b2, c2, d2] = clamped_spline(t, D, V(1), V(end) + s);
    [tf2, vm2] = speed_facts(t, a2, b2, c2, d2, vlim);
    fprintf('  V(13) %+d ft/s   %9.4f    %9.4f\n', s, tf2, vm2);
end
fprintf('  margin: vmax - 55 mi/h = %.3f ft/s\n', vmax - vlim);

tt = linspace(0, 13, 1301);
[St, Vt] = spline_eval(t, a, b, c, d, tt);
figure;
subplot(2,1,1);
plot(t, D, 'ko', 'MarkerFaceColor', 'k'); hold on; plot(tt, St, 'r-', 'LineWidth', 1.5);
plot(10, p10, 'bs', 'MarkerFaceColor', 'b'); hold off; grid on;
xlabel('t (s)'); ylabel('distance (ft)'); title('Clamped spline: position');
legend('Data', 'Clamped spline', 't = 10 s', 'Location', 'eastoutside');
subplot(2,1,2);
plot(t, V, 'ko', 'MarkerFaceColor', 'k'); hold on; plot(tt, Vt, 'r-', 'LineWidth', 1.5);
plot([0 13], [vlim vlim], 'k--');
plot(tfirst, vlim, 'b^', 'MarkerFaceColor', 'b'); plot(tmax, vmax, 'mv', 'MarkerFaceColor', 'm');
hold off; grid on; xlabel('t (s)'); ylabel('speed (ft/s)'); title('Clamped spline: speed S''(t)');
legend('Measured speed', 'S''(t)', '55 mi/h', 'first exceeds', 'max speed', 'Location', 'eastoutside');
print('-dpng', '-r150', fullfile(figdir, 'P1B_car.png'));
end

%% ===================== local functions =====================
function [a, b, c, d] = clamped_spline(x, a, fp0, fpn)
% Clamped cubic spline (Burden & Faires Alg. 3.5, lab code)
n = length(x); h = diff(x);
alpha = zeros(1, n);
alpha(1) = 3*(a(2) - a(1))/h(1) - 3*fp0;
alpha(n) = 3*fpn - 3*(a(n) - a(n-1))/h(n-1);
for i = 2:n-1
    alpha(i) = 3/h(i)*(a(i+1) - a(i)) - 3/h(i-1)*(a(i) - a(i-1));
end
l = zeros(1, n); mu = zeros(1, n); z = zeros(1, n);
l(1) = 2*h(1); mu(1) = 0.5; z(1) = alpha(1)/l(1);
for i = 2:n-1
    l(i) = 2*(x(i+1) - x(i-1)) - h(i-1)*mu(i-1);
    mu(i) = h(i)/l(i);
    z(i) = (alpha(i) - h(i-1)*z(i-1))/l(i);
end
l(n) = h(n-1)*(2 - mu(n-1));
z(n) = (alpha(n) - h(n-1)*z(n-1))/l(n);
c = zeros(1, n); c(n) = z(n); b = zeros(1, n-1); d = zeros(1, n-1);
for j = n-1:-1:1
    c(j) = z(j) - mu(j)*c(j+1);
    b(j) = (a(j+1) - a(j))/h(j) - h(j)*(c(j+1) + 2*c(j))/3;
    d(j) = (c(j+1) - c(j))/(3*h(j));
end
a = a(1:n-1); c = c(1:n-1);
end

function [S, dS] = spline_eval(xn, a, b, c, d, xq)
% S and S' at the points xq; S_j = a_j + b_j s + c_j s^2 + d_j s^3, s = x - x_j
S = zeros(size(xq)); dS = S;
for i = 1:numel(xq)
    j = min(max(find(xq(i) >= xn, 1, 'last'), 1), length(xn) - 1);
    s = xq(i) - xn(j);
    S(i)  = a(j) + b(j)*s + c(j)*s^2 + d(j)*s^3;
    dS(i) = b(j) + 2*c(j)*s + 3*d(j)*s^2;
end
end

function [tfirst, vmax, tmax] = speed_facts(t, a, b, c, d, vlim)
% S'(s) = b + 2c s + 3d s^2 is a quadratic on each piece, so the first
% crossing of vlim and the maximum speed are found exactly.
tfirst = NaN; vmax = -Inf; tmax = NaN;
for j = 1:length(t)-1
    h = t(j+1) - t(j);
    v = @(s) b(j) + 2*c(j)*s + 3*d(j)*s.^2;
    cand = [0 h -c(j)/(3*d(j))];                 % ends and S'' = 0
    cand = cand(cand >= 0 & cand <= h);
    [vm, k] = max(v(cand));
    if vm > vmax, vmax = vm; tmax = t(j) + cand(k); end
    if isnan(tfirst)
        r = roots([3*d(j), 2*c(j), b(j) - vlim]);  % S'(s) = vlim
        r = sort(real(r(abs(imag(r)) < 1e-12 & real(r) >= 0 & real(r) <= h)));
        for rr = r'
            if v(rr + 1e-9) > vlim, tfirst = t(j) + rr; break; end   % upward crossing
        end
    end
end
end

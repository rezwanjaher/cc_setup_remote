function P1A_duck
% AMCS 504L Lab Project - Problem 1, Part A: Ruddy duck profile (natural spline)
% Self-contained: all helper functions are at the end of this file.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

%% Part A: Ruddy duck profile (natural spline vs one polynomial)
x = [0.9 1.3 1.9 2.1 2.6 3.0 3.9 4.4 4.7 5.0 6.0 7.0 8.0 9.2 10.5 11.3 11.6 12.0 12.6 13.0 13.3];
y = [1.3 1.5 1.85 2.1 2.6 2.7 2.4 2.15 2.05 2.1 2.25 2.3 2.25 1.95 1.4 0.9 0.7 0.6 0.5 0.4 0.25];
n = length(x);
[a, b, c, d] = natural_spline(x, y);
xx = linspace(x(1), x(end), 2001);
S = spline_eval(x, a, b, c, d, xx);
P = newton_interp(x, y, xx);              % degree-20 polynomial

fprintf('PART A: natural cubic spline coefficients\n');
fprintf('  j    x_j     a_j        b_j          c_j          d_j\n');
for j = 1:n-1
    fprintf('%3d %5.1f %9.4f %12.5f %12.5f %12.5f\n', j, x(j), a(j), b(j), c(j), d(j));
end
fprintf('  max |S(x_j) - f(x_j)| = %.2e\n', max(abs(spline_eval(x, a, b, c, d, x) - y)));
fprintf('  range of spline: [%.4f, %.4f]\n', min(S), max(S));
fprintf('  range of P20   : [%.4f, %.4f]\n', min(P), max(P));

figure;
plot(x, y, 'ko', 'MarkerFaceColor', 'k'); hold on;
plot(xx, S, 'r-', 'LineWidth', 1.5); hold off; axis equal; grid on;
xlabel('x'); ylabel('f(x)'); title('Ruddy duck: natural cubic spline');
legend('Data (21 points)', 'Natural cubic spline', 'Location', 'eastoutside');
print('-dpng', '-r150', fullfile(figdir, 'P1A_duck_spline.png'));

figure;
subplot(2,1,1);
plot(x, y, 'ko', 'MarkerFaceColor', 'k'); hold on;
plot(xx, S, 'r-', 'LineWidth', 1.5); plot(xx, P, 'b--'); hold off;
ylim([-1 4]); grid on; xlabel('x'); ylabel('f(x)');
legend('Data', 'Natural spline', 'Degree-20 polynomial', 'Location', 'eastoutside');
title('Spline vs single interpolating polynomial (clipped to [-1, 4])');
subplot(2,1,2);
plot(xx, P, 'b-'); hold on; plot(x, y, 'ko', 'MarkerFaceColor', 'k'); hold off;
grid on; xlabel('x'); ylabel('P_{20}(x)'); title('Degree-20 polynomial, full range');
print('-dpng', '-r150', fullfile(figdir, 'P1A_spline_vs_polynomial.png'));
end

%% ===================== local functions =====================
function [a, b, c, d] = natural_spline(x, a)
% Natural cubic spline (Burden & Faires Alg. 3.4, lab code)
n = length(x); h = diff(x);
alpha = zeros(1, n);
for i = 2:n-1
    alpha(i) = 3/h(i)*(a(i+1) - a(i)) - 3/h(i-1)*(a(i) - a(i-1));
end
l = ones(1, n); mu = zeros(1, n); z = zeros(1, n);
for i = 2:n-1
    l(i) = 2*(x(i+1) - x(i-1)) - h(i-1)*mu(i-1);
    mu(i) = h(i)/l(i);
    z(i) = (alpha(i) - h(i-1)*z(i-1))/l(i);
end
c = zeros(1, n); b = zeros(1, n-1); d = zeros(1, n-1);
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

function P = newton_interp(xn, yn, xq)
% Interpolating polynomial by Newton divided differences (nested evaluation)
n = length(xn); F = yn(:); coef = zeros(n, 1); coef(1) = F(1);
for j = 2:n
    F(1:n-j+1) = (F(2:n-j+2) - F(1:n-j+1)) ./ (xn(j:n)' - xn(1:n-j+1)');
    coef(j) = F(1);
end
P = coef(n) * ones(size(xq));
for j = n-1:-1:1
    P = P .* (xq - xn(j)) + coef(j);
end
end

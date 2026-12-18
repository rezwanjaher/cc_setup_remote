function P4_populations
% AMCS 504L Lab Project - Problem 4: Interacting populations. Self-contained.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

fA = @(t, x) [x(1)*(3 - 0.0002*x(1) - 0.0001*x(2)), x(2)*(2 - 0.0001*x(1) - 0.0002*x(2))];
fB = @(t, x) [x(1)*(2 - 0.004*x(2)), x(2)*(-1 + 0.002*x(1))];
xA0 = [5000 5000]; xB0 = [800 300];

%% (a) RKF45 with tol = 1e-6, h0 = 1e-3; justify by comparing tolerances
tol = 1e-6; h0 = 1e-3;
[TA, XA, nA] = rkf45(fA, [0 6],  xA0, tol, h0);
[TB, XB, nB] = rkf45(fB, [0 15], xB0, tol, h0);
fprintf('(a) tol = %g, h0 = %g\n', tol, h0);
fprintf('    Model A: %d steps, x(6) = (%.4f, %.4f)\n', nA, XA(end,1), XA(end,2));
fprintf('    Model B: %d steps, (x,y)(15) = (%.4f, %.4f)\n', nB, XB(end,1), XB(end,2));
[~, RA] = rkf45(fA, [0 6],  xA0, 1e-10, h0);
[~, RB] = rkf45(fB, [0 15], xB0, 1e-10, h0);
fprintf('    tol     h0     |A - A(1e-10)|  |B - B(1e-10)|\n');
for tt = [1e-2 1e-4 1e-6 1e-8]
    [~, X1] = rkf45(fA, [0 6], xA0, tt, h0); [~, X2] = rkf45(fB, [0 15], xB0, tt, h0);
    fprintf('    %5.0e  %5.3f  %10.2e     %10.2e\n', tt, h0, max(abs(X1(end,:) - RA(end,:))), max(abs(X2(end,:) - RB(end,:))));
end
[~, X1] = rkf45(fA, [0 6], xA0, tol, 0.1); [~, X2] = rkf45(fB, [0 15], xB0, tol, 0.1);
fprintf('    %5.0e  %5.3f  %10.2e     %10.2e\n', tol, 0.1, max(abs(X1(end,:) - RA(end,:))), max(abs(X2(end,:) - RB(end,:))));

%% (b) plots
figure; plot(TA, XA(:,1), 'r-', TA, XA(:,2), 'b-', 'LineWidth', 1.5); grid on;
xlabel('t'); ylabel('population'); legend('x_1', 'x_2', 'Location', 'eastoutside'); title('Model A: competing species');
print('-dpng', '-r150', fullfile(figdir, 'P4A_time.png'));
figure; plot(TB, XB(:,1), 'r-', TB, XB(:,2), 'b-', 'LineWidth', 1.5); grid on;
xlabel('t'); ylabel('population'); legend('prey x', 'predator y', 'Location', 'eastoutside'); title('Model B: predator-prey');
print('-dpng', '-r150', fullfile(figdir, 'P4B_time.png'));

figure; hold on;                                   % Model A phase portrait
starts = [5000 5000; 1000 15000; 15000 1000; 500 500; 20000 12000; 2000 2000; 12000 500; 500 9000];
for s = 1:size(starts, 1)
    [~, Xs] = rkf45(fA, [0 10], starts(s,:), tol, h0);
    if s == 1, plot(Xs(:,1), Xs(:,2), 'r-', 'LineWidth', 2.5); else, plot(Xs(:,1), Xs(:,2), 'b-'); end
    plot(starts(s,1), starts(s,2), 'ko');
end
plot([0 15000 0 40000/3], [0 0 10000 10000/3], 'ks', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
xg = [0 20000]; plot(xg, (3 - 0.0002*xg)/0.0001, 'k--', xg, (2 - 0.0001*xg)/0.0002, 'k:');
hold off; grid on; axis([0 20000 0 16000]); xlabel('x_1'); ylabel('x_2');
title('Model A phase portrait (red: x(0) = (5000, 5000))');
print('-dpng', '-r150', fullfile(figdir, 'P4A_phase.png'));

figure; hold on;                                   % Model B phase portrait
plot(XB(:,1), XB(:,2), 'r-', 'LineWidth', 2);
for s = [600 200; 700 600; 400 350]'
    [~, Xs] = rkf45(fB, [0 15], s', 1e-8, h0); plot(Xs(:,1), Xs(:,2), 'b-');
end
plot(500, 500, 'ks', 'MarkerFaceColor', 'k'); plot(800, 300, 'ko', 'MarkerFaceColor', 'r');
hold off; grid on; xlabel('prey x'); ylabel('predator y');
title('Model B phase portrait (red: x(0) = 800, y(0) = 300)');
print('-dpng', '-r150', fullfile(figdir, 'P4B_phase.png'));

%% (c) equilibria and Jacobian eigenvalues
JA = @(x) [3 - 0.0004*x(1) - 0.0001*x(2), -0.0001*x(1); -0.0001*x(2), 2 - 0.0001*x(1) - 0.0004*x(2)];
JB = @(x) [2 - 0.004*x(2), -0.004*x(1); 0.002*x(2), -1 + 0.002*x(1)];
xin = [0.0002 0.0001; 0.0001 0.0002] \ [3; 2];    % interior equilibrium of A
fprintf('\n(c) equilibrium           eigenvalues               type\n');
EA = [0 0; 15000 0; 0 10000; xin'];
for i = 1:4
    lam = eig(JA(EA(i,:)));
    fprintf('  A (%9.2f, %9.2f)  %8.4f, %8.4f       %s\n', EA(i,:), lam, eq_type(lam));
end
EB = [0 0; 500 500];
for i = 1:2
    lam = eig(JB(EB(i,:)));
    fprintf('  B (%6.1f, %6.1f)        %s, %s   %s\n', EB(i,:), num2str(lam(1), '%.4f'), num2str(lam(2), '%.4f'), eq_type(lam));
end

%% (d) V = 0.002x - ln x + 0.004y - 2 ln y is conserved; numerical drift
V = @(X) 0.002*X(:,1) - log(X(:,1)) + 0.004*X(:,2) - 2*log(X(:,2));
figure;
for tt = [1e-4 1e-8]
    [Tv, Xv, nv] = rkf45(fB, [0 15], xB0, tt, h0);
    dV = abs(V(Xv) - V(xB0));
    fprintf('\n(d) tol = %g: %d steps, max |V - V(0)| = %.3e', tt, nv, max(dV));
    semilogy(Tv, dV + 1e-18, 'LineWidth', 1.3); hold on;
end
fprintf('\n'); hold off; grid on; xlabel('t'); ylabel('|V(t) - V(0)|');
legend('tol = 10^{-4}', 'tol = 10^{-8}', 'Location', 'eastoutside');
title('Model B: drift of the conserved quantity');
print('-dpng', '-r150', fullfile(figdir, 'P4B_V_drift.png'));

%% (e) coexistence condition; make species 2 die out (a21 = 0.0003)
fprintf('\n(e) a11*a22 = %.1e > a12*a21 = %.1e: stable coexistence\n', 4e-8, 1e-8);
fprintf('    species 2 dies out if a21 > r2*a11/r1 = %.4e\n', 2*0.0002/3);
fAe = @(t, x) [x(1)*(3 - 0.0002*x(1) - 0.0001*x(2)), x(2)*(2 - 0.0003*x(1) - 0.0002*x(2))];
[Te, Xe] = rkf45(fAe, [0 30], xA0, tol, h0);
fprintf('    a21 = 0.0003: x(30) = (%.2f, %.2e)\n', Xe(end,1), abs(Xe(end,2)));
figure; plot(Te, Xe(:,1), 'r-', Te, Xe(:,2), 'b-', 'LineWidth', 1.5); grid on;
xlabel('t'); ylabel('population'); legend('x_1', 'x_2', 'Location', 'eastoutside');
title('Model A with a_{21} = 0.0003: species 2 dies out');
print('-dpng', '-r150', fullfile(figdir, 'P4A_extinction.png'));
end

%% ===================== local functions =====================
function s = eq_type(lam)
re = real(lam); z = 1e-10;
if any(abs(imag(lam)) > z)
    if all(abs(re) < z), s = 'center (linear test)';
    elseif all(re < 0), s = 'stable spiral'; else, s = 'unstable spiral'; end
elseif all(re < 0), s = 'stable node';
elseif all(re > 0), s = 'unstable node';
else, s = 'saddle';
end
end

function [T, Y, nacc] = rkf45(f, tspan, y, tol, h)
% RKF45 with the lab-code controller; nacc = number of accepted steps
t = tspan(1); T = t; Y = y;
while t < tspan(2)
    h = min(h, tspan(2) - t);
    [y4, y5] = fehlberg(f, t, y, h); E = max(abs(y5 - y4));
    if E <= tol
        t = t + h; y = y5; T = [T; t]; Y = [Y; y];
    end
    h = h * max(0.1, min(0.84*(tol/E)^(1/4), 4));
end
nacc = length(T) - 1;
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

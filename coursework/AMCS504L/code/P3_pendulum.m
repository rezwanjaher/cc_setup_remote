function P3_pendulum
% AMCS 504L Lab Project - Problem 3: The damped pendulum
% theta'' + c theta' + (g/L) sin(theta) = 0.  Self-contained.
here = fileparts(mfilename('fullpath'));         % folder of this file
cd(here);
figdir = fullfile(here, 'figures');              % full path, so no other
if ~isfolder(figdir), mkdir(figdir); end          % 'figures' folder interferes

L = 3; g = 32.17; c = 0.5; w2 = g/L; th0 = pi/3;
fNL  = @(t, y) [y(2), -c*y(2) - w2*sin(y(1))];   % y = [theta, theta']
fLIN = @(t, y) [y(2), -c*y(2) - w2*y(1)];

%% (a) RKF45, tol = 1e-6, h0 = 0.1, landing exactly on t = 1, 2
[Tn, Yn, nn] = rkf45(fNL,  [0 10], [th0 0], 1e-6, 0.1, [1 2], []);
[Tl, Yl, nl] = rkf45(fLIN, [0 10], [th0 0], 1e-6, 0.1, [1 2], []);
fprintf('(a) tol 1e-6, h0 = 0.1: nonlinear %d steps (%d rejected), linear %d steps (%d rejected)\n', ...
        nn(1), nn(2), nl(1), nl(2));

%% (b) theta at t = 0, 1, 2; error estimate = difference from tol = 1e-8
[Tn8, Yn8] = rkf45(fNL,  [0 10], [th0 0], 1e-8, 0.1, [1 2], []);
[Tl8, Yl8] = rkf45(fLIN, [0 10], [th0 0], 1e-8, 0.1, [1 2], []);
fprintf('\n(b)  t   nonlinear       est.error   linear          est.error\n');
for tq = 0:2
    a1 = Yn(Tn == tq, 1); a2 = Yn8(Tn8 == tq, 1);
    b1 = Yl(Tl == tq, 1); b2 = Yl8(Tl8 == tq, 1);
    fprintf('     %d  %13.10f  %9.2e  %13.10f  %9.2e\n', tq, a1, abs(a1 - a2), b1, abs(b1 - b2));
end
wd = sqrt(w2 - c^2/4);                            % exact linear solution, check
thL = @(t) th0*exp(-c*t/2).*(cos(wd*t) + c/(2*wd)*sin(wd*t));
fprintf('     linear: true error at t = 1, 2: %.2e, %.2e\n', ...
        abs(Yl(Tl == 1, 1) - thL(1)), abs(Yl(Tl == 2, 1) - thL(2)));

%% (c) plots: solutions, phase portraits, energy E = theta'^2/2 + (g/L)(1 - cos theta)
E = 0.5*Yn(:,2).^2 + w2*(1 - cos(Yn(:,1)));
E8 = 0.5*Yn8(:,2).^2 + w2*(1 - cos(Yn8(:,1)));
fprintf('\n(c) E(0) = %.5f, E(10) = %.5f; E(0)-E(10) = %.6f, int c*theta''^2 dt = %.6f\n', ...
        E(1), E(end), E8(1) - E8(end), trapz(Tn8, c*Yn8(:,2).^2));
figure;
subplot(2,1,1); plot(Tn, Yn(:,1), 'r-', Tl, Yl(:,1), 'b--', 'LineWidth', 1.3); grid on;
xlabel('t (s)'); ylabel('\theta (rad)'); legend('nonlinear', 'linearized', 'Location', 'eastoutside'); title('Damped pendulum: angle');
subplot(2,1,2); plot(Tn, Yn(:,2), 'r-', Tl, Yl(:,2), 'b--', 'LineWidth', 1.3); grid on;
xlabel('t (s)'); ylabel('d\theta/dt (rad/s)'); legend('nonlinear', 'linearized', 'Location', 'eastoutside');
print('-dpng', '-r150', fullfile(figdir, 'P3_solutions.png'));
figure;
plot(Yn(:,1), Yn(:,2), 'r-', Yl(:,1), Yl(:,2), 'b--', 'LineWidth', 1.3); hold on;
plot(th0, 0, 'ko', 'MarkerFaceColor', 'k'); hold off; grid on;
xlabel('\theta (rad)'); ylabel('d\theta/dt (rad/s)'); title('Phase portraits');
legend('nonlinear', 'linearized', 'start', 'Location', 'eastoutside');
print('-dpng', '-r150', fullfile(figdir, 'P3_phase.png'));
figure;
plot(Tn, E, 'r-', 'LineWidth', 1.5); grid on;
xlabel('t (s)'); ylabel('E / (m L^2)  (s^{-2})'); title('Energy of the nonlinear model');
print('-dpng', '-r150', fullfile(figdir, 'P3_energy.png'));

%% (d) smallest theta'(0) that takes the pendulum over the top (bisection)
% Start at theta = 0. Stop when theta = pi (over) or theta' = 0 (turns back):
% event g = min(pi - theta, theta') is positive while still climbing.
ev = @(t, y) min(pi - y(1), y(2));
over = @(w0) final_theta(fNL, w0, ev) >= pi - 1e-6;
wU = 2*sqrt(w2);                                  % undamped value (lower bracket)
lo = wU; hi = 2*wU; it = 0;
fprintf('\n(d) bracket: over(%.4f) = %d, over(%.4f) = %d\n', lo, over(lo), hi, over(hi));
while hi - lo > 1e-8
    mid = (lo + hi)/2;
    if over(mid), hi = mid; else, lo = mid; end
    it = it + 1;
end
wc = (lo + hi)/2;
fprintf('    omega_crit = %.7f rad/s (%d bisection steps)\n', wc, it);

%% (e) compare with energy conservation (no damping): w0^2/2 = 2g/L
[Tc, Yc] = rkf45(fNL, [0 50], [0 wc*(1 + 1e-9)], 1e-10, 0.01, [], ev);
fprintf('\n(e) undamped: w0 = 2 sqrt(g/L) = %.7f rad/s; damped needs %.5f more (%.2f%%)\n', ...
        wU, wc - wU, 100*(wc - wU)/wU);
fprintf('    w0^2/2 - 2g/L = %.5f; dissipated c*int(theta''^2) = %.5f; top at %.4f s\n', ...
        wc^2/2 - 2*w2, trapz(Tc, c*Yc(:,2).^2), Tc(end));
figure;
th = linspace(0, pi, 200);
plot(Yc(:,1), Yc(:,2), 'r-', th, sqrt(max(wU^2 - 4*w2*sin(th/2).^2, 0)), 'b--', 'LineWidth', 1.4);
grid on; xlabel('\theta (rad)'); ylabel('d\theta/dt (rad/s)'); title('Critical trajectories to the top');
legend(sprintf('damped, \\omega_0 = %.4f', wc), sprintf('undamped separatrix, \\omega_0 = %.4f', wU), 'Location', 'southoutside');
print('-dpng', '-r150', fullfile(figdir, 'P3_critical.png'));
end

%% ===================== local functions =====================
function th = final_theta(f, w0, ev)
[~, Y] = rkf45(f, [0 50], [0 w0], 1e-10, 0.01, [], ev);
th = Y(end, 1);
end

function [T, Y, cnt] = rkf45(f, tspan, y, tol, h, tout, event)
% RKF45 with the lab-code controller.
% tout : times the steps must land on (step is shortened, controller unchanged)
% event: stop when event(t,y) goes from > 0 to <= 0 (bisection on last step)
% cnt  : [accepted steps, rejected steps]
t = tspan(1); T = t; Y = y; cnt = [0 0];
while t < tspan(2)
    h = min(h, tspan(2) - t);
    nxt = tout(tout > t + 1e-12);
    if ~isempty(nxt), h = min(h, nxt(1) - t); end
    [y4, y5] = fehlberg(f, t, y, h); E = max(abs(y5 - y4));
    if E <= tol
        if ~isempty(event) && event(t + h, y5) <= 0
            sL = 0; sR = h;
            for it = 1:60
                sM = (sL + sR)/2; [~, yM] = fehlberg(f, t, y, sM);
                if event(t + sM, yM) > 0, sL = sM; else, sR = sM; end
            end
            [~, y5] = fehlberg(f, t, y, sR);
            T = [T; t + sR]; Y = [Y; y5]; cnt(1) = cnt(1) + 1; return;
        end
        t = t + h; y = y5; T = [T; t]; Y = [Y; y]; cnt(1) = cnt(1) + 1;
        if any(abs(t - tout) < 1e-12), t = tout(abs(t - tout) < 1e-12); T(end) = t; end
    else
        cnt(2) = cnt(2) + 1;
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

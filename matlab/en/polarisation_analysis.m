% Polarisation: Brewster angle and Fresnel equations, Malus law and Stokes vector
% Experimental Physics III - UCLM
% Reads two CSV files with one header row:
%   brewster.csv   angle of incidence (degrees), I_p, I_s
%   malus.csv      analyser angle (degrees), I
% The intensities for the Stokes vector are written further down, in part 3.
% If they are not there, it uses the sample data: simulated, with ANOTHER glass (n = 1.62) and other polarisation states.
clear; close all;

%% 1. Brewster angle and Fresnel fit
f1 = 'brewster.csv';
if ~isfile(f1)
    f1 = fullfile('..', '..', 'datos', 'brewster_ejemplo.csv');
end
fprintf('Data: %s\n', f1);
D = readmatrix(f1);
th = D(:,1);  Ip = D(:,2);  Is = D(:,3);
[~, k] = min(Ip);
fprintf('Minimum of I_p at %.0f degrees  ->  n = tan(theta_B) = %.2f\n', th(k), tand(th(k)));
% Fresnel model (air -> glass of index n). Parameters p = [K, n, background]
t = deg2rad(th);
tt = @(t, n) asin(sin(t) / n);                                 % refraction angle
rp2 = @(t, n) (tan(t - tt(t, n)) ./ tan(t + tt(t, n))).^2;
rs2 = @(t, n) (sin(t - tt(t, n)) ./ sin(t + tt(t, n))).^2;
resid = @(p) [p(1)*rp2(t, p(2)) + p(3) - Ip; p(1)*rs2(t, p(2)) + p(3) - Is];
p = fminsearch(@(p) sum(resid(p).^2), [max(Is), 1.5, 0]);
% Parameter uncertainties from the numerical Jacobian
r0 = resid(p);
J = zeros(numel(r0), numel(p));
for k = 1:numel(p)
    dp = zeros(size(p));  dp(k) = 1e-6 * max(abs(p(k)), 1);
    J(:,k) = (resid(p + dp) - r0) / dp(k);
end
C = inv(J' * J) * sum(r0.^2) / (numel(r0) - numel(p));
dp_err = sqrt(diag(C))';
fprintf('Fresnel fit: n = %.3f +/- %.3f  ->  theta_B = %.1f degrees\n', p(2), dp_err(2), atand(p(2)));
tf = linspace(0.5, 89.5, 300)';
figure;
plot(th, Ip, 'bo', th, Is, 'rs', tf, p(1)*rp2(deg2rad(tf), p(2)) + p(3), 'b-', tf, p(1)*rs2(deg2rad(tf), p(2)) + p(3), 'r-');
xlabel('angle of incidence (degrees)'); ylabel('I'); grid on;
legend('I_p', 'I_s', 'Fresnel p', 'Fresnel s', 'Location', 'northwest');

%% 2. Malus law
f2 = 'malus.csv';
if ~isfile(f2)
    f2 = fullfile('..', '..', 'datos', 'malus_ejemplo.csv');
end
fprintf('Data: %s\n', f2);
D2 = readmatrix(f2);
a = D2(:,1);  I = D2(:,2);
% Model: I = A*cos^2(a - a0) + Imin (real polarisers: Imin > 0 and shifted zero)
resid = @(p) p(1)*cosd(a - p(2)).^2 + p(3) - I;
p = fminsearch(@(p) sum(resid(p).^2), [max(I), 0, min(I)]);
% Parameter uncertainties from the numerical Jacobian
r0 = resid(p);
J = zeros(numel(r0), numel(p));
for k = 1:numel(p)
    dp = zeros(size(p));  dp(k) = 1e-6 * max(abs(p(k)), 1);
    J(:,k) = (resid(p + dp) - r0) / dp(k);
end
C = inv(J' * J) * sum(r0.^2) / (numel(r0) - numel(p));
dp_err = sqrt(diag(C))';
fprintf('Malus: A = %.1f +/- %.1f,  analyser zero a0 = %.1f +/- %.1f degrees,  Imin = %.1f +/- %.1f\n', ...
        p(1), dp_err(1), p(2), dp_err(2), p(3), dp_err(3));
fprintf('Extinction ratio Imin/Imax = %.3f\n', p(3) / (p(1) + p(3)));
af = linspace(min(a), max(a), 300);
figure;
subplot(2,1,1);
plot(a, I, 'o', af, p(1)*cosd(af - p(2)).^2 + p(3), '-');
ylabel('I'); grid on; title('Malus law');
subplot(2,1,2);
plot(a, resid(p), 'o-');
xlabel('analyser angle (degrees)'); ylabel('residual'); grid on;

%% 3. Stokes vector with four measurements
% With ideal polarisers, I_H + I_V = I_total, I_45 + I_-45 = I_total and I_CD + I_CI = I_total,
% so four measurements are enough: S1 = I_total - 2*I_V, S2 = 2*I_45 - I_total, S3 = 2*I_CD - I_total.
% Write your measurements: one row per case, columns [I_total, I_V, I_45, I_CD]
% (the sample ones are simulated: linear at +30 degrees and an elliptical one)
casos = {'case A', 'case B'};
Imed = [1850  466  1722  921;
        1850  459  1331  1613];
for k = 1:size(Imed, 1)
    It = Imed(k,1);  IV = Imed(k,2);  I45 = Imed(k,3);  ICD = Imed(k,4);
    S = [It, It - 2*IV, 2*I45 - It, 2*ICD - It] / It;      % normalised
    P = sqrt(S(2)^2 + S(3)^2 + S(4)^2);                      % degree of polarisation
    psi = 0.5 * atan2d(S(3), S(2));                          % ellipse orientation
    chi = 0.5 * asind(S(4) / P);                             % ellipticity
    fprintf('%s: S = (%.2f, %.2f, %.2f, %.2f),  P = %.2f,  psi = %.1f, chi = %.1f degrees\n', casos{k}, S, P, psi, chi);
end

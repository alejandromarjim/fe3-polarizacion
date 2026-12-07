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

%% 3. Stokes vector
% Six measurements per case, as in Part III of the lab script: S0 = I_H + I_V, S1 = I_H - I_V,
% S2 = I_+45 - I_-45, S3 = I_CD - I_CI. The sum of each pair should equal S0;
% if a measurement is missing, use the four-measurement eq. of the lab script (for example I_CI = S0 - I_CD).
% Write your measurements: one row per case, columns [I_H, I_V, I_+45, I_-45, I_CD, I_CI]
% (the sample ones are simulated: linear at +30 degrees and an elliptical one)
casos = {'case A', 'case B'};
Imed = [1276  424  1588  116   853  846;
        1271  428  1220  480  1489  214];
for k = 1:size(Imed, 1)
    I = Imed(k,:);
    S = [I(1) + I(2), I(1) - I(2), I(3) - I(4), I(5) - I(6)];
    s = S / S(1);                                            % normalised
    P = sqrt(s(2)^2 + s(3)^2 + s(4)^2);                      % degree of polarisation
    psi = 0.5 * atan2d(s(3), s(2));                          % ellipse orientation
    chi = 0.5 * asind(s(4) / P);                             % ellipticity
    fprintf('%s: s = (%.2f, %.2f, %.2f, %.2f),  P = %.2f,  psi = %.1f, chi = %.1f degrees\n', casos{k}, s, P, psi, chi);
    fprintf('   sum of each pair: %.0f, %.0f, %.0f\n', I(1) + I(2), I(3) + I(4), I(5) + I(6));
end

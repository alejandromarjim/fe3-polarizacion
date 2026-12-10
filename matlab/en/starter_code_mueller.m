function starter_code_mueller
% Starter code for the computational task:
% the polarimeter with Mueller matrices
% Experimental Physics III - UCLM
% Run it by typing starter_code_mueller in the command
% window. No toolboxes needed.
%
% It already works:
%   - the Mueller matrix of a real polariser (k1, k2)
%   - the four linear measurements of the Part III protocol
%   - the ideal case A (it gives s1 = -1, s2 = 0)
%   - the path of the field E(t) for given E0x, E0y, delta
% What is missing (what the lab script asks; look for TODO):
%   1. Go from (s1, s2, s3) to E0x, E0y and delta, draw your
%      two states and mark the sense of rotation.
%   2. The Mueller matrix of the retarder, the two circular
%      measurements and the ideal case B.
%   3. Sweep the rotation of the first plate and its
%      retardance, and plot s1, s2, s3 and P.
%   4. Monte Carlo with your six measurements: histogram of
%      P and fraction of samples with P > 1.

%% 1. Ideal cases
S_laser = [1; 0; 0; 0];              % natural light
S_A = polarizador(pi/2) * S_laser;   % case A
[s, P] = stokes(medidas(S_A));
fprintf('Ideal case A: s = (%.3f, %.3f, %.3f, %.3f), P = %.3f\n', s, P);
% P = NaN because the circular measurements are missing (TODO 2)
S_B = lamina(-pi/4, pi/2) * S_A;     % case B
[s, P] = stokes(medidas(S_B));
fprintf('Ideal case B: s = (%.3f, %.3f, %.3f, %.3f), P = %.3f\n', s, P);
% TODO 2: with the plate written correctly it must give (1, 0, 0, 1)

% The ellipse. Example: E0x = E0y and delta = pi/4
[Ex, Ey] = trayectoria(1/sqrt(2), 1/sqrt(2), pi/4);
figure; plot(Ex, Ey, 'b-', 'LineWidth', 2); hold on;
plot(Ex(1), Ey(1), 'ko');            % position at t = 0
axis equal; grid on; xlabel('E_x'); ylabel('E_y');
% TODO 1: from your measured s1, s2, s3 (cases A and B):
%   E0x = sqrt((1 + s1)/2), E0y = sqrt((1 - s1)/2),
%   delta = atan2(s3, s2)
% and draw the two ellipses. Mark the sense of rotation,
% for example with quiver(Ex(1), Ey(1), Ex(6)-Ex(1), Ey(6)-Ey(1)).
% Check that delta = +pi/2 rotates as the lab script says
% for right-handed light.

%% 2. Imperfections
epsg = linspace(-10, 10, 41);        % rotation (degrees)
s_eps = zeros(numel(epsg), 4);  P_eps = zeros(numel(epsg), 1);
for i = 1:numel(epsg)
    S = lamina(-pi/4 + epsg(i)*pi/180, pi/2) * S_A;
    [s_eps(i, :), P_eps(i)] = stokes(medidas(S));
end
% TODO 3: plot s1, s2, s3 and P against epsg. Then do the
% same against the wavelength, from 450 to 700 nm, with
% Gamma = (pi/2)*lam_diseno/lam in BOTH plates (the one that
% prepares the light and the analyser one), and with the
% k2/k1 of your polarisers in medidas(...).
% Question: which of the three imperfections best explains
% what you measured in case B? Can P < 1 come out with
% fully polarised light?
lam_diseno = 632.8e-9;     %#ok<NASGU> put the one of your plate

%% 3. Uncertainty by Monte Carlo
% Your measurements of case B: means and deviations (uW).
% The sample ones are SIMULATED (an elliptical light).
I_med = [1271 428 1220 480 1489 214];
dI = [15 8 14 9 16 6];
N = 1e5;  %#ok<NASGU>
[s, P] = stokes(I_med);
fprintf('With the means: s = (%.3f, %.3f, %.3f, %.3f), P = %.4f\n', s, P);
% TODO 4: muestras = I_med + dI .* randn(N, 6);
% Compute s1, s2, s3 and P for each row (with column
% operations, no loop), plot the histogram of P and compute
% the mean and standard deviation of each quantity and the
% fraction of samples with P > 1. Compare with the linear
% propagation of uncertainties.
end

function M = polarizador(theta, k1, k2)
% Mueller matrix of a real linear polariser.
% theta: transmission axis from the horizontal (rad).
% k1, k2: (intensity) transmittances along the pass axis and
% the extinction axis; ideal: k1 = 1, k2 = 0.
if nargin < 2, k1 = 1; k2 = 0; end
c = cos(2*theta);  s = sin(2*theta);
a = k1 + k2;  b = k1 - k2;  r = 2*sqrt(k1*k2);
M = 0.5 * [a,   b*c,             b*s,             0;
           b*c, a*c^2 + r*s^2,   (a - r)*c*s,     0;
           b*s, (a - r)*c*s,     a*s^2 + r*c^2,   0;
           0,   0,               0,               r];
end

function M = lamina(phi, Gamma) %#ok<INUSD>
% Mueller matrix of a retarder (wave plate).
% phi: fast axis from the horizontal (rad).
% Gamma: retardance (rad); pi/2 for a lambda/4 plate.
% TODO 2: write here the matrix of the lab script. In the
% meantime it returns the identity (as if no plate)
M = eye(4);
end

function I = medidas(S, k1, k2, Gamma_a) %#ok<INUSD>
% The six intensities of Part III for the light S that
% reaches the analyser: I_H, I_V, I_+45, I_-45, I_CD, I_CI.
% Gamma_a: retardance of the plate in front of the analyser.
if nargin < 2, k1 = 1; k2 = 0; end
if nargin < 4, Gamma_a = pi/2; end %#ok<NASGU>
ang = [0 90 45 -45];
I = nan(1, 6);
for j = 1:4
    out = polarizador(ang(j)*pi/180, k1, k2) * S;
    I(j) = out(1);                 % the detector measures S0
end
% TODO 2: I(5) = I_CD and I(6) = I_CI: lamina(0, Gamma_a) (fast
% axis horizontal) in front of the analyser at +45 and -45
end

function [s, P] = stokes(I)
% Normalised Stokes vector and degree of polarisation
S = [I(1) + I(2); I(1) - I(2); I(3) - I(4); I(5) - I(6)];
s = S / S(1);
P = sqrt(s(2)^2 + s(3)^2 + s(4)^2);
end

function [Ex, Ey] = trayectoria(E0x, E0y, delta)
% Electric field over one period (convention of the lab
% script: Ex = E0x cos wt, Ey = E0y cos(wt + delta))
wt = linspace(0, 2*pi, 200);
Ex = E0x * cos(wt);  Ey = E0y * cos(wt + delta);
end

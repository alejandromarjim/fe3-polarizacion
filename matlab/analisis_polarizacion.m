% Polarizacion: angulo de Brewster y ecuaciones de Fresnel, ley de Malus y vector de Stokes
% Fisica Experimental III - UCLM
% Lee dos CSV con una fila de cabecera:
%   brewster.csv   angulo de incidencia (grados), I_p, I_s
%   malus.csv      angulo del analizador (grados), I
% Las intensidades del vector de Stokes se escriben mas abajo, en la parte 3.
% Si no estan, usa los datos de ejemplo: simulados, con OTRO vidrio (n = 1,62) y otros estados de polarizacion.
clear; close all;

%% 1. Angulo de Brewster y ajuste de Fresnel
f1 = 'brewster.csv';
if ~isfile(f1)
    f1 = fullfile('..', 'datos', 'brewster_ejemplo.csv');
end
fprintf('Datos: %s\n', f1);
D = readmatrix(f1);
th = D(:,1);  Ip = D(:,2);  Is = D(:,3);
[~, k] = min(Ip);
fprintf('Minimo de I_p en %.0f grados  ->  n = tan(theta_B) = %.2f\n', th(k), tand(th(k)));
% Modelo de Fresnel (aire -> vidrio de indice n). Parametros p = [K, n, fondo]
t = deg2rad(th);
tt = @(t, n) asin(sin(t) / n);                                 % angulo de refraccion
rp2 = @(t, n) (tan(t - tt(t, n)) ./ tan(t + tt(t, n))).^2;
rs2 = @(t, n) (sin(t - tt(t, n)) ./ sin(t + tt(t, n))).^2;
resid = @(p) [p(1)*rp2(t, p(2)) + p(3) - Ip; p(1)*rs2(t, p(2)) + p(3) - Is];
p = fminsearch(@(p) sum(resid(p).^2), [max(Is), 1.5, 0]);
% Incertidumbres de los parametros a partir del jacobiano numerico
r0 = resid(p);
J = zeros(numel(r0), numel(p));
for k = 1:numel(p)
    dp = zeros(size(p));  dp(k) = 1e-6 * max(abs(p(k)), 1);
    J(:,k) = (resid(p + dp) - r0) / dp(k);
end
C = inv(J' * J) * sum(r0.^2) / (numel(r0) - numel(p));
dp_err = sqrt(diag(C))';
fprintf('Ajuste de Fresnel: n = %.3f +/- %.3f  ->  theta_B = %.1f grados\n', p(2), dp_err(2), atand(p(2)));
tf = linspace(0.5, 89.5, 300)';
figure;
plot(th, Ip, 'bo', th, Is, 'rs', tf, p(1)*rp2(deg2rad(tf), p(2)) + p(3), 'b-', tf, p(1)*rs2(deg2rad(tf), p(2)) + p(3), 'r-');
xlabel('angulo de incidencia (grados)'); ylabel('I'); grid on;
legend('I_p', 'I_s', 'Fresnel p', 'Fresnel s', 'Location', 'northwest');

%% 2. Ley de Malus
f2 = 'malus.csv';
if ~isfile(f2)
    f2 = fullfile('..', 'datos', 'malus_ejemplo.csv');
end
fprintf('Datos: %s\n', f2);
D2 = readmatrix(f2);
a = D2(:,1);  I = D2(:,2);
% Modelo: I = A*cos^2(a - a0) + Imin (polarizadores reales: Imin > 0 y cero desplazado)
resid = @(p) p(1)*cosd(a - p(2)).^2 + p(3) - I;
p = fminsearch(@(p) sum(resid(p).^2), [max(I), 0, min(I)]);
% Incertidumbres de los parametros a partir del jacobiano numerico
r0 = resid(p);
J = zeros(numel(r0), numel(p));
for k = 1:numel(p)
    dp = zeros(size(p));  dp(k) = 1e-6 * max(abs(p(k)), 1);
    J(:,k) = (resid(p + dp) - r0) / dp(k);
end
C = inv(J' * J) * sum(r0.^2) / (numel(r0) - numel(p));
dp_err = sqrt(diag(C))';
fprintf('Malus: A = %.1f +/- %.1f,  cero del analizador a0 = %.1f +/- %.1f grados,  Imin = %.1f +/- %.1f\n', ...
        p(1), dp_err(1), p(2), dp_err(2), p(3), dp_err(3));
fprintf('Razon de extincion Imin/Imax = %.3f\n', p(3) / (p(1) + p(3)));
af = linspace(min(a), max(a), 300);
figure;
subplot(2,1,1);
plot(a, I, 'o', af, p(1)*cosd(af - p(2)).^2 + p(3), '-');
ylabel('I'); grid on; title('Ley de Malus');
subplot(2,1,2);
plot(a, resid(p), 'o-');
xlabel('angulo del analizador (grados)'); ylabel('residuo'); grid on;

%% 3. Vector de Stokes
% Seis medidas por caso, como en la Parte III del guion: S0 = I_H + I_V, S1 = I_H - I_V,
% S2 = I_+45 - I_-45, S3 = I_CD - I_CI. Las sumas de cada pareja deberian ser iguales a S0;
% si falta una medida, use la ec. de cuatro medidas del guion (por ejemplo I_CI = S0 - I_CD).
% Escriba sus medidas: una fila por caso, columnas [I_H, I_V, I_+45, I_-45, I_CD, I_CI]
% (los de ejemplo son simulados: lineal a +30 grados y una eliptica)
casos = {'caso A', 'caso B'};
Imed = [1276  424  1588  116   853  846;
        1271  428  1220  480  1489  214];
for k = 1:size(Imed, 1)
    I = Imed(k,:);
    S = [I(1) + I(2), I(1) - I(2), I(3) - I(4), I(5) - I(6)];
    s = S / S(1);                                            % normalizado
    P = sqrt(s(2)^2 + s(3)^2 + s(4)^2);                      % grado de polarizacion
    psi = 0.5 * atan2d(s(3), s(2));                          % orientacion de la elipse
    chi = 0.5 * asind(s(4) / P);                             % elipticidad
    fprintf('%s: s = (%.2f, %.2f, %.2f, %.2f),  P = %.2f,  psi = %.1f, chi = %.1f grados\n', casos{k}, s, P, psi, chi);
    fprintf('   sumas de cada pareja: %.0f, %.0f, %.0f\n', I(1) + I(2), I(3) + I(4), I(5) + I(6));
end

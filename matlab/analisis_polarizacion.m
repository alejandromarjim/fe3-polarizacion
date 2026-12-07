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

%% 3. Vector de Stokes con cuatro medidas
% Con polarizadores ideales, I_H + I_V = I_total, I_45 + I_-45 = I_total e I_CD + I_CI = I_total,
% asi que bastan cuatro medidas: S1 = I_total - 2*I_V, S2 = 2*I_45 - I_total, S3 = 2*I_CD - I_total.
% Escriba sus medidas: una fila por caso, columnas [I_total, I_V, I_45, I_CD]
% (los de ejemplo son simulados: lineal a +30 grados y una eliptica)
casos = {'caso A', 'caso B'};
Imed = [1850  466  1722  921;
        1850  459  1331  1613];
for k = 1:size(Imed, 1)
    It = Imed(k,1);  IV = Imed(k,2);  I45 = Imed(k,3);  ICD = Imed(k,4);
    S = [It, It - 2*IV, 2*I45 - It, 2*ICD - It] / It;      % normalizado
    P = sqrt(S(2)^2 + S(3)^2 + S(4)^2);                      % grado de polarizacion
    psi = 0.5 * atan2d(S(3), S(2));                          % orientacion de la elipse
    chi = 0.5 * asind(S(4) / P);                             % elipticidad
    fprintf('%s: S = (%.2f, %.2f, %.2f, %.2f),  P = %.2f,  psi = %.1f, chi = %.1f grados\n', casos{k}, S, P, psi, chi);
end

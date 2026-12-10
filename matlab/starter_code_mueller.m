function starter_code_mueller
% Codigo de partida para la tarea computacional:
% el polarimetro con matrices de Mueller
% Fisica Experimental III - UCLM
% Ejecutelo escribiendo starter_code_mueller en la ventana
% de comandos. No necesita toolboxes.
%
% Ya funciona:
%   - la matriz de Mueller de un polarizador real (k1, k2)
%   - las cuatro medidas lineales del protocolo de la Parte III
%   - el caso A ideal (sale s1 = -1, s2 = 0)
%   - la trayectoria del campo E(t) para unos E0x, E0y y delta
% Lo que falta (lo que pide el guion; busque los TODO):
%   1. Pasar de (s1, s2, s3) a E0x, E0y y delta, dibujar sus
%      dos estados y marcar el sentido de giro.
%   2. La matriz de la lamina retardadora, las dos medidas
%      circulares y el caso B ideal.
%   3. Barrer el giro de la primera lamina y su retardo, y
%      dibujar s1, s2, s3 y P.
%   4. Monte Carlo con sus seis medidas: histograma de P y
%      fraccion de muestras con P > 1.

%% 1. Casos ideales
S_laser = [1; 0; 0; 0];              % luz natural
S_A = polarizador(pi/2) * S_laser;   % caso A
[s, P] = stokes(medidas(S_A));
fprintf('Caso A ideal: s = (%.3f, %.3f, %.3f, %.3f), P = %.3f\n', s, P);
% Sale P = NaN porque faltan las medidas circulares (TODO 2)
S_B = lamina(-pi/4, pi/2) * S_A;     % caso B
[s, P] = stokes(medidas(S_B));
fprintf('Caso B ideal: s = (%.3f, %.3f, %.3f, %.3f), P = %.3f\n', s, P);
% TODO 2: con la lamina bien escrita debe salir (1, 0, 0, 1)

% La elipse. Ejemplo: E0x = E0y y delta = pi/4
[Ex, Ey] = trayectoria(1/sqrt(2), 1/sqrt(2), pi/4);
figure; plot(Ex, Ey, 'b-', 'LineWidth', 2); hold on;
plot(Ex(1), Ey(1), 'ko');            % posicion en t = 0
axis equal; grid on; xlabel('E_x'); ylabel('E_y');
% TODO 1: a partir de sus s1, s2, s3 medidos (casos A y B):
%   E0x = sqrt((1 + s1)/2), E0y = sqrt((1 - s1)/2),
%   delta = atan2(s3, s2)
% y dibuje las dos elipses. Marque el sentido de giro, por
% ejemplo con quiver(Ex(1), Ey(1), Ex(6)-Ex(1), Ey(6)-Ey(1)).
% Compruebe que delta = +pi/2 gira como dice el guion para
% la luz dextrogira.

%% 2. Imperfecciones
epsg = linspace(-10, 10, 41);        % giro (grados)
s_eps = zeros(numel(epsg), 4);  P_eps = zeros(numel(epsg), 1);
for i = 1:numel(epsg)
    S = lamina(-pi/4 + epsg(i)*pi/180, pi/2) * S_A;
    [s_eps(i, :), P_eps(i)] = stokes(medidas(S));
end
% TODO 3: dibuje s1, s2, s3 y P frente a epsg. Despues haga
% lo mismo frente a la longitud de onda, de 450 a 700 nm,
% con Gamma = (pi/2)*lam_diseno/lam en las DOS laminas (la
% que prepara la luz y la del analizador), y con el k2/k1 de
% sus polarizadores en medidas(...).
% Pregunta: ?cual de las tres imperfecciones explica mejor
% lo que midio en el caso B? ?Puede salir P < 1 con luz
% totalmente polarizada?
lam_diseno = 632.8e-9;     %#ok<NASGU> ponga la de su lamina

%% 3. Incertidumbre por Monte Carlo
% Sus medidas del caso B: medias y desviaciones (uW).
% Las de ejemplo son SIMULADAS (una luz eliptica).
I_med = [1271 428 1220 480 1489 214];
dI = [15 8 14 9 16 6];
N = 1e5;  %#ok<NASGU>
[s, P] = stokes(I_med);
fprintf('Con las medias: s = (%.3f, %.3f, %.3f, %.3f), P = %.4f\n', s, P);
% TODO 4: muestras = I_med + dI .* randn(N, 6);
% Calcule s1, s2, s3 y P de cada fila (con operaciones sobre
% columnas, sin bucle), dibuje el histograma de P y calcule
% la media y la desviacion tipica de cada magnitud y la
% fraccion de muestras con P > 1. Compare con la
% propagacion lineal de incertidumbres.
end

function M = polarizador(theta, k1, k2)
% Matriz de Mueller de un polarizador lineal real.
% theta: eje de transmision desde la horizontal (rad).
% k1, k2: transmitancias (en intensidad) en el eje de paso y
% en el de extincion; ideal: k1 = 1, k2 = 0.
if nargin < 2, k1 = 1; k2 = 0; end
c = cos(2*theta);  s = sin(2*theta);
a = k1 + k2;  b = k1 - k2;  r = 2*sqrt(k1*k2);
M = 0.5 * [a,   b*c,             b*s,             0;
           b*c, a*c^2 + r*s^2,   (a - r)*c*s,     0;
           b*s, (a - r)*c*s,     a*s^2 + r*c^2,   0;
           0,   0,               0,               r];
end

function M = lamina(phi, Gamma) %#ok<INUSD>
% Matriz de Mueller de una lamina retardadora.
% phi: eje rapido desde la horizontal (rad).
% Gamma: retardo (rad); pi/2 para una lamina lambda/4.
% TODO 2: escriba aqui la matriz del guion. Mientras tanto
% devuelve la identidad (como si no hubiera lamina)
M = eye(4);
end

function I = medidas(S, k1, k2, Gamma_a) %#ok<INUSD>
% Las seis intensidades de la Parte III para la luz S que
% llega al analizador: I_H, I_V, I_+45, I_-45, I_CD, I_CI.
% Gamma_a: retardo de la lamina que va delante del analizador.
if nargin < 2, k1 = 1; k2 = 0; end
if nargin < 4, Gamma_a = pi/2; end %#ok<NASGU>
ang = [0 90 45 -45];
I = nan(1, 6);
for j = 1:4
    out = polarizador(ang(j)*pi/180, k1, k2) * S;
    I(j) = out(1);                 % el detector mide S0
end
% TODO 2: I(5) = I_CD e I(6) = I_CI: lamina(0, Gamma_a) (eje
% rapido horizontal) delante del analizador a +45 y a -45
end

function [s, P] = stokes(I)
% Vector de Stokes normalizado y grado de polarizacion
S = [I(1) + I(2); I(1) - I(2); I(3) - I(4); I(5) - I(6)];
s = S / S(1);
P = sqrt(s(2)^2 + s(3)^2 + s(4)^2);
end

function [Ex, Ey] = trayectoria(E0x, E0y, delta)
% Campo electrico durante un periodo (convenio del guion:
% Ex = E0x cos wt, Ey = E0y cos(wt + delta))
wt = linspace(0, 2*pi, 200);
Ex = E0x * cos(wt);  Ey = E0y * cos(wt + delta);
end

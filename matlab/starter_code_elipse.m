function starter_code_elipse
% Codigo de partida para la herramienta computacional: simulador de la elipse de polarizacion
% Fisica Experimental III - UCLM
%
% Ejecutelo escribiendo starter_code_elipse en la ventana de comandos.
% Ya funciona: con E0x = E0y = 1 fijos, el deslizador cambia el desfase delta y se redibuja
% la trayectoria Ex(t) = E0x*cos(wt), Ey(t) = E0y*cos(wt + delta).
%
% Lo que falta (lo que pide el guion):
%   1. Dos deslizadores mas, para E0x y E0y (de 0 a 1).
%   2. Mostrar los parametros de Stokes normalizados (formulas del guion).
%   3. Animar un punto que recorra la elipse (un bucle con drawnow y pause).
%   4. Decir el sentido de giro y buscar la polarizacion circular dextrogira.
% Si prefiere App Designer, la funcion dibujar le sirve tal cual.

fig = figure('Name', 'Elipse de polarizacion', 'NumberTitle', 'off', 'Position', [200 150 520 600]);
ax = axes('Parent', fig, 'Position', [0.12 0.3 0.8 0.65]);
uicontrol(fig, 'Style', 'text', 'String', 'desfase delta (rad)', ...
          'Units', 'normalized', 'Position', [0.05 0.13 0.4 0.05]);
hd = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 2*pi, 'Value', pi/4, ...
               'Units', 'normalized', 'Position', [0.45 0.14 0.5 0.05]);
% TODO 1: deslizadores para E0x y E0y
set(hd, 'Callback', @(src, evento) dibujar(ax, 1, 1, get(src, 'Value')));
dibujar(ax, 1, 1, get(hd, 'Value'));
end

function dibujar(ax, E0x, E0y, delta)
% Dibuja la trayectoria del campo electrico durante un periodo
wt = linspace(0, 2*pi, 200);
Ex = E0x * cos(wt);
Ey = E0y * cos(wt + delta);
plot(ax, Ex, Ey, 'b-', 'LineWidth', 2);
axis(ax, [-1.1 1.1 -1.1 1.1]);  axis(ax, 'square');  grid(ax, 'on');
xlabel(ax, 'E_x');  ylabel(ax, 'E_y');
title(ax, sprintf('E_{0x} = %.2f,  E_{0y} = %.2f,  \\delta = %.2f rad', E0x, E0y, delta));
% TODO 2: calcular S0, S1, S2, S3 y mostrarlos (por ejemplo con text o en un uicontrol de texto)
end

function starter_code_ellipse
% Starter code for the computational tool: polarisation ellipse simulator
% Experimental Physics III - UCLM
%
% Run it by typing starter_code_ellipse in the Command Window.
% It already works: with E0x = E0y = 1 fixed, the slider changes the phase difference delta and redraws
% the path Ex(t) = E0x*cos(wt), Ey(t) = E0y*cos(wt + delta).
%
% What is missing (what the lab script asks for):
%   1. Two more sliders, for E0x and E0y (from 0 to 1).
%   2. Show the normalised Stokes parameters (formulas in the lab script).
%   3. Animate a point that goes round the ellipse (a loop with drawnow and pause).
%   4. Show the sense of rotation and find right-handed circular polarisation.
% If you prefer App Designer, the dibujar function works as it is.

fig = figure('Name', 'Polarisation ellipse', 'NumberTitle', 'off', 'Position', [200 150 520 600]);
ax = axes('Parent', fig, 'Position', [0.12 0.3 0.8 0.65]);
uicontrol(fig, 'Style', 'text', 'String', 'phase difference delta (rad)', ...
          'Units', 'normalized', 'Position', [0.05 0.13 0.4 0.05]);
hd = uicontrol(fig, 'Style', 'slider', 'Min', 0, 'Max', 2*pi, 'Value', pi/4, ...
               'Units', 'normalized', 'Position', [0.45 0.14 0.5 0.05]);
% TODO 1: sliders for E0x and E0y
set(hd, 'Callback', @(src, evento) dibujar(ax, 1, 1, get(src, 'Value')));
dibujar(ax, 1, 1, get(hd, 'Value'));
end

function dibujar(ax, E0x, E0y, delta)
% Draws the path of the electric field over one period
wt = linspace(0, 2*pi, 200);
Ex = E0x * cos(wt);
Ey = E0y * cos(wt + delta);
plot(ax, Ex, Ey, 'b-', 'LineWidth', 2);
axis(ax, [-1.1 1.1 -1.1 1.1]);  axis(ax, 'square');  grid(ax, 'on');
xlabel(ax, 'E_x');  ylabel(ax, 'E_y');
title(ax, sprintf('E_{0x} = %.2f,  E_{0y} = %.2f,  \\delta = %.2f rad', E0x, E0y, delta));
% TODO 2: compute S0, S1, S2, S3 and show them (for example with text or in a text uicontrol)
end

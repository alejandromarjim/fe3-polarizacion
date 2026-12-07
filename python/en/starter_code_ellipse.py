# Starter code for the computational tool: polarisation ellipse simulator
# Experimental Physics III - UCLM
# Run it with:  python starter_code_ellipse.py
# It already works: with E0x = E0y = 1 fixed, the slider changes the phase difference delta and redraws
# the path Ex(t) = E0x*cos(wt), Ey(t) = E0y*cos(wt + delta).
#
# What is missing (what the lab script asks for):
#   1. Two more sliders, for E0x and E0y (from 0 to 1).
#   2. Show the normalised Stokes parameters (formulas in the lab script).
#   3. Animate a point that goes round the ellipse (matplotlib.animation.FuncAnimation).
#   4. Show the sense of rotation and find right-handed circular polarisation.
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

wt = np.linspace(0, 2 * np.pi, 200)


def trayectoria(E0x, E0y, delta):
    """Electric field over one period"""
    return E0x * np.cos(wt), E0y * np.cos(wt + delta)


fig, ax = plt.subplots(figsize=(5, 6))
fig.subplots_adjust(bottom=0.25)
Ex, Ey = trayectoria(1, 1, np.pi / 4)
linea, = ax.plot(Ex, Ey, 'b-', lw=2)
ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1); ax.set_aspect('equal'); ax.grid()
ax.set_xlabel('E$_x$'); ax.set_ylabel('E$_y$')

eje_delta = fig.add_axes([0.2, 0.1, 0.65, 0.04])
s_delta = Slider(eje_delta, r'$\delta$ (rad)', 0, 2 * np.pi, valinit=np.pi / 4)
# TODO 1: sliders for E0x and E0y (fig.add_axes and Slider, like the delta one)


def actualizar(valor):
    """Runs when the slider moves"""
    E0x, E0y, delta = 1, 1, s_delta.val
    Ex, Ey = trayectoria(E0x, E0y, delta)
    linea.set_data(Ex, Ey)
    ax.set_title(f'E0x = {E0x:.2f},  E0y = {E0y:.2f},  delta = {delta:.2f} rad')
    # TODO 2: compute S0, S1, S2, S3 and show them (for example with ax.text or in the title)
    fig.canvas.draw_idle()


s_delta.on_changed(actualizar)
actualizar(None)
plt.show()

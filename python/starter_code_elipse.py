# Codigo de partida para la herramienta computacional: simulador de la elipse de polarizacion
# Fisica Experimental III - UCLM
# Ejecutelo con:  python starter_code_elipse.py
# Ya funciona: con E0x = E0y = 1 fijos, el deslizador cambia el desfase delta y se redibuja
# la trayectoria Ex(t) = E0x*cos(wt), Ey(t) = E0y*cos(wt + delta).
#
# Lo que falta (lo que pide el guion):
#   1. Dos deslizadores mas, para E0x y E0y (de 0 a 1).
#   2. Mostrar los parametros de Stokes normalizados (formulas del guion).
#   3. Animar un punto que recorra la elipse (matplotlib.animation.FuncAnimation).
#   4. Decir el sentido de giro y buscar la polarizacion circular dextrogira.
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import Slider

wt = np.linspace(0, 2 * np.pi, 200)


def trayectoria(E0x, E0y, delta):
    """Campo electrico durante un periodo"""
    return E0x * np.cos(wt), E0y * np.cos(wt + delta)


fig, ax = plt.subplots(figsize=(5, 6))
fig.subplots_adjust(bottom=0.25)
Ex, Ey = trayectoria(1, 1, np.pi / 4)
linea, = ax.plot(Ex, Ey, 'b-', lw=2)
ax.set_xlim(-1.1, 1.1); ax.set_ylim(-1.1, 1.1); ax.set_aspect('equal'); ax.grid()
ax.set_xlabel('E$_x$'); ax.set_ylabel('E$_y$')

eje_delta = fig.add_axes([0.2, 0.1, 0.65, 0.04])
s_delta = Slider(eje_delta, r'$\delta$ (rad)', 0, 2 * np.pi, valinit=np.pi / 4)
# TODO 1: deslizadores para E0x y E0y (fig.add_axes y Slider, como el de delta)


def actualizar(valor):
    """Se ejecuta al mover el deslizador"""
    E0x, E0y, delta = 1, 1, s_delta.val
    Ex, Ey = trayectoria(E0x, E0y, delta)
    linea.set_data(Ex, Ey)
    ax.set_title(f'E0x = {E0x:.2f},  E0y = {E0y:.2f},  delta = {delta:.2f} rad')
    # TODO 2: calcular S0, S1, S2, S3 y mostrarlos (por ejemplo con ax.text o en el titulo)
    fig.canvas.draw_idle()


s_delta.on_changed(actualizar)
actualizar(None)
plt.show()

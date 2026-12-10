# Codigo de partida para la tarea computacional:
# el polarimetro con matrices de Mueller
# Fisica Experimental III - UCLM
# Necesita: numpy y matplotlib. Ejecutelo con:
#     python starter_code_mueller.py
#
# Ya funciona:
#   - la matriz de Mueller de un polarizador real (k1, k2)
#   - las cuatro medidas lineales del protocolo de la Parte III
#   - el caso A ideal (sale s1 = -1, s2 = 0)
#   - la trayectoria del campo E(t) para unos E0x, E0y y delta
# Lo que falta (lo que pide el guion; busque los TODO):
#   1. Pasar de (s1, s2, s3) a E0x, E0y y delta, dibujar sus
#      dos estados y marcar el sentido de giro.
#   2. La matriz de la lamina retardadora, las dos medidas
#      circulares y el caso B ideal.
#   3. Barrer el giro de la primera lamina y su retardo, y
#      dibujar s1, s2, s3 y P.
#   4. Monte Carlo con sus seis medidas: histograma de P y
#      fraccion de muestras con P > 1.
import numpy as np
import matplotlib.pyplot as plt


def polarizador(theta, k1=1.0, k2=0.0):
    """Matriz de Mueller de un polarizador lineal real.
    theta: eje de transmision desde la horizontal (rad).
    k1, k2: transmitancias (en intensidad) en el eje de
    paso y en el de extincion; ideal: k1 = 1, k2 = 0."""
    c, s = np.cos(2 * theta), np.sin(2 * theta)
    a, b, r = k1 + k2, k1 - k2, 2 * np.sqrt(k1 * k2)
    return 0.5 * np.array([
        [a,     b * c,                 b * s,                 0],
        [b * c, a * c**2 + r * s**2,   (a - r) * c * s,       0],
        [b * s, (a - r) * c * s,       a * s**2 + r * c**2,   0],
        [0,     0,                     0,                     r]])


def lamina(phi, Gamma):
    """Matriz de Mueller de una lamina retardadora.
    phi: eje rapido desde la horizontal (rad).
    Gamma: retardo (rad); pi/2 para una lamina lambda/4."""
    # TODO 2: escriba aqui la matriz del guion. Mientras
    # tanto devuelve la identidad (como si no hubiera lamina)
    return np.eye(4)


def medidas(S, k1=1.0, k2=0.0, Gamma_a=np.pi / 2):
    """Las seis intensidades de la Parte III para la luz S
    que llega al analizador: I_H, I_V, I_+45, I_-45, I_CD, I_CI.
    Gamma_a: retardo de la lamina que va delante del analizador."""
    I = []
    for ang in [0, 90, 45, -45]:
        A = polarizador(np.radians(ang), k1, k2)
        I.append((A @ S)[0])         # el detector mide S0
    # TODO 2: I_CD e I_CI: lamina(0, Gamma_a) (eje rapido
    # horizontal) delante del analizador a +45 y a -45
    I += [np.nan, np.nan]
    return np.array(I)


def stokes(I):
    """Vector de Stokes normalizado y grado de polarizacion"""
    S = np.array([I[0] + I[1], I[0] - I[1],
                  I[2] - I[3], I[4] - I[5]])
    s = S / S[0]
    return s, np.sqrt(s[1]**2 + s[2]**2 + s[3]**2)

S_laser = np.array([1.0, 0, 0, 0])     # luz natural
S_A = polarizador(np.pi / 2) @ S_laser   # caso A
s, P = stokes(medidas(S_A))
print('Caso A ideal: s =', np.round(s, 3), ' P =', P)
# Sale P = nan porque faltan las medidas circulares (TODO 2)

S_B = lamina(-np.pi / 4, np.pi / 2) @ S_A    # caso B
s, P = stokes(medidas(S_B))
print('Caso B ideal: s =', np.round(s, 3), ' P =', P)
# TODO 2: con la lamina bien escrita debe salir (1, 0, 0, 1)

def trayectoria(E0x, E0y, delta, n=200):
    """Campo electrico durante un periodo (convenio del
    guion: Ex = E0x cos wt, Ey = E0y cos(wt + delta))"""
    wt = np.linspace(0, 2 * np.pi, n)
    return E0x * np.cos(wt), E0y * np.cos(wt + delta)


# Ejemplo: E0x = E0y y delta = pi/4 (una elipse inclinada)
Ex, Ey = trayectoria(1 / np.sqrt(2), 1 / np.sqrt(2), np.pi / 4)
fig, ax = plt.subplots(figsize=(4.5, 4.5))
ax.plot(Ex, Ey, 'b-', lw=2)
ax.plot(Ex[0], Ey[0], 'ko')        # posicion en t = 0
ax.set_aspect('equal'); ax.grid()
ax.set_xlabel('$E_x$'); ax.set_ylabel('$E_y$')
# TODO 1: a partir de sus s1, s2, s3 medidos (casos A y B):
#   E0x = sqrt((1 + s1)/2), E0y = sqrt((1 - s1)/2),
#   delta = arctan2(s3, s2)
# y dibuje las dos elipses. Marque el sentido de giro, por
# ejemplo con ax.annotate y una flecha de Ex[0], Ey[0] a
# Ex[5], Ey[5]. Compruebe que delta = +pi/2 gira como dice
# el guion para la luz dextrogira.
plt.show()

eps = np.radians(np.linspace(-10, 10, 41))   # giro (rad)
s_eps = np.zeros((eps.size, 4))
P_eps = np.zeros(eps.size)
for i, e in enumerate(eps):
    S = lamina(-np.pi / 4 + e, np.pi / 2) @ S_A
    s_eps[i], P_eps[i] = stokes(medidas(S))
# TODO 3: dibuje s1, s2, s3 y P frente a eps (en grados).
# Despues haga lo mismo frente a la longitud de onda, de
# 450 a 700 nm, con Gamma = (pi/2)*lam_diseno/lam en las DOS
# laminas (la que prepara la luz y la del analizador), y
# con el k2/k1 de sus polarizadores en medidas(...).
# Pregunta: ?cual de las tres imperfecciones explica mejor
# lo que midio en el caso B? ?Puede salir P < 1 con luz
# totalmente polarizada?
lam_diseno = 632.8e-9      # ponga la de su lamina

# Sus medidas del caso B: medias y desviaciones (uW).
# Los de ejemplo son SIMULADOS (una luz eliptica).
I_med = np.array([1271, 428, 1220, 480, 1489, 214.0])
dI = np.array([15, 8, 14, 9, 16, 6.0])
N = 100_000
rng = np.random.default_rng(1)
s, P = stokes(I_med)
print('Con las medias: s =', np.round(s, 3),
      ' P =', round(P, 4))
# TODO 4: muestras = I_med + dI * rng.standard_normal((N, 6))
# Calcule s1, s2, s3 y P de cada fila (con operaciones sobre
# columnas, sin bucle), dibuje el histograma de P y
# calcule la media y la desviacion tipica de cada magnitud
# y la fraccion de muestras con P > 1. Compare con la
# propagacion lineal de incertidumbres.

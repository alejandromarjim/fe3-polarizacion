# Polarizacion: angulo de Brewster y ecuaciones de Fresnel, ley de Malus y vector de Stokes
# Fisica Experimental III - UCLM. Version en Python de analisis_polarizacion.m
# Necesita: numpy, scipy, matplotlib
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

CARPETAS = ['.', '..', os.path.join('..', 'datos'),
            os.path.join('..', '..'), os.path.join('..', '..', 'datos')]


def buscar(*nombres):
    """Primer archivo que exista: sus datos y, si no estan, los de ejemplo"""
    for nombre in nombres:
        for carpeta in CARPETAS:
            ruta = os.path.join(carpeta, nombre)
            if os.path.exists(ruta):
                return ruta
    raise FileNotFoundError(nombres[0])


# --- 1. Angulo de Brewster y ajuste de Fresnel
f1 = buscar('brewster.csv', 'brewster_ejemplo.csv')
print('Datos:', f1)
th, Ip, Is = np.loadtxt(f1, delimiter=',', skiprows=1, unpack=True)
k = np.argmin(Ip)
print(f'Minimo de I_p en {th[k]:.0f} grados  ->  n = tan(theta_B) = {np.tan(np.radians(th[k])):.2f}')


def rp2(t, n):
    tt = np.arcsin(np.sin(t) / n)          # angulo de refraccion
    return (np.tan(t - tt) / np.tan(t + tt))**2


def rs2(t, n):
    tt = np.arcsin(np.sin(t) / n)
    return (np.sin(t - tt) / np.sin(t + tt))**2


def modelo(t2, K, n, fondo):
    """Las dos curvas seguidas: primero p y luego s"""
    t = t2[:t2.size // 2]
    return np.concatenate([K * rp2(t, n) + fondo, K * rs2(t, n) + fondo])


t = np.radians(th)
p, C = curve_fit(modelo, np.concatenate([t, t]), np.concatenate([Ip, Is]), p0=[Is.max(), 1.5, 0])
dp = np.sqrt(np.diag(C))
print(f'Ajuste de Fresnel: n = {p[1]:.3f} +/- {dp[1]:.3f}  ->  theta_B = {np.degrees(np.arctan(p[1])):.1f} grados')
tf = np.radians(np.linspace(0.5, 89.5, 300))
plt.figure()
plt.plot(th, Ip, 'bo', label='I$_p$')
plt.plot(th, Is, 'rs', label='I$_s$')
plt.plot(np.degrees(tf), p[0] * rp2(tf, p[1]) + p[2], 'b-', label='Fresnel p')
plt.plot(np.degrees(tf), p[0] * rs2(tf, p[1]) + p[2], 'r-', label='Fresnel s')
plt.xlabel('angulo de incidencia (grados)'); plt.ylabel('I'); plt.grid(); plt.legend()
plt.show()

# --- 2. Ley de Malus
f2 = buscar('malus.csv', 'malus_ejemplo.csv')
a, I = np.loadtxt(f2, delimiter=',', skiprows=1, unpack=True)


def malus(a, A, a0, Imin):
    """Polarizadores reales: Imin > 0 y cero desplazado"""
    return A * np.cos(np.radians(a - a0))**2 + Imin


p, C = curve_fit(malus, a, I, p0=[I.max(), 0, I.min()])
dp = np.sqrt(np.diag(C))
print(f'Malus: A = {p[0]:.1f} +/- {dp[0]:.1f},  cero del analizador a0 = {p[1]:.1f} +/- {dp[1]:.1f} grados,  Imin = {p[2]:.1f} +/- {dp[2]:.1f}')
print(f'Razon de extincion Imin/Imax = {p[2]/(p[0]+p[2]):.3f}')
af = np.linspace(a.min(), a.max(), 300)
fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
ax1.plot(a, I, 'o', af, malus(af, *p), '-'); ax1.set_ylabel('I'); ax1.grid(); ax1.set_title('Ley de Malus')
ax2.plot(a, I - malus(a, *p), 'o-'); ax2.set_ylabel('residuo'); ax2.grid()
ax2.set_xlabel('angulo del analizador (grados)')
plt.show()

# --- 3. Vector de Stokes
# Seis medidas por caso, como en la Parte III del guion: S0 = I_H + I_V, S1 = I_H - I_V,
# S2 = I_+45 - I_-45, S3 = I_CD - I_CI. Las sumas de cada pareja deberian ser iguales a S0;
# si falta una medida, use la ec. de cuatro medidas del guion (por ejemplo I_CI = S0 - I_CD).
# Escriba sus medidas: [I_H, I_V, I_+45, I_-45, I_CD, I_CI] para cada caso
# (los de ejemplo son simulados: lineal a +30 grados y una eliptica)
casos = {'caso A': [1276, 424, 1588, 116, 853, 846],
         'caso B': [1271, 428, 1220, 480, 1489, 214]}
for nombre, I in casos.items():
    S = np.array([I[0] + I[1], I[0] - I[1], I[2] - I[3], I[4] - I[5]])
    s = S / S[0]                                                         # normalizado
    P = np.sqrt(s[1]**2 + s[2]**2 + s[3]**2)                            # grado de polarizacion
    psi = 0.5 * np.degrees(np.arctan2(s[2], s[1]))                      # orientacion de la elipse
    chi = 0.5 * np.degrees(np.arcsin(s[3] / P))                         # elipticidad
    print(f'{nombre}: s = ({s[0]:.2f}, {s[1]:.2f}, {s[2]:.2f}, {s[3]:.2f}),  P = {P:.2f},  psi = {psi:.1f}, chi = {chi:.1f} grados')
    print(f'   sumas de cada pareja: {I[0]+I[1]:.0f}, {I[2]+I[3]:.0f}, {I[4]+I[5]:.0f}')

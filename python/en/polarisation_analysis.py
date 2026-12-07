# Polarisation: Brewster angle and Fresnel equations, Malus law and Stokes vector
# Experimental Physics III - UCLM. Python version of polarisation_analysis.m
# Requires: numpy, scipy, matplotlib
import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

CARPETAS = ['.', '..', os.path.join('..', 'datos'),
            os.path.join('..', '..'), os.path.join('..', '..', 'datos')]


def buscar(*nombres):
    """First file that exists: your data and, if they are not there, the sample data"""
    for nombre in nombres:
        for carpeta in CARPETAS:
            ruta = os.path.join(carpeta, nombre)
            if os.path.exists(ruta):
                return ruta
    raise FileNotFoundError(nombres[0])


# --- 1. Brewster angle and Fresnel fit
f1 = buscar('brewster.csv', 'brewster_ejemplo.csv')
print('Data:', f1)
th, Ip, Is = np.loadtxt(f1, delimiter=',', skiprows=1, unpack=True)
k = np.argmin(Ip)
print(f'Minimum of I_p at {th[k]:.0f} degrees  ->  n = tan(theta_B) = {np.tan(np.radians(th[k])):.2f}')


def rp2(t, n):
    tt = np.arcsin(np.sin(t) / n)          # refraction angle
    return (np.tan(t - tt) / np.tan(t + tt))**2


def rs2(t, n):
    tt = np.arcsin(np.sin(t) / n)
    return (np.sin(t - tt) / np.sin(t + tt))**2


def modelo(t2, K, n, fondo):
    """Both curves one after the other: first p, then s"""
    t = t2[:t2.size // 2]
    return np.concatenate([K * rp2(t, n) + fondo, K * rs2(t, n) + fondo])


t = np.radians(th)
p, C = curve_fit(modelo, np.concatenate([t, t]), np.concatenate([Ip, Is]), p0=[Is.max(), 1.5, 0])
dp = np.sqrt(np.diag(C))
print(f'Fresnel fit: n = {p[1]:.3f} +/- {dp[1]:.3f}  ->  theta_B = {np.degrees(np.arctan(p[1])):.1f} degrees')
tf = np.radians(np.linspace(0.5, 89.5, 300))
plt.figure()
plt.plot(th, Ip, 'bo', label='I$_p$')
plt.plot(th, Is, 'rs', label='I$_s$')
plt.plot(np.degrees(tf), p[0] * rp2(tf, p[1]) + p[2], 'b-', label='Fresnel p')
plt.plot(np.degrees(tf), p[0] * rs2(tf, p[1]) + p[2], 'r-', label='Fresnel s')
plt.xlabel('angle of incidence (degrees)'); plt.ylabel('I'); plt.grid(); plt.legend()
plt.show()

# --- 2. Malus law
f2 = buscar('malus.csv', 'malus_ejemplo.csv')
a, I = np.loadtxt(f2, delimiter=',', skiprows=1, unpack=True)


def malus(a, A, a0, Imin):
    """Real polarisers: Imin > 0 and shifted zero"""
    return A * np.cos(np.radians(a - a0))**2 + Imin


p, C = curve_fit(malus, a, I, p0=[I.max(), 0, I.min()])
dp = np.sqrt(np.diag(C))
print(f'Malus: A = {p[0]:.1f} +/- {dp[0]:.1f},  analyser zero a0 = {p[1]:.1f} +/- {dp[1]:.1f} degrees,  Imin = {p[2]:.1f} +/- {dp[2]:.1f}')
print(f'Extinction ratio Imin/Imax = {p[2]/(p[0]+p[2]):.3f}')
af = np.linspace(a.min(), a.max(), 300)
fig, (ax1, ax2) = plt.subplots(2, 1, sharex=True)
ax1.plot(a, I, 'o', af, malus(af, *p), '-'); ax1.set_ylabel('I'); ax1.grid(); ax1.set_title('Malus law')
ax2.plot(a, I - malus(a, *p), 'o-'); ax2.set_ylabel('residual'); ax2.grid()
ax2.set_xlabel('analyser angle (degrees)')
plt.show()

# --- 3. Stokes vector with four measurements
# With ideal polarisers, I_H + I_V = I_total, I_45 + I_-45 = I_total and I_CD + I_CI = I_total,
# so four measurements are enough: S1 = I_total - 2*I_V, S2 = 2*I_45 - I_total, S3 = 2*I_CD - I_total.
# Write your measurements: [I_total, I_V, I_45, I_CD] for each case
# (the sample ones are simulated: linear at +30 degrees and an elliptical one)
casos = {'case A': [1850, 466, 1722, 921],
         'case B': [1850, 459, 1331, 1613]}
for nombre, (It, IV, I45, ICD) in casos.items():
    S = np.array([It, It - 2 * IV, 2 * I45 - It, 2 * ICD - It]) / It    # normalised
    P = np.sqrt(S[1]**2 + S[2]**2 + S[3]**2)                            # degree of polarisation
    psi = 0.5 * np.degrees(np.arctan2(S[2], S[1]))                      # ellipse orientation
    chi = 0.5 * np.degrees(np.arcsin(S[3] / P))                         # ellipticity
    print(f'{nombre}: S = ({S[0]:.2f}, {S[1]:.2f}, {S[2]:.2f}, {S[3]:.2f}),  P = {P:.2f},  psi = {psi:.1f}, chi = {chi:.1f} degrees')

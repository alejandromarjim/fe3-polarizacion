# Starter code for the computational task:
# the polarimeter with Mueller matrices
# Experimental Physics III - UCLM
# Requires: numpy and matplotlib. Run it with:
#     python starter_code_mueller.py
#
# It already works:
#   - the Mueller matrix of a real polariser (k1, k2)
#   - the four linear measurements of the Part III protocol
#   - the ideal case A (it gives s1 = -1, s2 = 0)
#   - the path of the field E(t) for given E0x, E0y, delta
# What is missing (what the lab script asks; look for TODO):
#   1. Go from (s1, s2, s3) to E0x, E0y and delta, draw your
#      two states and mark the sense of rotation.
#   2. The Mueller matrix of the retarder, the two circular
#      measurements and the ideal case B.
#   3. Sweep the rotation of the first plate and its
#      retardance, and plot s1, s2, s3 and P.
#   4. Monte Carlo with your six measurements: histogram of
#      P and fraction of samples with P > 1.
import numpy as np
import matplotlib.pyplot as plt


def polarizador(theta, k1=1.0, k2=0.0):
    """Mueller matrix of a real linear polariser.
    theta: transmission axis from the horizontal (rad).
    k1, k2: (intensity) transmittances along the pass
    axis and the extinction axis; ideal: k1 = 1, k2 = 0."""
    c, s = np.cos(2 * theta), np.sin(2 * theta)
    a, b, r = k1 + k2, k1 - k2, 2 * np.sqrt(k1 * k2)
    return 0.5 * np.array([
        [a,     b * c,                 b * s,                 0],
        [b * c, a * c**2 + r * s**2,   (a - r) * c * s,       0],
        [b * s, (a - r) * c * s,       a * s**2 + r * c**2,   0],
        [0,     0,                     0,                     r]])


def lamina(phi, Gamma):
    """Mueller matrix of a retarder (wave plate).
    phi: fast axis from the horizontal (rad).
    Gamma: retardance (rad); pi/2 for a lambda/4 plate."""
    # TODO 2: write here the matrix of the lab script. In
    # the meantime it returns the identity (as if no plate)
    return np.eye(4)


def medidas(S, k1=1.0, k2=0.0, Gamma_a=np.pi / 2):
    """The six intensities of Part III for the light S that
    reaches the analyser: I_H, I_V, I_+45, I_-45, I_CD, I_CI.
    Gamma_a: retardance of the plate in front of the analyser."""
    I = []
    for ang in [0, 90, 45, -45]:
        A = polarizador(np.radians(ang), k1, k2)
        I.append((A @ S)[0])         # the detector measures S0
    # TODO 2: I_CD and I_CI: lamina(0, Gamma_a) (fast axis
    # horizontal) in front of the analyser at +45 and -45
    I += [np.nan, np.nan]
    return np.array(I)


def stokes(I):
    """Normalised Stokes vector and degree of polarisation"""
    S = np.array([I[0] + I[1], I[0] - I[1],
                  I[2] - I[3], I[4] - I[5]])
    s = S / S[0]
    return s, np.sqrt(s[1]**2 + s[2]**2 + s[3]**2)

S_laser = np.array([1.0, 0, 0, 0])     # natural light
S_A = polarizador(np.pi / 2) @ S_laser   # case A
s, P = stokes(medidas(S_A))
print('Ideal case A: s =', np.round(s, 3), ' P =', P)
# P = nan because the circular measurements are missing (TODO 2)

S_B = lamina(-np.pi / 4, np.pi / 2) @ S_A    # case B
s, P = stokes(medidas(S_B))
print('Ideal case B: s =', np.round(s, 3), ' P =', P)
# TODO 2: with the plate written correctly it must give (1, 0, 0, 1)

def trayectoria(E0x, E0y, delta, n=200):
    """Electric field over one period (convention of the
    lab script: Ex = E0x cos wt, Ey = E0y cos(wt + delta))"""
    wt = np.linspace(0, 2 * np.pi, n)
    return E0x * np.cos(wt), E0y * np.cos(wt + delta)


# Example: E0x = E0y and delta = pi/4 (a tilted ellipse)
Ex, Ey = trayectoria(1 / np.sqrt(2), 1 / np.sqrt(2), np.pi / 4)
fig, ax = plt.subplots(figsize=(4.5, 4.5))
ax.plot(Ex, Ey, 'b-', lw=2)
ax.plot(Ex[0], Ey[0], 'ko')        # position at t = 0
ax.set_aspect('equal'); ax.grid()
ax.set_xlabel('$E_x$'); ax.set_ylabel('$E_y$')
# TODO 1: from your measured s1, s2, s3 (cases A and B):
#   E0x = sqrt((1 + s1)/2), E0y = sqrt((1 - s1)/2),
#   delta = arctan2(s3, s2)
# and draw the two ellipses. Mark the sense of rotation,
# for example with ax.annotate and an arrow from Ex[0], Ey[0]
# to Ex[5], Ey[5]. Check that delta = +pi/2 rotates as the
# lab script says for right-handed light.
plt.show()

eps = np.radians(np.linspace(-10, 10, 41))   # rotation (rad)
s_eps = np.zeros((eps.size, 4))
P_eps = np.zeros(eps.size)
for i, e in enumerate(eps):
    S = lamina(-np.pi / 4 + e, np.pi / 2) @ S_A
    s_eps[i], P_eps[i] = stokes(medidas(S))
# TODO 3: plot s1, s2, s3 and P against eps (in degrees).
# Then do the same against the wavelength, from 450 to
# 700 nm, with Gamma = (pi/2)*lam_diseno/lam in BOTH plates
# (the one that prepares the light and the analyser one),
# and with the k2/k1 of your polarisers in medidas(...).
# Question: which of the three imperfections best explains
# what you measured in case B? Can P < 1 come out with
# fully polarised light?
lam_diseno = 632.8e-9      # put the one of your plate

# Your measurements of case B: means and deviations (uW).
# The sample ones are SIMULATED (an elliptical light).
I_med = np.array([1271, 428, 1220, 480, 1489, 214.0])
dI = np.array([15, 8, 14, 9, 16, 6.0])
N = 100_000
rng = np.random.default_rng(1)
s, P = stokes(I_med)
print('With the means: s =', np.round(s, 3),
      ' P =', round(P, 4))
# TODO 4: muestras = I_med + dI * rng.standard_normal((N, 6))
# Compute s1, s2, s3 and P for each row (with column
# operations, no loop), plot the histogram of P and compute
# the mean and standard deviation of each quantity and the
# fraction of samples with P > 1. Compare with the linear
# propagation of uncertainties.

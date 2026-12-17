"""Independent quadrature using planar gap variables. Python 3, NumPy and SymPy."""

import numpy as np
from numpy.polynomial.legendre import leggauss

# Three counterclockwise directions surrounding the origin. With first at
# zero, the second angle x lies in (0,pi), the third in (pi, pi+x).
# Use unsigned planar minors as unnormalised weights. Do not use the cubic
# identity, the six-to-one map or the gamma derivative to obtain the mean.
for order in (96, 192, 384, 768):
    nodes, weights = leggauss(order)
    x = np.pi * (1 + nodes[:, None]) / 2
    y = np.pi + x * (1 + nodes[None, :]) / 2
    measure = weights[:, None] * weights[None, :] * np.pi * x / 4
    a, b, c = np.sin(y - x), -np.sin(y), np.sin(x)
    mass = np.sum(measure * (a + b + c)) * 2 / (2 * np.pi) ** 2
    first = (
        np.sum(measure * abs(a + b * np.exp(2j * x) + c * np.exp(2j * y)))
        * 2
        / (2 * np.pi) ** 2
    )
    print(
        f"order {order:3d}  mass {mass:.12f}  conditional harmonic magnitude {first/mass:.12f}"
    )
assert abs(mass - 3 / (2 * np.pi)) < 1e-12
assert abs(first / mass - 2 / 3) < 2e-8

import sympy as sp

# Integrate the ellipse slice expression without tangent substitution.
theta, c, x = sp.symbols("theta c x", real=True)
Z = 1 / (2 - x)
radial = sp.integrate((1 - c * x) * (1 + 3 * c * x), (c, 0, Z))
assert sp.cancel(radial - (-Z + 6 * Z**2 - 4 * Z**3)) == 0
# int_0^{pi/2} 1/(u-cos(2 theta)) dtheta is pi/(2 sqrt(u^2-1)).
u = sp.symbols("u", positive=True)
base = sp.pi / (2 * sp.sqrt(u**2 - 1))
volume = sp.simplify(4 * (-base - 6 * base.diff(u) - 2 * base.diff(u, 2)).subs(u, 2))
assert sp.simplify(volume - 2 * sp.pi / sp.sqrt(3)) == 0
print("ellipse polar volume", volume, "probability", (volume / sp.pi**2).evalf(30))

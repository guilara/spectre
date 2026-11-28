# Distributed under the MIT License.
# See LICENSE.txt for details.

import numpy as np


def _cross_matrix(s):
    return np.array(
        [[0.0, -s[2], s[1]], [s[2], 0.0, -s[0]], [-s[1], s[0], 0.0]]
    )


def _generators(x, mass, dimensionless_spin, velocity, spherical):
    x = np.asarray(x, dtype=float)
    spin = np.asarray(dimensionless_spin, dtype=float)
    v = np.asarray(velocity, dtype=float)
    chi = np.linalg.norm(spin)
    a = chi * mass
    s = spin / chi if chi > 0.0 else np.array([0.0, 0.0, 1.0])
    r_plus = mass + np.sqrt(mass**2 - a**2)
    rho0_sq = r_plus**2 + a**2
    c = a**2 / rho0_sq
    omega_h = a / rho0_sq
    gamma = 1.0 / np.sqrt(1.0 - v @ v)
    contraction = np.eye(3) + gamma**2 / (1.0 + gamma) * np.outer(v, v)
    inv_contraction = np.eye(3) - gamma / (1.0 + gamma) * np.outer(v, v)
    # Rest-frame position and the vectors built from it
    X = contraction @ x
    s_dot_X = X @ s
    Y = np.cross(s, X)
    X_perp = X - s_dot_X * s
    # Kerr-Schild radius and embedding radius
    if spherical:
        r = np.linalg.norm(X)
        R = r
    else:
        q = X @ X - a**2
        r = np.sqrt(0.5 * (q + np.sqrt(q**2 + 4.0 * a**2 * s_dot_X**2)))
        R = np.sqrt(r**2 + a**2)
    u = s_dot_X / r
    sigma = r_plus**2 + a**2 * u**2
    D = np.cosh(c * u) - u * np.sinh(c * u)
    C = u * np.cosh(c * u) - np.sinh(c * u)
    F = rho0_sq * D / sigma
    G0 = (a**2 * u * np.cosh(c * u) + r_plus**2 * np.sinh(c * u)) / sigma
    # Static generators
    L0 = (
        np.outer(Y, s)
        - 0.5 * R * (u * F + C) * _cross_matrix(s)
        + 0.5 * G0 / R * (np.outer(X_perp, Y) + np.outer(Y, X_perp))
        - F * r / R * np.outer(s, Y)
    )
    # Generator relabeling, relativity of simultaneity, Lorentz contraction
    alpha = omega_h * (v @ X)
    d = 1.0 + omega_h * (v @ Y)
    ss = np.outer(s, s)
    rotation_minus_alpha = (
        ss + np.cos(alpha) * (np.eye(3) - ss) - np.sin(alpha) * _cross_matrix(s)
    )
    shear = np.eye(3) - omega_h / d * np.outer(Y, v)
    return inv_contraction @ shear @ L0 @ rotation_minus_alpha


def horizon_rotation_generators_ks(x, mass, dimensionless_spin, velocity):
    return _generators(x, mass, dimensionless_spin, velocity, spherical=False)


def horizon_rotation_generators_sks(x, mass, dimensionless_spin, velocity):
    return _generators(x, mass, dimensionless_spin, velocity, spherical=True)


def _conformal_rotation(
    x, rotation, mass, dimensionless_spin, velocity, spherical
):
    v = np.asarray(velocity, dtype=float)
    return (
        np.sqrt(1.0 - v @ v)
        * _generators(x, mass, dimensionless_spin, velocity, spherical)
        @ np.asarray(rotation, dtype=float)
    )


def horizon_conformal_rotation_ks(
    x, rotation, mass, dimensionless_spin, velocity
):
    return _conformal_rotation(
        x, rotation, mass, dimensionless_spin, velocity, spherical=False
    )


def horizon_conformal_rotation_sks(
    x, rotation, mass, dimensionless_spin, velocity
):
    return _conformal_rotation(
        x, rotation, mass, dimensionless_spin, velocity, spherical=True
    )

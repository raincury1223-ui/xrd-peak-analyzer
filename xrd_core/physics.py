"""Bragg diffraction spacing and apparent Scherrer domain-size equations.

All angles (2theta and FWHM) are in degrees; wavelength is in angstroms.
"""

from math import cos, radians, sin


def spacing(two_theta: float, wavelength: float) -> float:
    """Compute first-order Bragg d-spacing in angstroms."""
    return wavelength / (2.0 * sin(radians(two_theta / 2.0)))


def scherrer(two_theta: float, fwhm: float, wavelength: float, k: float) -> tuple[float, float]:
    """Return (beta_rad, apparent_D_nm) without instrumental broadening correction."""
    beta = radians(fwhm)
    size_nm = k * wavelength / (10.0 * beta * cos(radians(two_theta / 2.0)))
    return beta, size_nm

from math import cos, radians, sin
def spacing(two_theta: float, wavelength: float) -> float: return wavelength / (2.0 * sin(radians(two_theta / 2.0)))
def scherrer(two_theta: float, fwhm: float, wavelength: float, k: float) -> tuple[float, float]:
    beta = radians(fwhm)
    return beta, k * wavelength / (10.0 * beta * cos(radians(two_theta / 2.0)))

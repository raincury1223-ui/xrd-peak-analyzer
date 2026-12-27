"""输入为 2θ 和 2θ 轴上的峰宽（度），波长单位为 Å。"""
from math import sin, cos, radians


def spacing(two_theta, wavelength):
    return wavelength / (2 * sin(radians(two_theta / 2)))


def scherrer(two_theta, fwhm, wavelength, k):
    beta = radians(fwhm)
    return beta, k * wavelength / (10 * beta * cos(radians(two_theta / 2)))

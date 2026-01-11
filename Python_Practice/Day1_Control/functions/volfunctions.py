import numpy as np

def standing(GOR, gamma_gas, temp, API):
    """
    Estimate the bubble point pressure (Pb) using Standing's correlation.

    Parameters:
    GOR        : float - Solution gas-oil ratio (scf/STB)
    gamma_gas  : float - Gas specific gravity
    temp       : float - Temperature in °F
    API        : float - API gravity of the oil

    Returns:
    Pb         : float - Bubble point pressure in psia
    """
    Pb = 18.2 * (((GOR / gamma_gas) ** 0.83) * 10 ** (0.00091 * temp - 0.0125 * API) - 1.4)
    return Pb


def vasquez_beggs(GOR, gamma_gas, temp, API):
    """
    Estimate the bubble point pressure (Pb) using Vasquez-Beggs correlation.

    Parameters:
    GOR        : float - Solution gas-oil ratio (scf/STB)
    gamma_gas  : float - Gas specific gravity
    temp       : float - Temperature in °F
    API        : float - API gravity of the oil

    Returns:
    Pb         : float - Bubble point pressure in psia
    """
    if API <= 30:
        Pb = ((GOR / (0.0362 * gamma_gas * np.exp(25.7240 * API / (temp + 460))))) ** (1 / 1.0937)
    else:
        Pb = ((GOR / (0.0178 * gamma_gas * np.exp(23.9310 * API / (temp + 460))))) ** (1 / 1.1870)
    return Pb


def petrosky_farshad(GOR, gamma_gas, temp, API):
    """
    Estimate the bubble point pressure (Pb) using Petrosky-Farshad correlation.

    Parameters:
    GOR        : float - Solution gas-oil ratio (scf/STB)
    gamma_gas  : float - Gas specific gravity
    temp       : float - Temperature in °F
    API        : float - API gravity of the oil

    Returns:
    Pb         : float - Bubble point pressure in psia
    """
    A = 4.561e-5 * temp ** 1.3911 - 7.916e-4 * API ** 1.5410
    Pb = 112.727 * (((GOR ** 0.577421) / (gamma_gas ** 0.8439)) * (10 ** A) - 12.340)
    return Pb

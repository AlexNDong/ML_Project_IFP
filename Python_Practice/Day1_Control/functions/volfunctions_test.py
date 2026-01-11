import numpy as np
def standing(GOR, gamma_gas, temp, API):
    Pb = 18.2 * (((GOR/ gamma_gas)**0.83)*10**(0.00091*temp-0.0125*API)-1.4)
    return Pb
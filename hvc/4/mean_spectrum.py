from data import Data, str_1sigfigs, round_to_unc

# Use curve_fit to get the covariance matrix.
from scipy.optimize import curve_fit

# Get constants
from scipy.constants import k, m_p, m_e
import numpy as np
m_h1 = m_p + m_e


def chi_squared(y_d, y_u, y):
    chi = np.sum(((y_d - y)/y_u)**2)
    return chi


def chi_squared_red(y_d, y_u, y):
    n = len(y_d)
    chi = np.sum(((y_d - y)/y_u)**2)
    return chi*(1.0/(n - 2.0))
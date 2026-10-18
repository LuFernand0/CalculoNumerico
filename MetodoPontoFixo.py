import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

x = sp.symbols('x')
    
def MPF(func_X, func_G, x0, tol = 1e-6, N = 100, D = 1):
    

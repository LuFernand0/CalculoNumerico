import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

x = sp.symbols('x')

def MPF(func_X, func_G, x0, tol=1e-6, N=100, D=1):
    f_expr = sp.sympify(func_X)
    g_expr = sp.sympify(func_G)
    
    f_num = sp.lambdify(x, f_expr, 'math')
    g_num = sp.lambdify(x, g_expr, 'math')
    
    g_der = sp.diff(g_expr, x)
    try:
        val_der = abs(float(g_der.subs(x, x0)))
        print(f"|g'({x0})| = {val_der:.4f}")
        if val_der >= 1:
            print("Aviso: |g'(x0)| >= 1 (risco de divergencia).")
    except Exception:
        pass

    x_atual = float(x0)
    convergiu = False

    print(f"{'i':<4} | {'x_atual':<{D+7}} | {'x_novo':<{D+7}} | {'Erro':<10} | {'f(x_novo)':<10}")
    print("-" * (D * 2 + 45))

    for i in range(1, N + 1):
        try:
            x_novo = g_num(x_atual)
            erro = abs(x_novo - x_atual)
            fx = f_num(x_novo)

            print(f"{i:<4} | {x_atual:<{D+7}.{D}f} | {x_novo:<{D+7}.{D}f} | {erro:<10.2e} | {fx:<10.2e}")

            if erro < tol:
                print(f"\nConvergiu para x = {x_novo:.{D}f} em {i} iteracoes.")
                convergiu = True
                return x_novo

            x_atual = x_novo
        except (OverflowError, ZeroDivisionError, ValueError):
            print("\nInterrompido por erro numerico.")
            return None

    if not convergiu:
        print("\nNao convergiu no numero maximo de iteracoes.")
        return None

x0 = ["6 - x**2", "sqrt(6 - x)"]
for i in x0:
    MPF("x**2 + x - 6", i, x0=1.5, tol=1e-6, N=100, D=8)
import numpy as np
import sympy as sp
import matplotlib.pyplot as plt

x = sp.symbols('x')

def derivada(function):    
    return sp.diff(function, x)
    

def MNR(X0, N = 100, D = 1, tol = 1e-6, funcao = 0):
    X_atual = X0
    
    
    f_expr = funcao
    df_expr = derivada(funcao)
    
    err = 1
    errY = 1
    espY = 1e-8
    count = 0
    history_Y = []
    history_X = [X0]
    history_dY = []
    
    while (err > tol) and (errY > espY) and (count < N):
        count += 1    
        f_num = float(f_expr.subs(x, X_atual))
        df_num = float(df_expr.subs(x, X_atual))
        
        history_Y.append(f_num)
        history_dY.append(df_num)
        
        Xk = X_atual - (f_num/ df_num)
        
        err = abs(Xk - X_atual)
        errY = abs(f_num)
        X_atual = Xk
        history_X.append(X_atual)
        print(f'iteração {count}: X = {Xk:.{D}f}')
        
    
    eixoX = np.linspace(-5, 5, 100)
    eixoY = []
    for i in range(len(eixoX)):
        y = float(f_expr.subs(x, eixoX[i]))
        eixoY.append(y) 
    
    a = history_X
    f = history_Y
    m = history_dY

    plt.figure(figsize=(12, 6))

    plt.plot(eixoX, eixoY, label=r"$f(x) = " + sp.latex(f_expr) + r"$", color="blue", linewidth = 2)
    
    ymin_grafico, ymax_grafico = min(eixoY), max(eixoY)
    amplitude_y = ymax_grafico - ymin_grafico
    
    deslocamento = amplitude_y * 0.03
    
    for i in range(len(f)):
        x_tangente = np.linspace(a[i], a[i+1] if i+1 < len(a) else X_atual , 50)
        y_tangente = m[i] * (x_tangente - a[i]) + f[i]
        
        plt.plot(x_tangente, y_tangente, color="red", linestyle="--", linewidth=1.5, alpha=0.4)
        plt.vlines(x=a[i], ymin=0, ymax=f[i], colors="red", linestyles=":", linewidth=1.5, alpha=0.4)
        plt.scatter(a[i], f[i], color="red", zorder=5)
        
        sinal = 1 if f[i] >= 0 else -1
        posicao_texto_y = f[i] + (sinal * deslocamento)
        
        plt.text(a[i], posicao_texto_y, f'X{i}', fontsize=9, fontweight='bold', ha='center')
    
    plt.plot(0, 0, color="white", alpha=0.0, label=f"Número de iterações: {count}")    
    f_final = float(f_expr.subs(x, X_atual))
    
    plt.scatter(X_atual, f_final, color="gold", edgecolor="black", s=120, marker="*", zorder=6, label=f"Raiz Aproximada (" + r'$\bar{x}$' + ")" + f" = {X_atual:.{D}f}")
    
    sinal_final = -1 if abs(f_final) < 1e-5 else (1 if f_final >= 0 else -1)
    plt.text(X_atual, f_final + (sinal_final * deslocamento), r'$\bar{x}$', fontsize=12, fontweight='bold', ha='center', color="black")
    
    plt.axhline(0, color='black', linewidth=0.8, linestyle='-')
    plt.xlim(min(eixoX) * 1.05, max(eixoX) * 1.05)
    plt.ylim(min(eixoY) * 1.05, max(eixoY) * 1.05)
    plt.grid(alpha=0.3)
    plt.legend(bbox_to_anchor=(1.025, 1), loc='upper left', borderaxespad=0.)
    # plt.tight_layout()
    plt.subplots_adjust(right=0.70, left=0.05, top=0.90, bottom=0.05)
    plt.show()



MNR(X0=1.5, N = 10, D=8, funcao=(x**3 - 9*x + 3))
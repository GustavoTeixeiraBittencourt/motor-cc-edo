"""
Projeto de EDOs Lineares - Tema 5: Motor elétrico de corrente contínua
------------------------------------------------------------------------
Modelo:
  Elétrico : L di/dt + R i + K w = V
  Mecânico : J dw/dt + b w     = K i
Eliminando i  ->  (L J) w'' + (L b + R J) w' + (R b + K^2) w = K V
CIs (motor parte do repouso): w(0) = 0, i(0) = 0  =>  w'(0) = 0

Execução:  python motor_cc.py
Requisitos: numpy, scipy, matplotlib   (pip install numpy scipy matplotlib)
Saída: figuras .png na pasta ./figuras e tabela de métricas no terminal.
Parâmetros base: University of Michigan, Control Tutorials for MATLAB & Simulink,
"DC Motor Speed: System Modeling".
"""
import os
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

os.makedirs("figuras", exist_ok=True)

BASE = dict(J=0.01,   # momento de inércia do rotor [kg·m²]
            b=0.1,    # coeficiente de atrito viscoso [N·m·s/rad]
            K=0.01,   # constante de torque = constante de FCEM [N·m/A = V·s/rad]
            R=1.0,    # resistência da armadura [Ω]
            L=0.5,    # indutância da armadura [H]
            V=12.0)   # tensão aplicada (degrau) [V]


# ---------------------------------------------------------------- analítica
def coeficientes(p):
    a2 = p["L"] * p["J"]
    a1 = p["L"] * p["b"] + p["R"] * p["J"]
    a0 = p["R"] * p["b"] + p["K"] ** 2
    return a2, a1, a0


def solucao_analitica(p, t):
    """Retorna w(t), w'(t), raízes e w_regime (vale para raízes reais distintas,
    repetidas ou complexas)."""
    a2, a1, a0 = coeficientes(p)
    w_ss = p["K"] * p["V"] / a0                    # solução particular constante
    delta = a1 ** 2 - 4 * a2 * a0
    if delta > 1e-12:                              # raízes reais distintas
        r1 = (-a1 + np.sqrt(delta)) / (2 * a2)
        r2 = (-a1 - np.sqrt(delta)) / (2 * a2)
        C1 = -w_ss * r2 / (r2 - r1)
        C2 = w_ss * r1 / (r2 - r1)
        w = C1 * np.exp(r1 * t) + C2 * np.exp(r2 * t) + w_ss
        dw = C1 * r1 * np.exp(r1 * t) + C2 * r2 * np.exp(r2 * t)
        raizes = (r1, r2)
    elif abs(delta) <= 1e-12:                      # raiz repetida
        r = -a1 / (2 * a2)
        C1, C2 = -w_ss, r * w_ss
        w = (C1 + C2 * t) * np.exp(r * t) + w_ss
        dw = (C2 + r * (C1 + C2 * t)) * np.exp(r * t)
        raizes = (r, r)
    else:                                          # raízes complexas alfa ± i beta
        al = -a1 / (2 * a2)
        be = np.sqrt(-delta) / (2 * a2)
        C1 = -w_ss
        C2 = al * w_ss / be
        e = np.exp(al * t)
        w = e * (C1 * np.cos(be * t) + C2 * np.sin(be * t)) + w_ss
        dw = e * ((al * C1 + be * C2) * np.cos(be * t)
                  + (al * C2 - be * C1) * np.sin(be * t))
        raizes = (complex(al, be), complex(al, -be))
    return w, dw, raizes, w_ss


def corrente(p, w, dw):
    """Da equação mecânica: i = (J w' + b w) / K"""
    return (p["J"] * dw + p["b"] * w) / p["K"]


# ---------------------------------------------------------------- numérica
def solucao_numerica(p, t):
    """Resolve o sistema ORIGINAL acoplado (i, w) com Runge-Kutta 4/5
    (solve_ivp, método RK45). Assim validamos também a eliminação de variável."""
    def f(_, y):
        i, w = y
        di = (p["V"] - p["R"] * i - p["K"] * w) / p["L"]
        dw = (p["K"] * i - p["b"] * w) / p["J"]
        return [di, dw]
    sol = solve_ivp(f, (t[0], t[-1]), [0.0, 0.0], method="RK45",
                    t_eval=t, rtol=1e-9, atol=1e-12)
    return sol.y[1], sol.y[0]   # w, i


# ---------------------------------------------------------------- métricas
def metricas(t, w, w_ss, faixa=0.02):
    t10 = t[np.argmax(w >= 0.1 * w_ss)]
    t90 = t[np.argmax(w >= 0.9 * w_ss)]
    fora = np.abs(w - w_ss) > faixa * abs(w_ss)
    ts = t[np.where(fora)[0][-1] + 1] if fora.any() else 0.0
    return dict(w_ss=w_ss, rpm=w_ss * 60 / (2 * np.pi), t_subida=t90 - t10,
                t_acomod=ts, ultrapassagem=max(0, (w.max() - w_ss) / w_ss * 100))


def verificar_substituicao(p, t):
    """Verifica a solução substituindo na EDO (derivada segunda numérica)."""
    a2, a1, a0 = coeficientes(p)
    w, dw, _, _ = solucao_analitica(p, t)
    d2w = np.gradient(dw, t)
    residuo = a2 * d2w + a1 * dw + a0 * w - p["K"] * p["V"]
    return np.max(np.abs(residuo[2:-2]))


# ---------------------------------------------------------------- main
if __name__ == "__main__":
    t = np.linspace(0, 5, 5001)

    # ---- Cenário base: analítica x numérica
    p = BASE.copy()
    a2, a1, a0 = coeficientes(p)
    w_a, dw_a, raizes, w_ss = solucao_analitica(p, t)
    w_n, i_n = solucao_numerica(p, t)
    i_a = corrente(p, w_a, dw_a)
    erro = np.max(np.abs(w_a - w_n))

    print("=== CENÁRIO BASE ===")
    print(f"EDO: {a2:.4g} w'' + {a1:.4g} w' + {a0:.4g} w = {p['K']*p['V']:.4g}")
    print(f"Raízes: {raizes[0]:.4f}, {raizes[1]:.4f}")
    print(f"w_regime = {w_ss:.4f} rad/s")
    print(f"Erro máx |analítica - numérica| = {erro:.2e} rad/s")
    print(f"Resíduo máx na substituição na EDO = {verificar_substituicao(p, t):.2e}")
    print(f"w(0) = {w_a[0]:.2e},  w'(0) = {dw_a[0]:.2e}")

    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(t, w_a, lw=2.5, label="Analítica")
    ax[0].plot(t[::200], w_n[::200], "o", ms=5, label="Numérica (RK45)")
    ax[0].axhline(w_ss, ls="--", c="gray", label=r"$\omega_{regime}$")
    ax[0].set(title="Velocidade angular — cenário base", xlabel="t [s]",
              ylabel=r"$\omega$ [rad/s]")
    ax[0].legend(); ax[0].grid(alpha=.3)
    ax[1].semilogy(t, np.abs(w_a - w_n) + 1e-16)
    ax[1].set(title="Erro absoluto |analítica − numérica|", xlabel="t [s]",
              ylabel="erro [rad/s]")
    ax[1].grid(alpha=.3)
    fig.tight_layout(); fig.savefig("figuras/01_validacao.png", dpi=150)

    fig, ax = plt.subplots(figsize=(6, 4))
    ax.plot(t, i_a, lw=2.5, label="Analítica: i=(Jω'+bω)/K")
    ax.plot(t[::200], i_n[::200], "o", ms=5, label="Numérica (RK45)")
    ax.set(title="Corrente de armadura — cenário base", xlabel="t [s]", ylabel="i [A]")
    ax.legend(); ax.grid(alpha=.3)
    fig.tight_layout(); fig.savefig("figuras/02_corrente.png", dpi=150)

    # ---- Cenários
    estudos = {
        "tensao": ("V", [6.0, 12.0, 24.0], "V", "Efeito da tensão aplicada"),
        "atrito": ("b", [0.05, 0.1, 0.2], "N·m·s/rad", "Efeito do atrito viscoso"),
    }
    for n, (nome, (par, valores, un, titulo)) in enumerate(estudos.items(), start=3):
        print(f"\n=== {titulo.upper()} ===")
        print(f"{par:>6} | raízes                | w_reg[rad/s] |  rpm  | t_sub[s] | t_2%[s]")
        fig, ax = plt.subplots(figsize=(6.5, 4))
        for v in valores:
            q = BASE.copy(); q[par] = v
            w, _, rz, wss = solucao_analitica(q, t)
            m = metricas(t, w, wss)
            print(f"{v:>6} | {rz[0]:8.4f}, {rz[1]:8.4f} | {m['w_ss']:12.4f} |"
                  f" {m['rpm']:5.2f} | {m['t_subida']:8.3f} | {m['t_acomod']:7.3f}")
            ax.plot(t, w, lw=2, label=f"{par} = {v} {un}  (t₂% = {m['t_acomod']:.2f} s)")
            ax.axhline(wss, ls=":", c="gray", lw=.8)
        ax.set(title=titulo, xlabel="t [s]", ylabel=r"$\omega$ [rad/s]")
        ax.legend(); ax.grid(alpha=.3)
        fig.tight_layout(); fig.savefig(f"figuras/0{n}_{nome}.png", dpi=150)

    print("\nFiguras salvas em ./figuras")

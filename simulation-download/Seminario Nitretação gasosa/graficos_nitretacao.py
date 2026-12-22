"""
Gráficos do seminário "Diagrama de Ellingham aplicado na nitretação gasosa"
ENG06004 - Termodinâmica Metalúrgica I - UFRGS

Gera, na pasta ./figuras:
  1. ellingham_nitretos.png  - ΔG° de formação dos nitretos x T + linhas da atmosfera NH3/H2
  2. lehrer.png              - diagrama de Lehrer (K_N x T) com as regiões α, γ' e ε
  3. perfil_nitrogenio.png   - perfil de N na zona de difusão (2ª lei de Fick, solução erfc)
  4. ranking_nitretos.png    - ΔG° a 520 °C de cada nitreto (quem se forma primeiro)

Uso:  python graficos_nitretacao.py
Requer: numpy, matplotlib

Modelos simplificados (didáticos):
  * ΔG° = ΔH° - T·ΔS° com ΔH° e ΔS° constantes (dados a 298 K, tabelas JANAF/NIST),
    por mol de N2, como no Ellingham clássico.
  * Atmosfera NH3/H2: o potencial de nitretação K_N = p(NH3)/p(H2)^1,5 equivale a uma
    pressão fictícia de N2:  RT ln p(N2)eq = 2·ΔG°(NH3) + 2·RT ln K_N
    onde ΔG°(NH3) é o da reação ½N2 + 3/2 H2 -> NH3.
  * Fronteiras do diagrama de Lehrer ajustadas a ln K_N = A + B/T (aproximação de
    dados publicados; servem para ilustrar, não para projeto de processo).
"""
import math
import os

import matplotlib.pyplot as plt
import numpy as np

R = 8.314  # J/(mol·K)
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figuras")

# Paleta do seminário
TINTA = "#17202A"
CINZA = "#5D6D7E"
GRADE = "#D5DBDB"
AZUL_N = "#2E86C1"
BRASA = "#E67E22"

# ΔG° = A + B*T  [kJ por mol de N2]
#   A = ΔH°, B = -ΔS°/1000
NITRETOS = {
    #  nome               A (kJ)   B (kJ/K)  cor
    "8Fe + N₂ → 2Fe₄N (γ')": (-25.3, 0.1118, "#7B241C"),
    "4Mo + N₂ → 2Mo₂N":      (-139.0, 0.160, "#AF601A"),
    "2Cr + N₂ → 2CrN":       (-234.4, 0.164, "#1E8449"),
    "2V + N₂ → 2VN":         (-434.0, 0.175, "#6C3483"),
    "2Al + N₂ → 2AlN":       (-636.0, 0.208, "#1F618D"),
    "2Ti + N₂ → 2TiN":       (-676.0, 0.192, "#212F3D"),
}

# ½N2 + 3/2 H2 -> NH3   ΔG° = -53.64 + 0.1165 T  [kJ/mol NH3]
def dG_nh3(T):
    return -53.64 + 0.1165 * T


def rtlnpN2_atmosfera(T, KN):
    """RT ln p(N2) equivalente de uma atmosfera NH3/H2 com potencial K_N [kJ]."""
    return 2 * dG_nh3(T) + 2 * R * T * math.log(KN) / 1000


# Fronteiras de Lehrer: ln K_N = A + B/T   (K_N em atm^-1/2)
LEHRER_ALFA_GAMA = (-7.29, 4930.0)   # α / γ'
LEHRER_GAMA_EPS = (-7.83, 6900.0)    # γ' / ε
T_EUTETOIDE_C = 592                  # eutetoide Fe-N (braunita)


def kn_fronteira(T, coef):
    A, B = coef
    return np.exp(A + B / T)


# Difusão do N no ferro α:  D = D0 exp(-Q/RT)
D0 = 6.6e-7   # m²/s
Q = 77_900    # J/mol


def D_alfa(T):
    return D0 * np.exp(-Q / (R * T))


def estilo():
    plt.rcParams.update({
        "font.family": ["Arial", "DejaVu Sans"],
        "font.size": 13,
        "axes.edgecolor": CINZA,
        "axes.labelcolor": TINTA,
        "xtick.color": CINZA,
        "ytick.color": CINZA,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": GRADE,
        "grid.linewidth": 0.8,
        "savefig.dpi": 200,
        "savefig.bbox": "tight",
    })


def fig_ellingham():
    Tc = np.linspace(0, 1000, 300)
    T = Tc + 273.15
    fig, ax = plt.subplots(figsize=(11, 6.6))

    ax.axvspan(500, 570, color=BRASA, alpha=0.13, lw=0)
    ax.text(535, 235, "faixa da\nnitretação\ngasosa", ha="center", va="top",
            color=BRASA, fontsize=11, fontweight="bold")

    for nome, (A, B, cor) in NITRETOS.items():
        y = A + B * T
        ax.plot(Tc, y, color=cor, lw=2.4)
        ax.text(1005, y[-1], nome, color=cor, va="center", fontsize=11.5)

    ax.axhline(0, color=TINTA, lw=1.4)
    ax.text(990, 8, "N₂ puro a 1 atm  (RT ln p = 0)", color=TINTA, fontsize=11, ha="right")
    ax.annotate("Fe₄N acima de zero:\nN₂ puro NÃO nitreta o ferro", xy=(300, 30),
                xytext=(150, 120), fontsize=12, color="#7B241C", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#7B241C", lw=1.5))

    for KN, ls in [(10, (0, (6, 3))), (1, (0, (3, 2))), (0.1, (0, (1, 2)))]:
        y = [rtlnpN2_atmosfera(t, KN) for t in T]
        ax.plot(Tc, y, color=AZUL_N, lw=1.8, ls=ls)
        ax.text(1005, y[-1], f"NH$_3$/H$_2$, K$_N$ = {KN:g}", color=AZUL_N,
                va="center", fontsize=11)

    ax.set_xlim(0, 1000)
    ax.set_ylim(-560, 260)
    ax.set_xlabel("Temperatura (°C)")
    ax.set_ylabel("ΔG° = RT ln p(N₂)  (kJ / mol N₂)")
    ax.set_title("Energia livre de formação dos nitretos", loc="left",
                 fontsize=16, fontweight="bold", color=TINTA)
    fig.savefig(os.path.join(OUT, "ellingham_nitretos.png"))
    plt.close(fig)


def fig_lehrer():
    Tc = np.linspace(450, T_EUTETOIDE_C, 200)
    T = Tc + 273.15
    a_g = kn_fronteira(T, LEHRER_ALFA_GAMA)
    g_e = kn_fronteira(T, LEHRER_GAMA_EPS)
    topo, base = 30, 0.03

    fig, ax = plt.subplots(figsize=(9, 6.2))
    ax.fill_between(Tc, base, a_g, color="#D6EAF8")
    ax.fill_between(Tc, a_g, g_e, color="#FAD7A0")
    ax.fill_between(Tc, g_e, topo, color="#F5B7B1")
    ax.plot(Tc, a_g, color=TINTA, lw=2)
    ax.plot(Tc, g_e, color=TINTA, lw=2)
    ax.axvspan(T_EUTETOIDE_C, 640, color="#E5E8E8", hatch="//", ec="#B2BABB", lw=0)

    ax.text(470, 0.06, "α-Fe(N)\nsó zona de difusão", fontsize=13, color=TINTA,
            fontweight="bold")
    ax.text(475, 0.75, "γ'-Fe₄N\n+ difusão", fontsize=13, color=TINTA, fontweight="bold")
    ax.text(475, 9, "ε-Fe₂₋₃N + γ'\ncamada branca espessa", fontsize=13,
            color=TINTA, fontweight="bold")
    ax.text(616, 0.3, "γ (austenita\nde nitrogênio)\n> 592 °C", fontsize=11,
            color=CINZA, ha="center")

    ax.set_yscale("log")
    ax.set_xlim(450, 640)
    ax.set_ylim(base, topo)
    ax.set_xlabel("Temperatura (°C)")
    ax.set_ylabel("Potencial de nitretação  K$_N$  (atm$^{-1/2}$)")
    ax.set_title("Diagrama de Lehrer (esquemático)", loc="left", fontsize=16,
                 fontweight="bold", color=TINTA)
    ax.grid(False)
    fig.savefig(os.path.join(OUT, "lehrer.png"))
    plt.close(fig)


def fig_perfil():
    x_mm = np.linspace(0, 1.2, 300)
    erfc = np.vectorize(math.erfc)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5.2))

    T = 520 + 273.15
    cores = ["#AED6F1", "#5DADE2", "#2E86C1", "#1B4F72"]
    for h, cor in zip([5, 10, 20, 40], cores):
        Dt = D_alfa(T) * h * 3600
        c = erfc(x_mm / 1000 / (2 * math.sqrt(Dt)))
        ax1.plot(x_mm, c, color=cor, lw=2.4, label=f"{h} h")
    ax1.set_xlabel("Profundidade (mm)")
    ax1.set_ylabel("C(x) / C superfície")
    ax1.set_title("Perfil de N a 520 °C", loc="left", fontweight="bold", color=TINTA)
    ax1.legend(frameon=False)
    ax1.set_xlim(0, 1.2)
    ax1.set_ylim(0, 1.02)

    Tc = np.arange(460, 600, 1)
    for h, cor in zip([10, 40], [cores[1], cores[3]]):
        prof = 2 * np.sqrt(D_alfa(Tc + 273.15) * h * 3600) * 1000  # 2√(Dt) em mm
        ax2.plot(Tc, prof, color=cor, lw=2.4, label=f"{h} h")
    ax2.axvspan(500, 570, color=BRASA, alpha=0.13, lw=0)
    ax2.set_xlabel("Temperatura (°C)")
    ax2.set_ylabel("Profundidade característica 2√(Dt) (mm)")
    ax2.set_title("Efeito da temperatura", loc="left", fontweight="bold", color=TINTA)
    ax2.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "perfil_nitrogenio.png"))
    plt.close(fig)


def fig_ranking():
    T = 520 + 273.15
    itens = [(n.split("→")[1].strip(), A + B * T, cor) for n, (A, B, cor) in NITRETOS.items()]
    fig, ax = plt.subplots(figsize=(9, 5))
    nomes = [i[0] for i in itens]
    vals = [i[1] for i in itens]
    ax.barh(nomes, vals, color=[i[2] for i in itens])
    for i, v in enumerate(vals):
        ax.text(v + (8 if v > 0 else -8), i, f"{v:.0f}", va="center",
                ha="left" if v > 0 else "right", fontsize=12, color=TINTA)
    ax.axvline(0, color=TINTA, lw=1.2)
    ax.invert_yaxis()
    ax.set_xlabel("ΔG° a 520 °C (kJ / mol N₂)")
    ax.set_xlim(-620, 130)
    ax.grid(axis="y", visible=False)
    fig.savefig(os.path.join(OUT, "ranking_nitretos.png"))
    plt.close(fig)


def resumo():
    T = 520 + 273.15
    print("ΔG° a 520 °C (kJ/mol N2):")
    for n, (A, B, _) in NITRETOS.items():
        print(f"  {n:28s} {A + B * T:8.1f}")
    for KN in (0.3, 1, 3):
        y = rtlnpN2_atmosfera(T, KN)
        print(f"K_N = {KN}: p(N2) equivalente ≈ {math.exp(y * 1000 / (R * T)):.2e} atm")
    print(f"D(N em α-Fe, 520 °C) = {D_alfa(T):.2e} m²/s")
    print(f"Lehrer a 520 °C: α/γ' = {kn_fronteira(T, LEHRER_ALFA_GAMA):.2f}, "
          f"γ'/ε = {kn_fronteira(T, LEHRER_GAMA_EPS):.2f}")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    estilo()
    fig_ellingham()
    fig_lehrer()
    fig_perfil()
    fig_ranking()
    resumo()
    print(f"Figuras salvas em {OUT}")

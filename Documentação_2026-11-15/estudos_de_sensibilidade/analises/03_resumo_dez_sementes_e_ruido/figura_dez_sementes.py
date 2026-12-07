"""Figura das dez sementes na glicose (mesmo estilo cinza das figuras da v008).

Le resumo_dez_sementes.json e desenha, por linhagem, o RMSE reservado de cada
semente PySR nas duas triagens, com os comparadores como linhas horizontais.
"""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

AQUI = Path(__file__).resolve().parent
d = json.loads((AQUI / "resumo_dez_sementes.json").read_text(encoding="utf-8"))
SEEDS = list(range(42, 52))
NOMES = {"EM42": "EM42", "EM42_deltaDelta": "EM42 ΔΔ"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12.5})

fig, axes = plt.subplots(1, 2, figsize=(10.4, 5.6), sharey=False)
for ax, strain in zip(axes, ["EM42", "EM42_deltaDelta"]):
    res = d["linhagens"][strain]["resultado"]
    orig = [res["original"]["rmse"][f"PySR {s}"] for s in SEEDS]
    faixa = [res["faixa"]["rmse"][f"PySR {s}"] for s in SEEDS]
    x = list(range(len(SEEDS)))
    TETO = 2.0  # valores acima disso (ou nao finitos) ficam no teto, com o valor escrito

    def sup(v):
        e = int(np.floor(np.log10(v)))
        return f"{v / 10 ** e:.1f}".replace(".", ",") + " × 10" + str(e).translate(str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹"))

    for i, v in enumerate(orig):
        if v is None or v > TETO:
            ax.scatter([i - 0.12], [TETO], marker="^", s=62, color="#222222", zorder=3)
            ax.annotate("não finita" if v is None else sup(v), (i - 0.12, TETO), xytext=(0, 7 + 12 * (i % 2)),
                        textcoords="offset points", ha="center", fontsize=9.5, rotation=0)
        else:
            ax.scatter([i - 0.12], [v], marker="^", s=62, facecolors="none", edgecolors="#222222",
                       linewidths=1.6, zorder=3)
    ax.scatter([i + 0.12 for i in x], faixa, marker="o", s=52, color="#111111", zorder=3)
    ax.set_ylim(0.018, 6.0)
    estilos = {"Monod": ("-", "#444444"), "Haldane": ("--", "#444444"),
               "Interpolação": (":", "#444444"), "Média": ("-.", "#999999")}
    for nome, (ls, cor) in estilos.items():
        ax.axhline(res["faixa"]["rmse"][nome], ls=ls, color=cor, lw=1.4, zorder=1)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([str(s) for s in SEEDS])
    ax.axvline(2.5, color="#bbbbbb", lw=0.8)
    ax.set_xlabel("Semente (42–44 originais; 45–51 adicionais)")
    ax.set_title(NOMES[strain], fontsize=12)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(axis="y", color="#dddddd", lw=0.8, which="major")
axes[0].set_ylabel("RMSE reservado (h⁻¹), escala log")
leg = [Line2D([], [], marker="^", ls="", mfc="none", mec="#222222", mew=1.6, ms=8, label="PySR, triagem original"),
       Line2D([], [], marker="^", ls="", color="#222222", ms=8, label="idem, acima da escala (valor escrito)"),
       Line2D([], [], marker="o", ls="", color="#111111", ms=7, label="PySR, triagem na faixa de aplicação"),
       Line2D([], [], ls="-", color="#444444", label="Monod"),
       Line2D([], [], ls="--", color="#444444", label="Haldane"),
       Line2D([], [], ls=":", color="#444444", label="Interpolação"),
       Line2D([], [], ls="-.", color="#999999", label="Média do treino")]
fig.legend(handles=leg, loc="lower center", ncol=3, frameon=False, fontsize=11.5)
fig.tight_layout(rect=(0, 0.19, 1, 1))
fig.savefig(AQUI / "figura_dez_sementes.png", dpi=170)
print("ok")

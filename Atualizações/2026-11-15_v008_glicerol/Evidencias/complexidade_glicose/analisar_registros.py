"""Auditoria descritiva dos 36 resultados PySR congelados da glicose.

Não importa PySR, não ajusta modelos e não altera os JSONs de origem.
Executar: python analisar_registros.py
"""

from __future__ import annotations

import ast
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
SOURCE = ROOT / "fechamento_2026-11-14" / "comparacao" / "novo_teste" / "resultados"
STRAINS = ("EM42", "EM42_deltaDelta")
SEEDS = (42, 43, 44)
LEVELS = (0.1, 0.25, 0.5, 1.0, 2.0, 10.0)
REL_TOL = 2e-8
ABS_TOL = 2e-9
VERIFICATION = {"comparacoes_numericas": 0, "maior_diferenca_relativa_com_piso_1e_9": 0.0}


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def close(actual: float, expected: float, label: str) -> None:
    VERIFICATION["comparacoes_numericas"] += 1
    scaled = abs(actual - expected) / max(abs(expected), 1e-9)
    VERIFICATION["maior_diferenca_relativa_com_piso_1e_9"] = max(
        VERIFICATION["maior_diferenca_relativa_com_piso_1e_9"], scaled
    )
    require(
        math.isclose(actual, expected, rel_tol=REL_TOL, abs_tol=ABS_TOL),
        f"Divergência em {label}: recalculado={actual!r}; registrado={expected!r}",
    )


def eval_expr(node: ast.AST, x: float) -> float:
    """Avaliação independente e restrita da expressão textual registrada."""
    if isinstance(node, ast.Expression):
        return eval_expr(node.body, x)
    if isinstance(node, ast.Constant) and type(node.value) in (float, int):
        return float(node.value)
    if isinstance(node, ast.Name) and node.id == "x":
        return x
    if isinstance(node, ast.UnaryOp):
        val = eval_expr(node.operand, x)
        if isinstance(node.op, ast.USub):
            return -val
        if isinstance(node.op, ast.UAdd):
            return val
    if isinstance(node, ast.BinOp):
        left, right = eval_expr(node.left, x), eval_expr(node.right, x)
        if isinstance(node.op, ast.Add):
            return left + right
        if isinstance(node.op, ast.Sub):
            return left - right
        if isinstance(node.op, ast.Mult):
            return left * right
        if isinstance(node.op, ast.Div):
            return left / right
        if isinstance(node.op, ast.Pow):
            return left**right
    if (
        isinstance(node, ast.Call)
        and isinstance(node.func, ast.Name)
        and node.func.id == "exp"
        and len(node.args) == 1
        and not node.keywords
    ):
        return math.exp(eval_expr(node.args[0], x))
    raise ValueError(f"Nó não autorizado na expressão: {ast.dump(node)}")


def extract_g(expr: str) -> ast.AST:
    tree = ast.parse(expr, mode="eval")
    root = tree.body
    require(
        isinstance(root, ast.BinOp)
        and isinstance(root.op, ast.Mult)
        and isinstance(root.left, ast.Name)
        and root.left.id == "x",
        "Expressão sem a estrutura externa literal μ=x*g(x)",
    )
    return tree


def is_literal_monod(g: ast.AST) -> bool:
    """Reconhece só a forma literal a/(x+b); não simplifica outras árvores."""
    return (
        isinstance(g, ast.BinOp)
        and isinstance(g.op, ast.Div)
        and isinstance(g.left, ast.Constant)
        and isinstance(g.left.value, (float, int))
        and g.left.value > 0
        and isinstance(g.right, ast.BinOp)
        and isinstance(g.right.op, ast.Add)
        and isinstance(g.right.left, ast.Name)
        and g.right.left.id == "x"
        and isinstance(g.right.right, ast.Constant)
        and isinstance(g.right.right.value, (float, int))
        and g.right.right.value > 0
    )


def rmse(errors: list[float]) -> float:
    return math.sqrt(math.fsum(e * e for e in errors) / len(errors))


def mae(errors: list[float]) -> float:
    return math.fsum(abs(e) for e in errors) / len(errors)


def make_record(path: Path, strain: str, fold: int, seed: int) -> tuple[dict, dict]:
    source_bytes = path.read_bytes()
    obj = json.loads(source_bytes)
    key = f"{strain}/loo_{fold:02d}/semente_{seed}"
    require(not obj["failed"], f"Falha registrada em {key}")
    require(obj["strain"] == strain, f"Linhagem divergente em {key}")
    require(obj["seed"] == seed, f"Semente divergente em {key}")
    require(obj["held_index"] == fold - 1, f"Índice de reserva divergente em {key}")
    require(len(obj["predictions_mu_h_1"]) == 6, f"Previsões incompletas em {key}")
    require(len(obj["train_S0_g_L"]) == len(obj["train_mu_h_1"]) == 5, f"Treino incompleto em {key}")
    close(obj["held_S0_g_L"], LEVELS[fold - 1], f"S reservado {key}")
    expected_train_s = [s for i, s in enumerate(LEVELS) if i != fold - 1]
    for i, (actual, expected) in enumerate(zip(obj["train_S0_g_L"], expected_train_s)):
        close(actual, expected, f"S treino {key} índice {i}")
    require(obj["extrapolation"] == (fold in (1, 6)), f"Classe de reserva divergente em {key}")
    require(obj["diagnostic"]["continuous_validity_proved"] is False, f"Prova contínua inesperada em {key}")

    tree = extract_g(obj["equation_normalized_x"])
    g = tree.body.right
    recalculated = [eval_expr(tree, x) for x in LEVELS]
    for i, (actual, expected) in enumerate(zip(recalculated, obj["predictions_mu_h_1"])):
        require(isinstance(actual, (int, float)) and math.isfinite(actual), f"Expressão não real/finita em {key}, nível {i}")
        close(actual, expected, f"previsão {key}, nível {i}")

    train_idx = [i for i in range(6) if i != fold - 1]
    train_err = [recalculated[i] - mu for i, mu in zip(train_idx, obj["train_mu_h_1"])]
    held_err = recalculated[fold - 1] - obj["held_mu_h_1"]
    close(rmse(train_err), obj["train"]["rmse"], f"RMSE treino {key}")
    close(mae(train_err), obj["train"]["mae"], f"MAE treino {key}")
    close(abs(held_err), obj["evaluation"]["rmse"], f"RMSE reserva {key}")
    close(abs(held_err), obj["evaluation"]["mae"], f"MAE reserva {key}")
    require(obj["train"]["nonfinite"] is False and obj["evaluation"]["nonfinite"] is False, f"Não finito em {key}")

    # Pela transformação μ=xg(x) e pesos (x/max(x_treino))², a perda
    # ponderada em μ/x equivale a Σ(μ_pred-μ_obs)² / Σx².
    derived_loss = math.fsum(e * e for e in train_err) / math.fsum(x * x for x in expected_train_s)
    close(derived_loss, obj["loss"], f"perda treino {key}")

    operations = list(ast.walk(g))
    record = {
        "linhagem": strain,
        "loo": fold,
        "semente": seed,
        "S_reservado_g_L": obj["held_S0_g_L"],
        "tipo_reserva": "extrema" if fold in (1, 6) else "interna",
        "mu_observado_h_1": obj["held_mu_h_1"],
        "mu_previsto_h_1": obj["predictions_mu_h_1"][fold - 1],
        "erro_reservado_h_1": held_err,
        "erro_absoluto_reservado_h_1": abs(held_err),
        "rmse_treino_h_1": obj["train"]["rmse"],
        "mae_treino_h_1": obj["train"]["mae"],
        "loss_treino": obj["loss"],
        "score_selecao": obj["score"],
        "complexity_g": obj["complexity_g"],
        "tem_exp_sintatico": any(isinstance(n, ast.Call) for n in operations),
        "tem_potencia_sintatica": any(isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow) for n in operations),
        "monod_literal": is_literal_monod(g),
        "triagem_finita": obj["diagnostic"]["finite"],
        "triagem_nao_negativa": obj["diagnostic"]["nonnegative"],
        "triagem_amplitude": obj["diagnostic"]["amplitude_ok"],
        "dominio_triagem_x_max": obj["diagnostic"]["domain"][1],
        "maximo_triagem_x": obj["diagnostic"]["peak_x"],
        "equacao_mu_xg": obj["equation_normalized_x"],
        "sha256_json": hashlib.sha256(source_bytes).hexdigest(),
        "origem_relativa": path.relative_to(ROOT).as_posix(),
    }
    manifest_row = {"origem_relativa": record["origem_relativa"], "sha256": record["sha256_json"]}
    return record, manifest_row


def seed_summary(rows: list[dict], strain: str, seed: int) -> dict:
    subset = sorted((r for r in rows if r["linhagem"] == strain and r["semente"] == seed), key=lambda r: r["loo"])
    require(len(subset) == 6 and [r["loo"] for r in subset] == list(range(1, 7)), "Folds incompletos")
    errors = [r["erro_reservado_h_1"] for r in subset]
    internal = [r["erro_reservado_h_1"] for r in subset if r["tipo_reserva"] == "interna"]
    extremes = [r["erro_reservado_h_1"] for r in subset if r["tipo_reserva"] == "extrema"]
    complexity = [r["complexity_g"] for r in subset]
    return {
        "linhagem": strain,
        "semente": seed,
        "n_expressoes": len(subset),
        "complexity_g_mediana": median(complexity),
        "complexity_g_min": min(complexity),
        "complexity_g_max": max(complexity),
        "loss_treino_mediana": median(r["loss_treino"] for r in subset),
        "rmse_treino_mediana_h_1": median(r["rmse_treino_h_1"] for r in subset),
        "rmse_reservado_6_h_1": rmse(errors),
        "mae_reservado_6_h_1": mae(errors),
        "rmse_interno_4_h_1": rmse(internal),
        "rmse_extremos_2_h_1": rmse(extremes),
        "previsoes_negativas": sum(r["mu_previsto_h_1"] < 0 for r in subset),
        "monod_literal_n": sum(r["monod_literal"] for r in subset),
    }


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def figure(rows: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.5), sharey=True, layout="constrained")
    shades = {42: "#111111", 43: "#666666", 44: "#A0A0A0"}
    markers = {42: "o", 43: "s", 44: "^"}
    offsets = {42: -0.18, 43: 0, 44: 0.18}
    labels = {"EM42": "EM42", "EM42_deltaDelta": "EM42 Δgcd ΔhexR"}
    for ax, strain in zip(axes, STRAINS):
        subset = [r for r in rows if r["linhagem"] == strain]
        for seed in SEEDS:
            selected = sorted((r for r in subset if r["semente"] == seed), key=lambda r: r["loo"])
            ax.scatter([r["loo"] + offsets[seed] for r in selected], [r["complexity_g"] for r in selected],
                       marker=markers[seed], s=33, color=shades[seed], label=f"Semente {seed}", zorder=3)
        ax.axhline(median(r["complexity_g"] for r in subset), color="#777777", lw=0.8, ls="--", zorder=1)
        ax.set_title(labels[strain])
        ax.set_xticks(range(1, 7), ["0,1", "0,25", "0,5", "1", "2", "10"])
        ax.set_xlabel("Concentração reservada (g/L)")
        ax.set_ylim(0, 26)
        ax.grid(axis="y", color="#DDDDDD", lw=0.5)
    axes[0].set_ylabel("Complexity_g da árvore de g")
    axes[1].legend(frameon=False, loc="lower right", fontsize=8)
    fig.savefig(HERE / "complexidade_por_divisao.png", dpi=220, facecolor="white")
    plt.close(fig)


def main() -> None:
    expected_paths = [SOURCE / strain / f"loo_{fold:02d}" / f"semente_{seed}" / "resultado.json"
                      for strain in STRAINS for fold in range(1, 7) for seed in SEEDS]
    actual_paths = sorted(SOURCE.rglob("resultado.json"))
    require(set(actual_paths) == set(expected_paths), "O conjunto de origem não contém exatamente os 36 JSONs esperados")
    rows, manifest = [], []
    for strain in STRAINS:
        for fold in range(1, 7):
            for seed in SEEDS:
                row, source = make_record(SOURCE / strain / f"loo_{fold:02d}" / f"semente_{seed}" / "resultado.json", strain, fold, seed)
                rows.append(row)
                manifest.append(source)
    require(len(rows) == 36, "Contagem divergente")
    protocol_hashes = {json.loads(p.read_text(encoding="utf-8"))["protocol_sha256"] for p in expected_paths}
    require(len(protocol_hashes) == 1, "Protocolos divergentes entre registros")
    summaries = [seed_summary(rows, strain, seed) for strain in STRAINS for seed in SEEDS]
    combined = {}
    for strain in STRAINS:
        group = [r for r in rows if r["linhagem"] == strain]
        by_seed = [s for s in summaries if s["linhagem"] == strain]
        values = [r["complexity_g"] for r in group]
        combined[strain] = {
            "n_expressoes": len(group),
            "complexity_g_mediana": median(values),
            "complexity_g_min": min(values),
            "complexity_g_max": max(values),
            "rmse_treino_mediana_h_1": median(r["rmse_treino_h_1"] for r in group),
            "loss_treino_mediana": median(r["loss_treino"] for r in group),
            "rmse_cv_mediana_sementes_h_1": median(s["rmse_reservado_6_h_1"] for s in by_seed),
            "rmse_cv_min_sementes_h_1": min(s["rmse_reservado_6_h_1"] for s in by_seed),
            "rmse_cv_max_sementes_h_1": max(s["rmse_reservado_6_h_1"] for s in by_seed),
            "previsoes_negativas": sum(r["mu_previsto_h_1"] < 0 for r in group),
            "monod_literal_n": sum(r["monod_literal"] for r in group),
        }

    # Só agora, após a auditoria de todas as previsões/métricas, escrever saídas.
    write_csv(HERE / "registros_36.csv", rows)
    write_csv(HERE / "resumo_por_semente.csv", summaries)
    (HERE / "resumo.json").write_text(json.dumps({"por_linhagem": combined, "por_semente": summaries}, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    (HERE / "manifesto_hashes.json").write_text(json.dumps({"origem": SOURCE.relative_to(ROOT).as_posix(), "protocolo_sha256_registrado": next(iter(protocol_hashes)), "n_json": 36, "arquivos": manifest, "verificacao": {"metodo": "expressões, previsões nos 6 níveis, loss e métricas de treino/reserva recalculados", **VERIFICATION}}, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    appendix = ["# Apêndice — 36 expressões selecionadas na glicose", "", "Transcrição literal de `equation_normalized_x` dos registros congelados. Em todas, `x = S₀/(1 g/L)` é adimensional e `μ = xg(x)` tem unidade h⁻¹. `complexity_g` refere-se à árvore de `g`, antes do fator `x`; não mede parâmetros identificáveis.", ""]
    for strain in STRAINS:
        appendix.extend([f"## {strain}", ""])
        for row in (r for r in rows if r["linhagem"] == strain):
            appendix.append(f"- `loo_{row['loo']:02d}`, semente {row['semente']}, reserva {row['S_reservado_g_L']:g} g/L, `complexity_g={row['complexity_g']}`: `{row['equacao_mu_xg']}`")
        appendix.append("")
    (HERE / "APENDICE_EXPRESSOES.md").write_text("\n".join(appendix), encoding="utf-8")
    figure(rows)
    print(json.dumps({"status": "ok", "n_json": len(rows), "por_linhagem": combined}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

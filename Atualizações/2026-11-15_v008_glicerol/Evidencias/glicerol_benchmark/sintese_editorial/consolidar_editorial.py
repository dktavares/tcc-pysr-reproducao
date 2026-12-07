"""Consolida os resultados congelados do glicerol sem reajustar modelos.

Saídas: CSVs planos, JSON de verificações e uma figura estática em cinza.
Não modifica o protocolo, os dados, o gate nem `resultados/`.
"""

from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
BENCH = HERE.parent
RESULTS = BENCH / "resultados"
SOURCE_SUMMARY = RESULTS / "sintese" / "resumo.json"
SOURCE_PUBLISHED = RESULTS / "sintese" / "curvas_publicadas_diagnostico.json"
SOURCE_POINTS = RESULTS / "sintese" / "previsoes_reservadas.json"
DATA = BENCH / "dados_candidato.json"
VALIDATED = BENCH.parent / "glicerol_fonte" / "dados_comerciais_conferidos.json"
SOURCE_HTML = BENCH.parent / "glicerol_fonte" / "Sadhukhan_2016_original_PMC.html"
AUDIT = BENCH.parent / "glicerol_fonte" / "AUDITORIA_ELEGIBILIDADE_TERRA.md"
ADDENDUM = BENCH.parent / "glicerol_fonte" / "ADENDO_FONTE_ARQUIVADA.md"
PROTOCOL = BENCH / "PROTOCOLO_GLICEROL.md"
RUNNER = BENCH / "executar_glicerol.py"
GATE = BENCH / "GATE_OK.json"
MANIFEST = RESULTS / "manifesto_antes_dos_ajustes.json"
ARMS = ("principal_0_315_g_L", "ablacao_local")
SEEDS = (42, 43, 44)
MODELS = ("Monod", "Haldane", "Aiba", "Luong")
REFERENCES = ("media", "interpolacao")
LEVELS_G_L = (10, 20, 30, 50, 100, 150, 200, 250, 300)


def require(condition: bool, message: str) -> None:
    if not condition:
        raise ValueError(message)


def read(path: Path):
    return json.loads(path.read_text(encoding="utf-8"))


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(actual: float, expected: float, label: str) -> None:
    require(math.isclose(actual, expected, rel_tol=2e-9, abs_tol=2e-12),
            f"Divergência em {label}: {actual!r} != {expected!r}")


def rmse(errors: list[float]) -> float:
    return math.sqrt(math.fsum(e * e for e in errors) / len(errors))


def mae(errors: list[float]) -> float:
    return math.fsum(abs(e) for e in errors) / len(errors)


def summary_metric(y: list[float], predictions: list[float]) -> dict:
    require(len(y) == len(predictions), "Vetores de alvo/previsão com tamanhos distintos")
    require(all(isinstance(p, (float, int)) and math.isfinite(p) for p in predictions),
            "Previsão ausente ou não finita; não calcular RMSE reduzindo denominador")
    errors = [p - obs for p, obs in zip(predictions, y)]
    return {"rmse_h_1": rmse(errors), "mae_h_1": mae(errors),
            "rmse_internas_7_h_1": rmse(errors[1:8]),
            "mae_internas_7_h_1": mae(errors[1:8]),
            "rmse_extremas_2_h_1": rmse([errors[0], errors[8]]),
            "mae_extremas_2_h_1": mae([errors[0], errors[8]]),
            "n_negative": sum(p < 0 for p in predictions)}


def write_csv(path: Path, rows: list[dict]) -> None:
    require(bool(rows), f"CSV vazio: {path}")
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def verify_frozen_sources() -> tuple[dict, list[float], dict]:
    summary = read(SOURCE_SUMMARY)
    gate, manifest = read(GATE), read(MANIFEST)
    require(gate.get("approved") is True, "Gate não aprovado")
    require(summary["hashes"] == manifest["hashes"], "Hashes do resumo divergem do manifesto")
    frozen_paths = {"dados_sha256": DATA, "protocolo_sha256": PROTOCOL,
                    "runner_sha256": RUNNER, "fonte_html_sha256": SOURCE_HTML,
                    "auditoria_sha256": AUDIT, "adendo_fonte_sha256": ADDENDUM,
                    "dados_conferidos_sha256": VALIDATED}
    for key, value in summary["hashes"].items():
        require(gate.get(key) == value, f"Gate divergente: {key}")
        require(sha(frozen_paths[key]) == value, f"Arquivo congelado mudou após o ajuste: {key}")
    data, validated = read(DATA), read(VALIDATED)
    require(data["mu_h_1"] == validated["mu"], "Alvos não conferem com a transcrição independente")
    require([10 * v for v in data["S_g_100mL"]] == list(LEVELS_G_L), "Unidades/concentrações divergentes")
    require(summary["n_concentracoes"] == 9 and summary["n_sementes"] == 3, "Contagens inesperadas")
    input_hashes = {p.relative_to(BENCH).as_posix() if p.is_relative_to(BENCH) else p.name: sha(p)
                    for p in (SOURCE_SUMMARY, SOURCE_PUBLISHED, SOURCE_POINTS, DATA, VALIDATED, GATE, MANIFEST)}
    return summary, [float(v) for v in data["mu_h_1"]], input_hashes


def collect(summary: dict, y: list[float]) -> tuple[list[dict], list[dict], list[dict], dict]:
    predictions = {arm: {name: [None] * 9 for name in (*MODELS, *REFERENCES, *(f"PySR_{s}" for s in SEEDS))}
                   for arm in ARMS}
    selection_rows, source_hashes = [], []
    gp_changes = 0
    classic_changes = 0
    candidate_status_changes = 0
    candidate_total = 0
    searches_with_candidate_status_change = 0
    classic_attempt_status_changes = 0
    classic_attempt_failed = 0
    classic_attempt_not_converged = 0
    selected_classic_boundary = {name: 0 for name in MODELS}
    selected_classic_nonconverged = {name: 0 for name in MODELS}
    selected_gp_complexity = []
    selected_gp_train_rmse = []
    selected_gp_loss = []
    gp_seconds = []
    classic_seconds = []
    example = {}

    for fold in range(1, 10):
        folder = RESULTS / f"loo_{fold:02d}"
        classic_path = folder / "classicos.json"
        classic = read(classic_path)
        source_hashes.append({"arquivo": classic_path.relative_to(BENCH).as_posix(), "sha256": sha(classic_path)})
        require(classic["manifest_hashes"] == summary["hashes"], f"Hash de ajuste clássico divergente loo {fold}")
        close(classic["held_S_g_L"], LEVELS_G_L[fold - 1], f"concentração loo {fold}")
        require(len(classic["models"]) == 4, f"Número de modelos clássicos loo {fold}")
        for arm in ARMS:
            refs = classic["references"]
            predictions[arm]["media"][fold - 1] = refs["previsoes_media_h_1"][fold - 1]
            predictions[arm]["interpolacao"][fold - 1] = refs["previsoes_interpolacao_extensao_constante_h_1"][fold - 1]

        for model in classic["models"]:
            name = model["model"]
            require(name in MODELS and len(model["attempts"]) == 16, f"Tentativas clássicas inesperadas {name} loo {fold}")
            for attempt in model["attempts"]:
                if attempt.get("failed"):
                    classic_attempt_failed += 1
                else:
                    classic_attempt_not_converged += not attempt["success_flag"]
                    classic_attempt_status_changes += (
                        attempt["diagnostic"][ARMS[0]]["admissible"]
                        != attempt["diagnostic"][ARMS[1]]["admissible"]
                    )
            classic_seconds.append(model["duration_seconds"])
            a, b = (model["selections"][arm] for arm in ARMS)
            require(not a["failed"] and not b["failed"], f"Seleção clássica falhou {name} loo {fold}")
            changed = (a["selected_initialization"] != b["selected_initialization"]
                       or a["parameters"] != b["parameters"])
            classic_changes += changed
            selected_classic_boundary[name] += bool(a["boundary_indices_zero_based"])
            selected_classic_nonconverged[name] += not a["success_flag"]
            selection_rows.append({
                "tipo": "classico", "modelo": name, "loo": fold, "S_reservado_g_L": LEVELS_G_L[fold - 1],
                "semente": "", "selecionado_principal": a["selected_initialization"],
                "selecionado_local": b["selected_initialization"], "mudou_A_B": changed,
                "complexity_g": "", "rmse_treino_principal_h_1": a["train"]["rmse_h_1"],
                "loss_treino_principal": a["sse_train_h_2"],
                "parametros_principal_x": json.dumps(a["parameters"], separators=(",", ":")),
                "indices_parametros_no_limite": json.dumps(a["boundary_indices_zero_based"]),
                "convergencia_selecionada": a["success_flag"],
                "duracao_ajuste_s": model["duration_seconds"],
                "equacao_mu_xg": "",
            })
            for arm in ARMS:
                selected = model["selections"][arm]
                require(selected["diagnostic"]["admissible"], f"Clássico selecionado inadmissível {name} loo {fold}")
                predictions[arm][name][fold - 1] = selected["predictions_mu_h_1"][fold - 1]

        for seed in SEEDS:
            path = folder / f"semente_{seed}" / "resultado.json"
            obj = read(path)
            source_hashes.append({"arquivo": path.relative_to(BENCH).as_posix(), "sha256": sha(path)})
            require(obj["manifest_hashes"] == summary["hashes"], f"Hash PySR divergente loo {fold}, semente {seed}")
            require(not obj["failed"] and not obj["timeout_reached"], f"Busca PySR incompleta loo {fold}, semente {seed}")
            require(obj["seed"] == seed and len(obj["candidates"]) == obj["candidate_count"], f"Candidatas inconsistentes loo {fold}, semente {seed}")
            a, b = (obj["selections"][arm] for arm in ARMS)
            require(not a["failed"] and not b["failed"], f"Seleção PySR falhou loo {fold}, semente {seed}")
            changed = a["selected_index"] != b["selected_index"] or a["equation_normalized_x"] != b["equation_normalized_x"]
            gp_changes += changed
            changed_candidates_here = sum(c["diagnostic"][ARMS[0]]["admissible"] != c["diagnostic"][ARMS[1]]["admissible"] for c in obj["candidates"])
            candidate_total += len(obj["candidates"])
            candidate_status_changes += changed_candidates_here
            searches_with_candidate_status_change += changed_candidates_here > 0
            selected_gp_complexity.append(a["complexity_g"])
            selected_gp_train_rmse.append(a["train"]["rmse_h_1"])
            selected_gp_loss.append(a["loss_train"])
            gp_seconds.append(obj["duration_seconds"])
            selection_rows.append({
                "tipo": "PySR", "modelo": "PySR", "loo": fold, "S_reservado_g_L": LEVELS_G_L[fold - 1],
                "semente": seed, "selecionado_principal": a["selected_index"],
                "selecionado_local": b["selected_index"], "mudou_A_B": changed,
                "complexity_g": a["complexity_g"], "rmse_treino_principal_h_1": a["train"]["rmse_h_1"],
                "loss_treino_principal": a["loss_train"],
                "parametros_principal_x": "", "indices_parametros_no_limite": "",
                "convergencia_selecionada": "", "duracao_ajuste_s": obj["duration_seconds"],
                "equacao_mu_xg": a["equation_normalized_x"],
            })
            for arm in ARMS:
                selected = obj["selections"][arm]
                require(selected["diagnostic"]["admissible"], f"PySR selecionado inadmissível loo {fold}, semente {seed}")
                predictions[arm][f"PySR_{seed}"][fold - 1] = selected["predictions_mu_h_1"][fold - 1]
            if seed == 42 and fold in (5, 9):
                example[f"loo_{fold:02d}_seed_42"] = {
                    "S_reservado_g_L": LEVELS_G_L[fold - 1],
                    "mu_observado_h_1": y[fold - 1],
                    "mu_previsto_h_1": a["predictions_mu_h_1"][fold - 1],
                    "erro_absoluto_reservado_h_1": abs(a["predictions_mu_h_1"][fold - 1] - y[fold - 1]),
                    "rmse_treino_h_1": a["train"]["rmse_h_1"],
                    "complexity_g": a["complexity_g"],
                    "equacao": a["equation_normalized_x"],
                    "loss_treino": a["loss_train"],
                    "score_original_repr": a["score_original_repr"],
                    "dominio_triagem_x": a["diagnostic"]["domain_x"],
                }

    require(len(source_hashes) == 36 and len(selection_rows) == 63, "Contagem de arquivos/seleções divergente")
    metric_rows, prediction_rows, recalculated = [], [], {}
    for arm in ARMS:
        recalculated[arm] = {}
        for name, values in predictions[arm].items():
            current = summary_metric(y, values)
            recalculated[arm][name] = current
            frozen = summary["resumo"][arm][name]
            for metric_name in ("rmse_h_1", "mae_h_1"):
                close(current[metric_name], frozen[metric_name], f"{arm}/{name}/{metric_name}")
            close(current["rmse_internas_7_h_1"], frozen["internas_7"]["rmse_h_1"], f"{arm}/{name}/RMSE internas")
            close(current["rmse_extremas_2_h_1"], frozen["extremas_2"]["rmse_h_1"], f"{arm}/{name}/RMSE extremos")
            metric_rows.append({"braco": arm, "procedimento": name, "n_reservas": 9,
                                "rmse_9_h_1": current["rmse_h_1"], "mae_9_h_1": current["mae_h_1"],
                                "rmse_internas_7_h_1": current["rmse_internas_7_h_1"],
                                "mae_internas_7_h_1": current["mae_internas_7_h_1"],
                                "rmse_extremas_2_h_1": current["rmse_extremas_2_h_1"],
                                "mae_extremas_2_h_1": current["mae_extremas_2_h_1"],
                                "previsoes_negativas": current["n_negative"]})
            for i, value in enumerate(values):
                prediction_rows.append({"braco": arm, "procedimento": name, "loo": i + 1,
                                        "S_reservado_g_L": LEVELS_G_L[i], "classe": "extrema" if i in (0, 8) else "interna",
                                        "mu_observado_h_1": y[i], "mu_previsto_h_1": value,
                                        "erro_reservado_h_1": value - y[i], "erro_quadrado_h_2": (value - y[i]) ** 2})

        gp = [recalculated[arm][f"PySR_{seed}"] for seed in SEEDS]
        published_gp = summary["resumo"][arm]["PySR_mediana_sementes"]
        close(median(v["rmse_h_1"] for v in gp), published_gp["rmse_h_1"], f"{arm} GP mediana RMSE")
        close(median(v["mae_h_1"] for v in gp), published_gp["mae_h_1"], f"{arm} GP mediana MAE")
        close(median(v["rmse_internas_7_h_1"] for v in gp), published_gp["rmse_internas_7_mediana_h_1"], f"{arm} GP internas")
        close(median(v["rmse_extremas_2_h_1"] for v in gp), published_gp["rmse_extremas_2_mediana_h_1"], f"{arm} GP extremos")
        metric_rows.append({"braco": arm, "procedimento": "PySR_mediana_3_sementes", "n_reservas": 9,
                            "rmse_9_h_1": median(v["rmse_h_1"] for v in gp),
                            "mae_9_h_1": median(v["mae_h_1"] for v in gp),
                            "rmse_internas_7_h_1": median(v["rmse_internas_7_h_1"] for v in gp),
                            "mae_internas_7_h_1": median(v["mae_internas_7_h_1"] for v in gp),
                            "rmse_extremas_2_h_1": median(v["rmse_extremas_2_h_1"] for v in gp),
                            "mae_extremas_2_h_1": median(v["mae_extremas_2_h_1"] for v in gp),
                            "previsoes_negativas": sum(v["n_negative"] for v in gp)})

    for name in predictions[ARMS[0]]:
        require(predictions[ARMS[0]][name] == predictions[ARMS[1]][name], f"Previsões A/B diferem em {name}")

    aiba = predictions[ARMS[0]]["Aiba"]
    squared_differences = {}
    for seed in SEEDS:
        gp = predictions[ARMS[0]][f"PySR_{seed}"]
        squared_differences[str(seed)] = [((gp[i] - y[i]) ** 2 - (aiba[i] - y[i]) ** 2) for i in range(9)]
    median_differences = [median(squared_differences[str(seed)][i] for seed in SEEDS) for i in range(9)]
    dominant = max(range(9), key=lambda i: median_differences[i])

    details = {
        "source_result_hashes": source_hashes,
        "gp_selected_changes_A_B": gp_changes,
        "gp_total_searches": 27,
        "classic_selected_changes_A_B": classic_changes,
        "classic_total_family_folds": 36,
        "classic_total_branch_selections": 72,
        "candidate_admissibility_status_changes": candidate_status_changes,
        "candidate_total_across_27_searches": candidate_total,
        "searches_with_candidate_admissibility_change": searches_with_candidate_status_change,
        "classic_attempt_admissibility_status_changes": classic_attempt_status_changes,
        "classic_attempts_total": 576,
        "classic_attempts_failed": classic_attempt_failed,
        "classic_attempts_not_converged": classic_attempt_not_converged,
        "all_reserved_predictions_identical_A_B": True,
        "classic_boundary_selected_count_by_model": selected_classic_boundary,
        "classic_nonconverged_selected_count_by_model": selected_classic_nonconverged,
        "gp_complexity_g_median_min_max": [median(selected_gp_complexity), min(selected_gp_complexity), max(selected_gp_complexity)],
        "gp_train_rmse_median_h_1": median(selected_gp_train_rmse),
        "gp_train_loss_median": median(selected_gp_loss),
        "gp_duration_total_s": sum(gp_seconds),
        "classic_duration_total_s": sum(classic_seconds),
        "example_retrospective": example,
        "diferenca_erro_quadrado_PySR_menos_Aiba_por_semente_h_2": squared_differences,
        "diferenca_mediana_entre_sementes_por_concentracao_h_2": dict(zip(LEVELS_G_L, median_differences)),
        "maior_diferenca_mediana_concentracao_g_L": LEVELS_G_L[dominant],
        "maior_diferenca_mediana_h_2": median_differences[dominant],
        "recalculated_metrics": recalculated,
    }
    return metric_rows, prediction_rows, selection_rows, details


def verify_published(published: dict, y: list[float]) -> dict:
    diagnostic = {}
    for name in ("Monod", "Haldane", "Aiba"):
        item = published[name]
        require(item["mu_observado_h_1"] == y, f"Curva publicada com alvo divergente: {name}")
        predicted = item["mu_previsto_h_1"]
        errors = [p - obs for p, obs in zip(predicted, y)]
        rel = [e / obs for e, obs in zip(errors, y)]
        close(rmse(errors), item["rmse_absoluto_proprio_h_1"], f"RMSE absoluto publicado {name}")
        close(rmse(rel), item["rmse_residuo_relativo_proprio_adimensional"], f"RMSE relativo publicado {name}")
        diagnostic[name] = {"rmse_absoluto_proprio_h_1": rmse(errors),
                            "rmse_relativo_proprio_adimensional": rmse(rel),
                            "rmse_impresso_sem_unidade_esclarecida": item["rmse_impresso_na_tabela_2"],
                            "diferenca_relativo_menos_impresso": rmse(rel) - item["rmse_impresso_na_tabela_2"]}
    return diagnostic


def plot_main(prediction_rows: list[dict]) -> None:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    selected = [r for r in prediction_rows if r["braco"] == ARMS[0]]
    styles = {
        "observado": (-0.27, "o", "#111111", True, 42),
        "Aiba": (-0.13, "s", "#5E5E5E", False, 32),
        "PySR_42": (0.0, "^", "#222222", False, 33),
        "PySR_43": (0.13, "D", "#777777", False, 30),
        "PySR_44": (0.26, "v", "#AAAAAA", False, 33),
    }
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(8.6, 4.6), layout="constrained")
    for name, (offset, marker, color, filled, size) in styles.items():
        if name == "observado":
            values = [next(r["mu_observado_h_1"] for r in selected if r["loo"] == fold) for fold in range(1, 10)]
            label = "Observado (taxa tabelada)"
        else:
            values = [next(r["mu_previsto_h_1"] for r in selected if r["loo"] == fold and r["procedimento"] == name)
                      for fold in range(1, 10)]
            label = "Aiba reajustado, reserva" if name == "Aiba" else f"PySR semente {name[-2:]}, reserva"
        ax.scatter([i + offset for i in range(1, 10)], values,
                   marker=marker, s=size, edgecolor=color,
                   facecolor=color if filled else "white", linewidth=1.25,
                   label=label, zorder=3 if name == "observado" else 2)
    ax.set_xticks(range(1, 10), [str(v) for v in LEVELS_G_L])
    ax.set_xlim(0.55, 9.45)
    ax.set_ylim(0.014, 0.061)
    ax.set_xlabel("Concentração inteira reservada (g/L)")
    ax.set_ylabel("μ observado ou previsto (h⁻¹)")
    ax.grid(axis="y", linewidth=0.5, color="#DDDDDD")
    ax.legend(frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=3)
    fig.savefig(HERE / "previsoes_reservadas_principal.png", dpi=220, facecolor="white")
    plt.close(fig)


def main() -> None:
    summary, y, input_hashes = verify_frozen_sources()
    published = verify_published(read(SOURCE_PUBLISHED), y)
    metric_rows, prediction_rows, selection_rows, details = collect(summary, y)
    # Exportar apenas após conferir todas as contagens e métricas contra o resumo congelado.
    write_csv(HERE / "quadro_metricas.csv", metric_rows)
    write_csv(HERE / "previsoes_uma_por_reserva.csv", prediction_rows)
    write_csv(HERE / "selecoes_A_B.csv", selection_rows)
    (HERE / "conferencia_editorial.json").write_text(
        json.dumps({"status": "conferencia_editorial_recalculada_auditoria_independente_pendente",
                    "hashes_entradas": input_hashes, "curvas_publicadas_diagnostico": published,
                    "detalhes": details}, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    plot_main(prediction_rows)
    print(json.dumps({"status": "ok_editorial_nao_aprovacao_independente",
                      "gp_mudancas_A_B": details["gp_selected_changes_A_B"],
                      "classicos_mudancas_A_B": details["classic_selected_changes_A_B"],
                      "concentracao_maior_contraste_PySR_Aiba_g_L": details["maior_diferenca_mediana_concentracao_g_L"]},
                     ensure_ascii=False))


if __name__ == "__main__":
    main()

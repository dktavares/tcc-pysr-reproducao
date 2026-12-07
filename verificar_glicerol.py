"""Recalcula os erros arquivados de glicerol sem ajustar modelos."""
from collections import defaultdict
from hashlib import sha256
import json
from math import fsum, isclose, isfinite, sqrt
from pathlib import Path
from statistics import median


ROOT = (Path(__file__).resolve().parent / "Atualizações" / "2026-11-15_v008_glicerol"
        / "Evidencias" / "glicerol_benchmark")
ARMS = ("principal_0_315_g_L", "ablacao_local")
SEEDS = ("PySR_42", "PySR_43", "PySR_44")
MODELS = ("Monod", "Haldane", "Aiba", "Luong", "media", "interpolacao", *SEEDS)
GROUPS = {
    "total": tuple(range(1, 10)),
    "internas_7": tuple(range(2, 9)),
    "extremas_2": (1, 9),
}


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(actual, expected, where):
    require(isclose(actual, expected, rel_tol=1e-12, abs_tol=1e-14),
            f"{where}: calculado {actual}, arquivado {expected}")


def verify(root=ROOT):
    data_path = root / "dados_candidato.json"
    raw = read_json(data_path)
    observed = dict(enumerate(zip(raw["S_g_100mL"], raw["mu_h_1"], strict=True), 1))
    require(set(observed) == set(GROUPS["total"]), "O extrato deve conter nove concentrações.")

    results = root / "resultados"
    manifest = read_json(results / "manifesto_antes_dos_ajustes.json")["hashes"]
    gate = read_json(root / "GATE_OK.json")
    require(len(manifest) == 7 and all(gate.get(k) == v for k, v in manifest.items()),
            "Os hashes do registro histórico e do manifesto não coincidem.")
    require(sha256(data_path.read_bytes()).hexdigest() == manifest["dados_sha256"],
            "O SHA-256 do extrato publicado difere do registrado na execução.")
    summary = read_json(results / "sintese" / "resumo.json")
    require(summary["hashes"] == manifest, "A síntese pertence a outra execução.")

    rows = read_json(results / "sintese" / "previsoes_reservadas.json")
    predictions = defaultdict(dict)
    for row in rows:
        arm, model, index = row["arm"], row["model"], row["held_index"]
        key = (arm, model)
        require(arm in ARMS and model in MODELS and index in observed,
                f"Previsão com identificador inesperado: {key}/{index}.")
        require(index not in predictions[key], f"Previsão duplicada: {key}/{index}.")
        s, y = observed[index]
        compare(row["S_g_L"], s * 10, f"concentração {key}/{index}")
        compare(row["mu_observado_h_1"], y, f"observação {key}/{index}")
        expected_class = "extrema" if index in GROUPS["extremas_2"] else "interna"
        require(row["classe"] == expected_class, f"Classificação incorreta: {key}/{index}.")
        yhat = row["mu_previsto_h_1"]
        require(yhat is not None and isfinite(yhat), f"Previsão não finita: {key}/{index}.")
        residual = yhat - y
        compare(residual, row["erro_h_1"], f"resíduo {key}/{index}")
        predictions[key][index] = residual

    summaries = summary["resumo"]
    recomputed = {}
    for arm in ARMS:
        for model in MODELS:
            key = (arm, model)
            errors = predictions[key]
            require(set(errors) == set(observed), f"Reservas incompletas: {key}.")
            result = {}
            for group, indices in GROUPS.items():
                subset = [errors[i] for i in indices]
                rmse = sqrt(fsum(e * e for e in subset) / len(subset))
                mae = fsum(abs(e) for e in subset) / len(subset)
                archived = summaries[arm][model]
                if group != "total":
                    archived = archived[group]
                compare(rmse, archived["rmse_h_1"], f"RMSE {key}/{group}")
                compare(mae, archived["mae_h_1"], f"MAE {key}/{group}")
                result[group] = {"rmse": rmse, "mae": mae}
            recomputed[key] = result

        archived = summaries[arm]["PySR_mediana_sementes"]
        require(archived["n_complete_seeds"] == len(SEEDS), f"Sementes incompletas: {arm}.")
        for metric in ("rmse", "mae"):
            for group in GROUPS:
                scores = [recomputed[arm, seed][group][metric] for seed in SEEDS]
                key = f"{metric}_h_1" if group == "total" else f"{metric}_{group}_mediana_h_1"
                compare(median(scores), archived[key], f"{key} {arm}")
                if group == "total":
                    low, high = archived[f"{metric}_min_max_h_1"]
                    compare(min(scores), low, f"{metric} mínimo {arm}")
                    compare(max(scores), high, f"{metric} máximo {arm}")
    return len(rows), recomputed


def main():
    count, metrics = verify()
    arm = ARMS[0]
    aiba = metrics[arm, "Aiba"]["total"]["rmse"]
    pysr = median(metrics[arm, seed]["total"]["rmse"] for seed in SEEDS)
    print(f"{count} previsões salvas conferidas; RMSE e MAE coincidem com o resumo.")
    print(f"Glicerol, nove reservas: Aiba {aiba:.5f} h⁻¹; mediana PySR {pysr:.5f} h⁻¹ (RMSE).")


if __name__ == "__main__":
    main()

"""Benchmark condicionado da linha comercial de Sadhukhan et al. (2016).

hashes: leitura apenas, para preparar GATE_OK.json.
status: leitura apenas do gate, progresso e saídas.
fit: 9 LOO, 36 ajustes clássicos e 27 buscas PySR; requer gate.
evaluate: abre os alvos reservados após todos os arquivos de previsão; requer gate.

Não importa scripts congelados nem altera resultados anteriores.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import time
import traceback
from datetime import datetime, timezone
from pathlib import Path

os.environ.setdefault("JULIA_PKG_OFFLINE", "true")
os.environ.setdefault("PYTHON_JULIAPKG_OFFLINE", "yes")
os.environ.setdefault("JULIA_NUM_THREADS", "1")

import numpy as np
from scipy.optimize import least_squares


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
DATA = HERE / "dados_candidato.json"
PROTOCOL = HERE / "PROTOCOLO_GLICEROL.md"
SOURCE = ROOT / "melhorias_v008_2026-11-14" / "glicerol_fonte" / "Sadhukhan_2016_original_PMC.html"
AUDIT = ROOT / "melhorias_v008_2026-11-14" / "glicerol_fonte" / "AUDITORIA_ELEGIBILIDADE_TERRA.md"
ADDENDUM = ROOT / "melhorias_v008_2026-11-14" / "glicerol_fonte" / "ADENDO_FONTE_ARQUIVADA.md"
VALIDATED_DATA = ROOT / "melhorias_v008_2026-11-14" / "glicerol_fonte" / "dados_comerciais_conferidos.json"
GATE = HERE / "GATE_OK.json"
RESULTS = HERE / "resultados"
MODELS = {"Monod": 2, "Haldane": 3, "Aiba": 3, "Luong": 4}
ARMS = ("principal_0_315_g_L", "ablacao_local")
SEEDS = (42, 43, 44)
EXPECTED_S_ORIGINAL = (1, 2, 3, 5, 10, 15, 20, 25, 30)
EXPECTED_MU = (0.025, 0.035, 0.038, 0.050, 0.057, 0.045, 0.041, 0.030, 0.029)
DOMAIN_MAIN_X_MAX = 3.15
TOL_NONNEGATIVE = -1e-8
N_GRID = 2001
SEARCH_TIMEOUT_SECONDS = 20 * 60
ROUND_BUDGET_SECONDS = 4 * 60 * 60


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stamp() -> str:
    return datetime.now(timezone.utc).isoformat()


def clean(value):
    if isinstance(value, dict):
        return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [clean(v) for v in value]
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(value) if np.isfinite(value) else None
    return value


def save(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(json.dumps(clean(value), ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temp.replace(path)


def log_progress(event: str, **fields) -> None:
    RESULTS.mkdir(parents=True, exist_ok=True)
    line = {"utc": stamp(), "event": event, **fields}
    with (RESULTS / "progresso.log").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(clean(line), ensure_ascii=False, allow_nan=False) + "\n")
    print(event, *[f"{key}={value}" for key, value in fields.items()], flush=True)


def current_hashes() -> dict:
    for path in (DATA, PROTOCOL, SOURCE, AUDIT, ADDENDUM, VALIDATED_DATA):
        if not path.is_file():
            raise FileNotFoundError(path)
    return {
        "dados_sha256": sha(DATA),
        "protocolo_sha256": sha(PROTOCOL),
        "runner_sha256": sha(Path(__file__)),
        "fonte_html_sha256": sha(SOURCE),
        "auditoria_sha256": sha(AUDIT),
        "adendo_fonte_sha256": sha(ADDENDUM),
        "dados_conferidos_sha256": sha(VALIDATED_DATA),
    }


def check_gate() -> dict:
    if not GATE.is_file():
        raise RuntimeError("Execução bloqueada: falta GATE_OK.json aprovado após auditoria da fonte")
    gate = json.loads(GATE.read_text(encoding="utf-8"))
    if gate.get("approved") is not True or not gate.get("approval_note"):
        raise RuntimeError("Gate sem aprovação explícita e nota de autorização")
    hashes = current_hashes()
    for key, value in hashes.items():
        if gate.get(key) != value:
            raise RuntimeError(f"Gate inválido: hash diferente para {key}")
    return hashes


def load_data() -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    source = json.loads(DATA.read_text(encoding="utf-8"))
    validated = json.loads(VALIDATED_DATA.read_text(encoding="utf-8"))
    if source["fonte_html_sha256"] != sha(SOURCE):
        raise RuntimeError("O hash do HTML não coincide com o registrado na transcrição")
    if validated["fonte_sha256"] != sha(SOURCE) or validated["S"] != source["S_g_100mL"] or validated["mu"] != source["mu_h_1"]:
        raise RuntimeError("Transcrição de entrada divergente do extrato conferido contra a Tabela 1")
    if tuple(source["S_g_100mL"]) != EXPECTED_S_ORIGINAL or tuple(source["mu_h_1"]) != EXPECTED_MU:
        raise RuntimeError("A série mudou; revisar fonte, protocolo e gate antes do ajuste")
    if source["linha"] != "Commercial (lab grade)" or source["doi"] != "10.1016/j.btre.2016.03.008":
        raise RuntimeError("Linha/fonte divergente")
    s_original = np.asarray(source["S_g_100mL"], dtype=float)
    y = np.asarray(source["mu_h_1"], dtype=float)
    s_g_l = 10.0 * s_original
    x = s_g_l / 100.0
    assert len(x) == 9 and np.all(np.diff(x) > 0) and np.all(y > 0)
    return s_original, x, y


def domains(x_train: np.ndarray) -> dict:
    return {ARMS[0]: DOMAIN_MAIN_X_MAX, ARMS[1]: 1.05 * float(np.max(x_train))}


def kinetics(name: str, x, parameters) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    a, k = parameters[:2]
    with np.errstate(all="ignore"):
        if name == "Monod":
            return a * x / (k + x)
        if name == "Haldane":
            return a * x / (k + x + x * x / parameters[2])
        if name == "Aiba":
            return a * x / (k + x) * np.exp(-x / parameters[2])
        if name == "Luong":
            return a * x / (k + x) * np.maximum(1 - x / parameters[2], 0) ** parameters[3]
    raise ValueError(name)


def diagnose(predict, x_train: np.ndarray, y_train: np.ndarray, domain_x_max: float) -> dict:
    grid = np.linspace(0.0, domain_x_max, N_GRID)
    cap = max(2 * float(np.max(y_train)), float(np.max(y_train)) + 0.05)
    try:
        with np.errstate(all="ignore"):
            values = np.asarray(predict(grid), dtype=float).reshape(-1)
        if values.size == 1:
            values = np.full_like(grid, float(values[0]))
        finite = values.shape == grid.shape and bool(np.isfinite(values).all())
        nonnegative = finite and float(np.min(values)) >= TOL_NONNEGATIVE
        amplitude = finite and float(np.max(values)) <= cap
        return {
            "admissible": bool(finite and nonnegative and amplitude),
            "finite": bool(finite),
            "nonnegative": bool(nonnegative),
            "amplitude_ok": bool(amplitude),
            "cap_h_1": cap,
            "domain_x": [0.0, domain_x_max],
            "minimum_h_1": float(np.min(values)) if finite else None,
            "maximum_h_1": float(np.max(values)) if finite else None,
            "peak_x_grid": float(grid[int(np.argmax(values))]) if finite else None,
            "continuous_validity_proved": False,
        }
    except Exception as exc:
        return {
            "admissible": False,
            "finite": False,
            "nonnegative": False,
            "amplitude_ok": False,
            "cap_h_1": cap,
            "domain_x": [0.0, domain_x_max],
            "error": repr(exc),
            "continuous_validity_proved": False,
        }


def prediction_list(predict, x_all: np.ndarray) -> tuple[list, list]:
    """Preserva números negativos/extremos e sinaliza não finitos sem truncar."""
    try:
        with np.errstate(all="ignore"):
            values = np.asarray(predict(x_all), dtype=float).reshape(-1)
        if values.size == 1:
            values = np.full_like(x_all, float(values[0]))
        if values.shape != x_all.shape:
            raise ValueError(f"Forma de previsão inesperada: {values.shape}")
        return [float(v) if np.isfinite(v) else None for v in values], ["finite" if np.isfinite(v) else "nonfinite" for v in values]
    except Exception as exc:
        return [None] * len(x_all), [f"error: {exc!r}"] * len(x_all)


def classic_bounds(name: str, x_train: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    n = MODELS[name]
    lo = np.array([1e-5, 1e-4] + ([1e-4] if n >= 3 else []) + ([0.05] if n == 4 else []))
    hi = np.array([10.0, 100.0] + ([100.0] if n >= 3 else []) + ([5.0] if n == 4 else []))
    if name == "Luong":
        lo[2] = float(np.max(x_train)) * (1 + 1e-6)
    return lo, hi


def classic_fit(name: str, x_train: np.ndarray, y_train: np.ndarray, x_all: np.ndarray) -> dict:
    start_time = time.perf_counter()
    n = MODELS[name]
    lo, hi = classic_bounds(name, x_train)
    initial = [float(np.max(y_train)) * 1.5, float(np.median(x_train))]
    if n >= 3:
        initial.append(float(np.max(x_train)) * 1.5)
    if n == 4:
        initial.append(1.0)
    starts = [np.clip(initial, lo * 1.001, hi * 0.999)]
    rng = np.random.default_rng(42)
    starts.extend(np.exp(rng.uniform(np.log(lo), np.log(hi), size=(15, n))))
    attempts = []
    scale = max(float(np.max(np.abs(y_train))), 1e-8)
    for j, start in enumerate(starts):
        tick = time.perf_counter()
        try:
            fit = least_squares(
                lambda p: (kinetics(name, x_train, p) - y_train) / scale,
                start,
                bounds=(lo, hi),
                max_nfev=3000,
                x_scale="jac",
            )
            p = fit.x
            predict = lambda z: kinetics(name, z, p)
            with np.errstate(all="ignore"):
                residuals = kinetics(name, x_train, p) - y_train
                sse = float(np.sum(residuals * residuals))
            diag = {arm: diagnose(predict, x_train, y_train, top) for arm, top in domains(x_train).items()}
            boundary = sorted(set(np.where((p - lo) <= 1e-5 * np.maximum(lo, 1e-8))[0].tolist()
                                  + np.where((hi - p) <= 1e-5 * hi)[0].tolist()))
            attempts.append({
                "initialization": j,
                "parameters": p,
                "sse_train_h_2": sse,
                "success_flag": bool(fit.success),
                "nfev": int(fit.nfev),
                "boundary_indices_zero_based": boundary,
                "diagnostic": diag,
                "duration_seconds": time.perf_counter() - tick,
            })
        except Exception as exc:
            attempts.append({"initialization": j, "failed": True, "error": repr(exc), "duration_seconds": time.perf_counter() - tick})
    selections = {}
    for arm in ARMS:
        good = [a for a in attempts if np.isfinite(a.get("sse_train_h_2", np.nan)) and a["diagnostic"][arm]["admissible"]]
        if not good:
            selections[arm] = {"failed": True, "error": "Nenhuma tentativa clássica admissível"}
            continue
        best = min(good, key=lambda a: a["sse_train_h_2"])
        p = np.asarray(best["parameters"], dtype=float)
        predictions, status = prediction_list(lambda z: kinetics(name, z, p), x_all)
        train_predictions, _ = prediction_list(lambda z: kinetics(name, z, p), x_train)
        selections[arm] = {
            "failed": False,
            "selected_initialization": best["initialization"],
            "parameters": p,
            "sse_train_h_2": best["sse_train_h_2"],
            "success_flag": best["success_flag"],
            "boundary_indices_zero_based": best["boundary_indices_zero_based"],
            "diagnostic": best["diagnostic"][arm],
            "train": metric([float(v) for v in y_train], train_predictions),
            "predictions_mu_h_1": predictions,
            "prediction_status": status,
        }
    return {
        "model": name,
        "coefficient_count": n,
        "bounds": {"lower": lo, "upper": hi},
        "attempts": attempts,
        "selections": selections,
        "duration_seconds": time.perf_counter() - start_time,
    }


def pysr_fit(x_train: np.ndarray, y_train: np.ndarray, x_all: np.ndarray, seed: int, folder: Path, PySRRegressor) -> dict:
    start_time = time.perf_counter()
    model = PySRRegressor(
        niterations=80,
        populations=12,
        maxsize=25,
        precision=64,
        parallelism="serial",
        deterministic=True,
        random_state=seed,
        progress=False,
        verbosity=0,
        model_selection="best",
        binary_operators=["+", "-", "*", "/", "^"],
        unary_operators=["square", "exp"],
        constraints={"^": (10, 1), "exp": 10},
        timeout_in_seconds=SEARCH_TIMEOUT_SECONDS,
        output_directory=str(folder / "pysr_runs"),
    )
    fit_started = time.perf_counter()
    model.fit(x_train[:, None], y_train / x_train, weights=(x_train / np.max(x_train)) ** 2)
    fit_duration = time.perf_counter() - fit_started
    frame = model.equations_.copy()
    candidates = []

    def make_predict(function):
        def predict(z):
            z = np.asarray(z, dtype=float).reshape(-1)
            with np.errstate(all="ignore"):
                g = np.asarray(function(z[:, None]), dtype=float).reshape(-1)
                if g.size == 1:
                    g = np.full_like(z, float(g[0]))
                return z * g
        return predict

    for index, row in frame.iterrows():
        predict = make_predict(row["lambda_format"])
        diagnostics = {arm: diagnose(predict, x_train, y_train, top) for arm, top in domains(x_train).items()}
        try:
            score_value = float(row["score"])
        except (TypeError, ValueError):
            score_value = math.nan
        score_status = "nan" if math.isnan(score_value) else ("+inf" if score_value == math.inf else ("-inf" if score_value == -math.inf else "finite"))
        candidates.append({
            "candidate_index": int(index),
            "equation_normalized_x": "x*(" + str(row["sympy_format"]).replace("x0", "x") + ")",
            "complexity_g": int(row["complexity"]),
            "loss_train": float(row["loss"]),
            "score_original": score_value if math.isfinite(score_value) else None,
            "score_original_repr": repr(score_value),
            "score_status": score_status,
            "diagnostic": diagnostics,
            "_predict": predict,
            "_score_value": score_value,
        })
    selections = {}
    for arm in ARMS:
        valid = [c for c in candidates if c["diagnostic"][arm]["admissible"] and np.isfinite(c["loss_train"]) and c["score_status"] != "nan"]
        if not valid:
            selections[arm] = {"failed": True, "error": "Nenhuma candidata PySR admissível", "admissible_count": 0}
            continue
        min_loss = min(c["loss_train"] for c in valid)
        eligible = [c for c in valid if c["loss_train"] <= 1.5 * min_loss]
        best = max(eligible, key=lambda c: c["_score_value"])
        predictions, status = prediction_list(best["_predict"], x_all)
        train_predictions, _ = prediction_list(best["_predict"], x_train)
        selections[arm] = {
            "failed": False,
            "selected_index": best["candidate_index"],
            "equation_normalized_x": best["equation_normalized_x"],
            "complexity_g": best["complexity_g"],
            "loss_train": best["loss_train"],
            "score_original": best["score_original"],
            "score_original_repr": best["score_original_repr"],
            "score_status": best["score_status"],
            "admissible_count": len(valid),
            "eligible_count": len(eligible),
            "diagnostic": best["diagnostic"][arm],
            "train": metric([float(v) for v in y_train], train_predictions),
            "predictions_mu_h_1": predictions,
            "prediction_status": status,
        }
    for candidate in candidates:
        candidate.pop("_predict")
        candidate.pop("_score_value")
    return {
        "seed": seed,
        "failed": fit_duration >= SEARCH_TIMEOUT_SECONDS - 10,
        "timeout_reached": fit_duration >= SEARCH_TIMEOUT_SECONDS - 10,
        "fit_duration_seconds": fit_duration,
        "candidate_count": len(candidates),
        "candidates": candidates,
        "selections": selections,
        "duration_seconds": time.perf_counter() - start_time,
    }


def manifest(hashes: dict) -> dict:
    versions = {name: importlib.metadata.version(name) for name in ("numpy", "scipy", "sympy", "pysr", "pandas")}
    return {
        "started_utc": stamp(),
        "hashes": hashes,
        "python": platform.python_version(),
        "versions": versions,
        "seeds": SEEDS,
        "expected_pysr_searches": 27,
        "expected_classic_family_folds": 36,
        "expected_classic_initializations": 576,
        "split": "9 leave-one-concentration-out folds, 8 train levels each",
        "arms": ARMS,
        "domain_main_x_max": DOMAIN_MAIN_X_MAX,
        "search_timeout_seconds": SEARCH_TIMEOUT_SECONDS,
        "round_budget_seconds": ROUND_BUDGET_SECONDS,
    }


def ensure_manifest(hashes: dict) -> dict:
    path = RESULTS / "manifesto_antes_dos_ajustes.json"
    if path.exists():
        existing = json.loads(path.read_text(encoding="utf-8"))
        if existing.get("hashes") != hashes:
            raise RuntimeError("Manifesto anterior com hashes diferentes; não misturar rodadas")
        return existing
    value = manifest(hashes)
    save(path, value)
    return value


def fit_all() -> None:
    hashes = check_gate()
    _, x, y = load_data()
    run_manifest = ensure_manifest(hashes)
    log_progress("GATE_OK_MANIFEST_SAVED_IMPORTING_PYSR")
    try:
        from pysr import PySRRegressor
    except Exception as exc:
        save(RESULTS / "falha_ambiente.json", {"error": repr(exc), "traceback": traceback.format_exc(), "scientific_result": False})
        raise

    started = time.perf_counter()
    for held in range(9):
        if time.perf_counter() - started > ROUND_BUDGET_SECONDS:
            log_progress("ROUND_BUDGET_STOP", elapsed_seconds=time.perf_counter() - started)
            raise RuntimeError("Rodada excedeu 4 h; resultados parciais preservados, sem avaliação agregada")
        mask = np.arange(9) != held
        x_train, y_train = x[mask], y[mask]
        folder = RESULTS / f"loo_{held + 1:02d}"
        log_progress("START_SPLIT", loo=held + 1, held_S_g_L=float(100 * x[held]))
        meta = {
            "held_index_zero_based": held,
            "held_S_g_L": float(100 * x[held]),
            "train_S_g_L": 100 * x_train,
            "x_all": x,
            "extrapolation": held in (0, 8),
            "manifest_hashes": run_manifest["hashes"],
        }
        classic_path = folder / "classicos.json"
        if not classic_path.exists():
            fitted = [classic_fit(name, x_train, y_train, x) for name in MODELS]
            refs = {
                "media_treino": float(np.mean(y_train)),
                "previsoes_media_h_1": np.full_like(x, float(np.mean(y_train))),
                "previsoes_interpolacao_extensao_constante_h_1": np.interp(x, x_train, y_train),
            }
            save(classic_path, {**meta, "models": fitted, "references": refs})
            log_progress("CLASSICS_DONE", loo=held + 1, models=4)
        else:
            old = json.loads(classic_path.read_text(encoding="utf-8"))
            if old.get("manifest_hashes") != hashes:
                raise RuntimeError(f"Resultado clássico anterior incompatível: {classic_path}")
        for seed in SEEDS:
            if time.perf_counter() - started > ROUND_BUDGET_SECONDS:
                log_progress("ROUND_BUDGET_STOP", loo=held + 1, before_seed=seed, elapsed_seconds=time.perf_counter() - started)
                raise RuntimeError("Rodada excedeu 4 h antes de nova busca; resultados parciais preservados")
            target = folder / f"semente_{seed}" / "resultado.json"
            if target.exists():
                old = json.loads(target.read_text(encoding="utf-8"))
                if old.get("manifest_hashes") != hashes:
                    raise RuntimeError(f"Resultado PySR anterior incompatível: {target}")
                continue
            if (target.parent / "pysr_runs").exists():
                log_progress("INTERRUPTED_SEARCH_STOP", loo=held + 1, seed=seed)
                raise RuntimeError(f"Busca interrompida sem resultado JSON em {target.parent}; revisão manual exigida, sem rerun automático")
            target.parent.mkdir(parents=True, exist_ok=True)
            log_progress("START_SEARCH", loo=held + 1, seed=seed)
            tick = time.perf_counter()
            try:
                result = pysr_fit(x_train, y_train, x, seed, target.parent, PySRRegressor)
            except Exception as exc:
                result = {"seed": seed, "failed": True, "error": repr(exc), "traceback": traceback.format_exc(), "duration_seconds": time.perf_counter() - tick}
            save(target, {**meta, **result})
            log_progress("DONE_SEARCH", loo=held + 1, seed=seed, failed=result["failed"], seconds=result["duration_seconds"])
            done = len(list(RESULTS.glob("loo_*/semente_*/resultado.json")))
            save(RESULTS / "progresso.json", {"completed_searches": done, "expected_searches": 27, "elapsed_seconds": time.perf_counter() - started, "last_update_utc": stamp()})
            if result.get("timeout_reached") or result["duration_seconds"] > SEARCH_TIMEOUT_SECONDS:
                log_progress("TIMEOUT_STOP", loo=held + 1, seed=seed)
                raise RuntimeError("Busca atingiu o teto de 20 min; falha registrada sem substituição, rodada interrompida")
            if time.perf_counter() - started > ROUND_BUDGET_SECONDS:
                log_progress("ROUND_BUDGET_STOP", loo=held + 1, seed=seed, elapsed_seconds=time.perf_counter() - started)
                raise RuntimeError("Rodada excedeu 4 h; resultados parciais preservados, sem avaliação agregada")
        log_progress("DONE_SPLIT", loo=held + 1)
    save(RESULTS / "ajustes_concluidos.json", {"completed_searches": 27, "completed_classic_family_folds": 36, "ended_utc": stamp(), "elapsed_seconds": time.perf_counter() - started, "hashes": hashes})


def metric(y: list[float], predictions: list) -> dict:
    finite = [isinstance(v, (float, int)) and math.isfinite(v) for v in predictions]
    if not all(finite):
        return {"complete": False, "n_total": len(y), "n_finite": sum(finite), "n_negative": sum(v < 0 for v in predictions if isinstance(v, (float, int)) and math.isfinite(v)), "rmse_h_1": None, "mae_h_1": None}
    errors = [float(p) - float(obs) for p, obs in zip(predictions, y)]
    return {"complete": True, "n_total": len(y), "n_finite": len(y), "n_negative": sum(p < 0 for p in predictions), "rmse_h_1": math.sqrt(math.fsum(e * e for e in errors) / len(errors)), "mae_h_1": math.fsum(abs(e) for e in errors) / len(errors)}


def aggregated(y: list[float], predictions: list) -> dict:
    result = metric(y, predictions)
    result["internas_7"] = metric(y[1:8], predictions[1:8])
    result["extremas_2"] = metric([y[0], y[8]], [predictions[0], predictions[8]])
    return result


def published_curves(s_original: np.ndarray, y: np.ndarray) -> dict:
    published = {
        "Monod": {"parameters_original_g_100mL": [0.043, 0.409], "rmse_impresso_na_tabela_2": 0.244},
        "Haldane": {"parameters_original_g_100mL": [0.156, 6.721, 7.513], "rmse_impresso_na_tabela_2": 0.100},
        "Aiba": {"parameters_original_g_100mL": [0.118, 4.310, 22.470], "rmse_impresso_na_tabela_2": 0.081},
    }
    for name, item in published.items():
        predicted = kinetics(name, s_original, item["parameters_original_g_100mL"])
        errors = predicted - y
        relative = errors / y
        item.update({
            "S_g_100mL": s_original,
            "mu_observado_h_1": y,
            "mu_previsto_h_1": predicted,
            "rmse_absoluto_proprio_h_1": float(np.sqrt(np.mean(errors * errors))),
            "mae_absoluto_proprio_h_1": float(np.mean(np.abs(errors))),
            "rmse_residuo_relativo_proprio_adimensional": float(np.sqrt(np.mean(relative * relative))),
            "mae_residuo_relativo_proprio_adimensional": float(np.mean(np.abs(relative))),
            "nota": "Coeficientes dos autores ajustados ao conjunto inteiro; diagnóstico documental, não holdout.",
        })
    return published


def evaluate_all() -> None:
    hashes = check_gate()
    if not (RESULTS / "ajustes_concluidos.json").is_file():
        raise RuntimeError("Avaliação bloqueada: ajustes não concluídos")
    run_manifest = json.loads((RESULTS / "manifesto_antes_dos_ajustes.json").read_text(encoding="utf-8"))
    if run_manifest.get("hashes") != hashes:
        raise RuntimeError("Hashes divergentes do manifesto de ajuste")
    s_original, x, y_np = load_data()
    y = [float(v) for v in y_np]
    point_rows, results = [], {arm: {name: [None] * 9 for name in [*MODELS, "media", "interpolacao"]} for arm in ARMS}
    for arm in ARMS:
        for seed in SEEDS:
            results[arm][f"PySR_{seed}"] = [None] * 9

    for held in range(9):
        folder = RESULTS / f"loo_{held + 1:02d}"
        classic = json.loads((folder / "classicos.json").read_text(encoding="utf-8"))
        if classic.get("manifest_hashes") != hashes:
            raise RuntimeError(f"Hash incompatível em {folder}")
        if len(classic["models"]) != 4:
            raise RuntimeError(f"Modelos clássicos incompletos em {folder}")
        refs = classic["references"]
        for arm in ARMS:
            results[arm]["media"][held] = refs["previsoes_media_h_1"][held]
            results[arm]["interpolacao"][held] = refs["previsoes_interpolacao_extensao_constante_h_1"][held]
            for model in classic["models"]:
                selected = model["selections"][arm]
                if not selected["failed"]:
                    results[arm][model["model"]][held] = selected["predictions_mu_h_1"][held]
        for seed in SEEDS:
            source = json.loads((folder / f"semente_{seed}" / "resultado.json").read_text(encoding="utf-8"))
            if source.get("manifest_hashes") != hashes:
                raise RuntimeError(f"Hash incompatível em {folder}/semente_{seed}")
            for arm in ARMS:
                selected = source.get("selections", {}).get(arm, {"failed": True})
                if not source.get("failed") and not selected["failed"]:
                    results[arm][f"PySR_{seed}"][held] = selected["predictions_mu_h_1"][held]

    summary = {}
    for arm in ARMS:
        summary[arm] = {name: aggregated(y, predictions) for name, predictions in results[arm].items()}
        pysr_metrics = [summary[arm][f"PySR_{seed}"] for seed in SEEDS]
        if all(item["complete"] for item in pysr_metrics):
            summary[arm]["PySR_mediana_sementes"] = {
                "rmse_h_1": float(np.median([item["rmse_h_1"] for item in pysr_metrics])),
                "rmse_min_max_h_1": [min(item["rmse_h_1"] for item in pysr_metrics), max(item["rmse_h_1"] for item in pysr_metrics)],
                "mae_h_1": float(np.median([item["mae_h_1"] for item in pysr_metrics])),
                "mae_min_max_h_1": [min(item["mae_h_1"] for item in pysr_metrics), max(item["mae_h_1"] for item in pysr_metrics)],
                "rmse_internas_7_mediana_h_1": float(np.median([item["internas_7"]["rmse_h_1"] for item in pysr_metrics])),
                "rmse_extremas_2_mediana_h_1": float(np.median([item["extremas_2"]["rmse_h_1"] for item in pysr_metrics])),
                "mae_internas_7_mediana_h_1": float(np.median([item["internas_7"]["mae_h_1"] for item in pysr_metrics])),
                "mae_extremas_2_mediana_h_1": float(np.median([item["extremas_2"]["mae_h_1"] for item in pysr_metrics])),
                "n_complete_seeds": 3,
                "unit": "h^-1",
            }
        else:
            summary[arm]["PySR_mediana_sementes"] = {"rmse_h_1": None, "mae_h_1": None, "n_complete_seeds": sum(item["complete"] for item in pysr_metrics), "reason": "Não excluir sementes incompletas para formar mediana comparável"}
        for held in range(9):
            for name, predictions in results[arm].items():
                pred = predictions[held]
                point_rows.append({"arm": arm, "model": name, "held_index": held + 1, "S_g_L": 100 * float(x[held]), "mu_observado_h_1": y[held], "mu_previsto_h_1": pred, "erro_h_1": (pred - y[held]) if pred is not None else None, "classe": "extrema" if held in (0, 8) else "interna"})
    save(RESULTS / "sintese" / "previsoes_reservadas.json", point_rows)
    save(RESULTS / "sintese" / "curvas_publicadas_diagnostico.json", published_curves(s_original, y_np))
    save(RESULTS / "sintese" / "resumo.json", {"hashes": hashes, "avaliado_utc": stamp(), "n_concentracoes": 9, "n_sementes": 3, "resumo": summary, "nota": "Medianas de sementes calculadas após agregar nove reservas por semente; dois filtros usam as mesmas buscas."})


def status() -> dict:
    try:
        check_gate()
        gate_status = "ok"
    except (RuntimeError, FileNotFoundError, KeyError, json.JSONDecodeError) as exc:
        gate_status = f"bloqueado: {exc}"
    return {
        "gate": gate_status,
        "classicos_json": len(list(RESULTS.glob("loo_*/classicos.json"))) if RESULTS.is_dir() else 0,
        "pysr_json": len(list(RESULTS.glob("loo_*/semente_*/resultado.json"))) if RESULTS.is_dir() else 0,
        "ajustes_concluidos": (RESULTS / "ajustes_concluidos.json").is_file(),
        "avaliacao_concluida": (RESULTS / "sintese" / "resumo.json").is_file(),
        "log_progresso": str(RESULTS / "progresso.log"),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("hashes", "status", "fit", "evaluate"))
    args = parser.parse_args()
    if args.mode == "hashes":
        print(json.dumps(current_hashes(), ensure_ascii=False, indent=2))
    elif args.mode == "status":
        print(json.dumps(status(), ensure_ascii=False, indent=2))
    elif args.mode == "fit":
        fit_all()
    else:
        evaluate_all()


if __name__ == "__main__":
    main()

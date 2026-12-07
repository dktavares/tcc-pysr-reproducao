"""Confira previsões arquivadas e refaça um ajuste clássico sintético."""
from importlib.util import module_from_spec, spec_from_file_location
import json
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
B = ROOT / "Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes"
p = B / "executar_benchmark.py"
spec = spec_from_file_location("benchmark_v006", p)
module = module_from_spec(spec)
spec.loader.exec_module(module)

cases = module.designs()
assert len(cases) == 84
errors = []
for case in cases:
    result = json.loads((B / "resultados" / case["id"] / "resultado.json").read_text(encoding="utf-8"))
    assert result["case"] == case["id"] and not result["failed"]
    truth = module.fn(case["family"], module.GRID, module.PARAMS[case["family"]])
    predicted = np.asarray(result["test_predictions"], dtype=float)
    assert predicted.shape == truth.shape and np.isfinite(predicted).all()
    recomputed = float(np.sqrt(np.mean((predicted-truth)**2)))
    saved = result["test_truth"]["rmse"]
    assert math.isclose(recomputed, saved, rel_tol=1e-10, abs_tol=1e-12), case["id"]
    errors.append(abs(recomputed-saved))

example = next(c for c in cases if c["id"] == "Monod_referencia_42")
parameters, predict, _ = module.classic_fit("Monod", example["x"], example["y"], 42)
metrics = module.eval_record(predict, example["x"], example["y"], "Monod")
assert np.allclose(parameters, module.PARAMS["Monod"], rtol=1e-7, atol=1e-9)
assert metrics["test_truth"]["rmse"] < 1e-8
print(f"84 RMSE arquivados conferidos; maior diferença absoluta: {max(errors):.3g}")
print(f"Ajuste clássico de Monod: {parameters.tolist()}, RMSE na malha: {metrics['test_truth']['rmse']:.3g}")

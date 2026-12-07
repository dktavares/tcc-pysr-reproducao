"""Sementes 45 a 51 em glicerol, o-cresol e Acinetobacter (15/11/2026).

Uso:  python sementes_outros.py glicerol | ocresol | acinetobacter

Regras (PROTOCOLO.md, escrito antes de rodar):
- as funcoes de busca sao as dos programas originais, importadas sem alteracao;
- mesmos dados, mesmas divisoes, mesma triagem e mesma regra de selecao de cada caso;
- antes das sementes novas, uma busca arquivada da semente 42 e repetida como controle;
- nenhuma semente e descartada. Nada e gravado nas pastas de evidencias.
"""
from pathlib import Path
import importlib.util, itertools, json, sys, time, os
os.environ.setdefault("JULIA_PKG_OFFLINE", "true")
os.environ.setdefault("PYTHON_JULIAPKG_OFFLINE", "yes")
os.environ.setdefault("JULIA_NUM_THREADS", "1")
sys.dont_write_bytecode = True
import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[3]
ATU = RAIZ / "Atualizações"
NOVAS = [45, 46, 47, 48, 49, 50, 51]


def limpa(v):
    if isinstance(v, dict):
        return {str(k): limpa(x) for k, x in v.items()}
    if isinstance(v, (list, tuple, np.ndarray)):
        return [limpa(x) for x in v]
    if isinstance(v, np.bool_):
        return bool(v)
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, (float, np.floating)):
        return float(v) if np.isfinite(v) else None
    return v


def salva(p, v):
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(limpa(v), ensure_ascii=False, indent=2), encoding="utf-8")


def carrega(caminho, nome):
    spec = importlib.util.spec_from_file_location(nome, caminho)
    m = importlib.util.module_from_spec(spec)
    sys.modules[nome] = m
    spec.loader.exec_module(m)
    return m


def dif_rel(a, b):
    a, b = np.array(a, float), np.array(b, float)
    return float(np.max(np.abs(a - b) / np.maximum(1.0, np.abs(b))))


# ------------------------------------------------------------------ glicerol
def glicerol():
    base = ATU / "2026-11-15_v008_glicerol" / "Evidencias" / "glicerol_benchmark"
    g = carrega(base / "executar_glicerol.py", "glic")
    from pysr import PySRRegressor
    x = 10.0 * np.array(g.EXPECTED_S_ORIGINAL, float) / 100.0   # mesma conversao de load_data()
    y = np.array(g.EXPECTED_MU, float)
    out = AQUI / "resultados" / "glicerol"

    def roda(held, seed, pasta):
        dest = pasta / "resultado.json"
        if dest.exists():
            return json.loads(dest.read_text(encoding="utf-8"))
        pasta.mkdir(parents=True, exist_ok=True)
        m = np.arange(9) != held
        r = g.pysr_fit(x[m], y[m], x, seed, pasta, PySRRegressor)
        r.update(held=held, seed=seed)
        salva(dest, r)
        return json.loads(dest.read_text(encoding="utf-8"))

    novo = roda(0, 42, out / "_controle" / "loo_01_semente_42")
    arq = json.loads((base / "resultados" / "loo_01" / "semente_42" / "resultado.json").read_text(encoding="utf-8"))
    ctrl = {arm: dict(mesma_equacao=novo["selections"][arm]["equation_normalized_x"] == arq["selections"][arm]["equation_normalized_x"],
                      dif=dif_rel(novo["selections"][arm]["predictions_mu_h_1"], arq["selections"][arm]["predictions_mu_h_1"]))
            for arm in g.ARMS}
    salva(out / "controle.json", ctrl)
    print("CONTROLE glicerol", ctrl, flush=True)
    t0 = time.perf_counter(); n = 0
    for held in range(9):
        for seed in NOVAS:
            roda(held, seed, out / f"loo_{held + 1:02}" / f"semente_{seed}")
            n += 1
            print("FEITO glicerol", n, "/ 63", flush=True)
    salva(out / "concluido.json", dict(buscas=n, segundos=time.perf_counter() - t0))


# ------------------------------------------------------------------ o-cresol
def ocresol():
    base = ATU / "2026-10-21_v006_equacoes" / "Pesquisa_e_testes"
    sys.path.insert(0, str(base))
    o = carrega(base / "executar_ocresol.py", "ocr")
    X, y = o.X, o.y
    out = AQUI / "resultados" / "ocresol"

    def roda(held, seed, pasta):
        dest = pasta / "resultado.json"
        if dest.exists():
            return json.loads(dest.read_text(encoding="utf-8"))
        pasta.mkdir(parents=True, exist_ok=True)
        m = np.arange(6) != held
        try:
            r = {"failed": False, **o.search(X[m], y[m], X, seed, pasta)}
        except Exception as exc:
            r = {"failed": True, "error": repr(exc)}
        r.update(held=held, seed=seed)
        salva(dest, r)
        return json.loads(dest.read_text(encoding="utf-8"))

    novo = roda(0, 42, out / "_controle" / "loo_01_semente_42")
    arq = json.loads((base / "resultados_ocresol" / "loo_01" / "semente_42" / "resultado.json").read_text(encoding="utf-8"))
    ctrl = dict(mesma_equacao=novo["equation_normalized_x"] == arq["equation_normalized_x"],
                dif=dif_rel(novo["predictions_mu_h_1"], arq["predictions_mu_h_1"]))
    salva(out / "controle.json", ctrl)
    print("CONTROLE ocresol", ctrl, flush=True)
    t0 = time.perf_counter(); n = 0
    for held in range(6):
        for seed in NOVAS:
            roda(held, seed, out / f"loo_{held + 1:02}" / f"semente_{seed}")
            n += 1
            print("FEITO ocresol", n, "/ 42", flush=True)
    salva(out / "concluido.json", dict(buscas=n, segundos=time.perf_counter() - t0))


# ------------------------------------------------------------------ Acinetobacter
def acinetobacter():
    base = ATU / "2026-10-20_v004" / "reproducao" / "fechamento_tcc2_2026-10-20"
    mod = carrega(base / "codigo_base" / "validar_modelos_congelado.py", "benchmark_frozen")
    out = AQUI / "resultados" / "acinetobacter"
    out.mkdir(parents=True, exist_ok=True)
    mod.PASTA_RESULTADOS = out          # a rotina grava as execucoes do PySR aqui, nao na pasta original
    S = np.array([100, 200, 300, 400, 500, 600, 700, 800, 1000], float)
    y = np.array([.12, .15, .15, .12, .11, .10, .08, .08, .07])
    pares = list(itertools.combinations(range(9), 2))

    def roda(indice, seed, sufixo=""):
        dest = out / f"particao_{indice:02}" / f"pysr_semente_{seed}{sufixo}.json"
        if dest.exists():
            return json.loads(dest.read_text(encoding="utf-8"))
        test = np.zeros(9, bool); test[list(pares[indice - 1])] = True
        train = ~test
        tick = time.perf_counter()
        try:
            # mesmo bloco de selecao do executar_avaliacao_controlada.py original
            equation, predictor, pareto, _ = mod.executar_pysr(f"acinetobacter_particao_{indice:02}_seed_{seed}{sufixo}",
                                                               S[train], y[train], 80, "guiado", seed=seed)
            admissible = pareto.loc[pareto.fisicamente_admissivel]
            eligible = admissible.loc[admissible.loss <= 1.5 * float(admissible.loss.min())]
            selected = pareto.loc[eligible.score.astype(float).idxmax()]
            pred = np.asarray(predictor(S), float)
            r = dict(failed=False, equation=equation, complexity_g=int(selected.complexity), predictions=pred,
                     evaluation=mod.metricas(y[test], pred[test]), reserved_S=S[test])
        except Exception as exc:
            r = dict(failed=True, error=repr(exc))
        r.update(particao=indice, seed=seed, duration_seconds=time.perf_counter() - tick)
        salva(dest, r)
        return json.loads(dest.read_text(encoding="utf-8"))

    novo = roda(1, 42, "_controle")
    arq = json.loads((base / "resultados" / "acinetobacter_particao_01" / "pysr_semente_42.json").read_text(encoding="utf-8"))
    ctrl = dict(mesma_equacao=novo.get("equation") == arq["equation"], dif=dif_rel(novo["predictions"], arq["predictions"]))
    salva(out / "controle.json", ctrl)
    print("CONTROLE acinetobacter", ctrl, flush=True)
    t0 = time.perf_counter(); n = 0
    for indice in range(1, 37):
        for seed in NOVAS:
            roda(indice, seed)
            n += 1
            print("FEITO acinetobacter", n, "/ 252", flush=True)
    salva(out / "concluido.json", dict(buscas=n, segundos=time.perf_counter() - t0))


if __name__ == "__main__":
    {"glicerol": glicerol, "ocresol": ocresol, "acinetobacter": acinetobacter}[sys.argv[1]]()

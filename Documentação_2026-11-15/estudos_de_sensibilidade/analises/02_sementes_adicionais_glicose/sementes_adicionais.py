"""Análise de sementes adicionais no conjunto de glicose (15/11/2026).

Pergunta: a vantagem do PySR em EM42 dd e a desvantagem em EM42 se mantem
quando a busca e repetida com mais sementes, no MESMO protocolo?

Regras fixadas antes de rodar (ver PROTOCOLO.md nesta pasta):
- mesmas funcoes do script original (importadas, nao copiadas): pysr_fit e metric;
- mesmos dados (dados_conferidos.json), mesmas seis retiradas por linhagem;
- sementes novas 45 a 51 (sete), escolhidas por serem as seguintes a 42-44;
- nenhuma semente e descartada ou substituida; todas entram no resumo;
- primeiro passo: repetir duas buscas arquivadas (semente 42) e comparar com o
  arquivo, para saber se a execucao e reprodutivel neste computador.

Nada e gravado na pasta de evidencias da v008. Saidas em ./resultados.
"""
from pathlib import Path
import importlib.util, json, sys, time
import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[3]
BASE = (RAIZ / "Atualizações" / "2026-11-15_v008_glicerol" / "Evidencias" / "base_v007"
        / "comparacao" / "novo_teste")
OUT = AQUI / "resultados"
NOVAS = [45, 46, 47, 48, 49, 50, 51]
STRAINS = ["EM42", "EM42_deltaDelta"]

spec = importlib.util.spec_from_file_location("orig", BASE / "executar_novo_teste.py")
orig = importlib.util.module_from_spec(spec)
spec.loader.exec_module(orig)


def carrega(strain):
    dados = json.loads((BASE / "dados_conferidos.json").read_text(encoding="utf-8"))
    pts = [p for p in dados["points"] if p["strain"] == strain]
    x = np.array([p["S0_g_L"] for p in pts])
    y = np.array([p["mu_mean_h_1"] for p in pts])
    return x, y


def roda(strain, held, seed, pasta, PySRRegressor):
    x, y = carrega(strain)
    train = np.arange(6) != held
    pasta.mkdir(parents=True, exist_ok=True)
    dest = pasta / "resultado.json"
    if dest.exists():
        return json.loads(dest.read_text(encoding="utf-8"))
    tick = time.perf_counter()
    r = orig.pysr_fit(x[train], y[train], x, seed, pasta, PySRRegressor)
    if not r["failed"]:
        p = np.array(r["predictions_mu_h_1"])
        r["evaluation"] = orig.metric(y[~train], p[~train])
    r.update(strain=strain, held_index=held, held_S0_g_L=float(x[held]), seed=seed,
             duration_seconds=time.perf_counter() - tick)
    orig.save(dest, r)
    return json.loads(dest.read_text(encoding="utf-8"))


def main():
    from pysr import PySRRegressor
    OUT.mkdir(exist_ok=True)

    # 1) controle de reprodutibilidade: duas buscas arquivadas, semente 42
    controle = []
    for strain, held in [("EM42_deltaDelta", 0), ("EM42", 5)]:
        novo = roda(strain, held, 42, OUT / "_controle_semente_42" / strain / f"loo_{held + 1:02}", PySRRegressor)
        arq = json.loads((BASE / "resultados" / strain / f"loo_{held + 1:02}" / "semente_42" /
                          "resultado.json").read_text(encoding="utf-8"))
        igual_eq = novo.get("equation_normalized_x") == arq.get("equation_normalized_x")
        dif = float(np.max(np.abs(np.array(novo["predictions_mu_h_1"], float) -
                                  np.array(arq["predictions_mu_h_1"], float)) /
                           np.maximum(1.0, np.abs(np.array(arq["predictions_mu_h_1"], float)))))
        controle.append(dict(linhagem=strain, retirada=held + 1, mesma_equacao=igual_eq,
                             maior_dif_relativa_previsao=dif,
                             equacao_arquivo=arq.get("equation_normalized_x"),
                             equacao_nova=novo.get("equation_normalized_x")))
        print("CONTROLE", strain, held + 1, igual_eq, dif, flush=True)
    orig.save(OUT / "controle_reprodutibilidade.json", controle)

    # 2) sementes novas
    total = 0
    t0 = time.perf_counter()
    for strain in STRAINS:
        for held in range(6):
            for seed in NOVAS:
                r = roda(strain, held, seed, OUT / strain / f"loo_{held + 1:02}" / f"semente_{seed}", PySRRegressor)
                total += 1
                print("FEITO", total, "/ 84", strain, held + 1, seed, r.get("failed"), flush=True)
    orig.save(OUT / "execucao_concluida.json",
              dict(buscas=total, esperado=84, segundos=time.perf_counter() - t0, sementes=NOVAS))


if __name__ == "__main__":
    main()

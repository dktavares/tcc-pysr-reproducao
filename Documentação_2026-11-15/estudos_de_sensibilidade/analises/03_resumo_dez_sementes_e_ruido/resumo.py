"""Resumo das análises adicionais de glicose (15/11/2026).

Junta, sem nova busca:
  (a) as tres sementes arquivadas (42-44) e as sete novas (45-51) -> dez sementes;
  (b) as duas regras de triagem: original (1,05 x max do treino) e faixa (0-10,5 g/L);
  (c) o teste da diferenca de erro contra o ruido das replicas.

Sobre (c): as equacoes ficam fixas (foram treinadas nas medias). O que se
reamostra sao as quatro replicas de cada concentracao RESERVADA, com reposicao,
para ver quanto o RMSE e a diferenca entre procedimentos mudam so por causa da
incerteza do valor de referencia. Isso nao propaga o ruido do treinamento:
seria preciso repetir todas as buscas para cada reamostragem. E uma analise
condicional ao treino, e esta dita assim no texto.
"""
from pathlib import Path
import importlib.util, json, csv, math
import numpy as np

AQUI = Path(__file__).resolve().parent
ANALISES = AQUI.parent
spec = importlib.util.spec_from_file_location("ret", ANALISES / "01_triagem_faixa_glicose" / "retriagem_glicose.py")
ret = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ret)

BASE = ret.BASE
NOVAS_DIR = ANALISES / "02_sementes_adicionais_glicose" / "resultados"
ARQ = [42, 43, 44]
NOVAS = [45, 46, 47, 48, 49, 50, 51]
TODAS = ARQ + NOVAS
XALL = ret.XALL
STRAINS = ret.STRAINS
NOMES = {"EM42": "EM42", "EM42_deltaDelta": "EM42 ΔΔ"}
B = 20000
RNG_SEED = 20261115


def pasta_semente(strain, held, seed):
    raiz = BASE / "resultados" if seed in ARQ else NOVAS_DIR
    return raiz / strain / f"loo_{held + 1:02}" / f"semente_{seed}"


def rmse(e, axis=None):
    return np.sqrt(np.mean(np.asarray(e, float) ** 2, axis=axis))


def main():
    dados = json.loads((BASE / "dados_conferidos.json").read_text(encoding="utf-8"))
    rng = np.random.default_rng(RNG_SEED)
    out = {"B": B, "rng_seed": RNG_SEED, "linhagens": {}}
    md = ["# Glicose: dez sementes, duas triagens e teste contra o ruído das réplicas", "",
          "Gerado por resumo.py. As sementes 42 a 44 são as arquivadas na v008; 45 a 51 são as novas "
          "(mesmo protocolo, ver pasta 02). RMSE das seis previsões reservadas, em h⁻¹.", ""]

    for strain in STRAINS:
        pts = [p for p in dados["points"] if p["strain"] == strain]
        y = np.array([p["mu_mean_h_1"] for p in pts])
        reps = np.array([p["mu_replicates_h_1"] for p in pts], float)  # 6 x 4
        sd = reps.std(axis=1, ddof=1)
        assert np.allclose(reps.mean(axis=1), y)

        # previsoes reservadas por metodo: pred[metodo] = vetor de 6
        pred = {"original": {}, "faixa": {}}
        compl = {"original": {}, "faixa": {}}
        neg = {"original": {}, "faixa": {}}
        for held in range(6):
            train = np.arange(6) != held
            xt, yt = XALL[train], y[train]
            fins = {"original": 1.05 * float(xt.max()), "faixa": ret.FAIXA_FIM}
            cl = json.loads((BASE / "resultados" / strain / f"loo_{held + 1:02}" / "classicos.json")
                            .read_text(encoding="utf-8"))
            for regra, fim in fins.items():
                pred[regra].setdefault("Média", np.zeros(6))[held] = yt.mean()
                pred[regra].setdefault("Interpolação", np.zeros(6))[held] = np.interp(XALL[held], xt, yt)
                for m in cl["models"]:
                    best = ret.seleciona_classico(m, yt, fim)
                    pred[regra].setdefault(m["model"], np.zeros(6))[held] = float(
                        ret.fn(m["model"], XALL[held], np.asarray(best["parameters"], float)))
                for seed in TODAS:
                    ps = pasta_semente(strain, held, seed)
                    with open(ps / "candidatas.csv", encoding="utf-8-sig", newline="") as fh:
                        rows = list(csv.DictReader(fh))
                    cands = [dict(complexity=int(r["complexity"]), loss=float(r["loss"]), score=float(r["score"]),
                                  sel_arq=r["selected"] == "True", pred=ret.make_pred(r["sympy_format"]))
                             for r in rows]
                    idx, _ = ret.seleciona_pysr(cands, yt, fim)
                    if regra == "original":
                        assert cands[idx]["sel_arq"], (strain, held, seed)
                    nome = f"PySR {seed}"
                    p = float(cands[idx]["pred"](np.array([XALL[held]]))[0])
                    pred[regra].setdefault(nome, np.zeros(6))[held] = p
                    compl[regra].setdefault(nome, []).append(cands[idx]["complexity"])
                    neg[regra][nome] = neg[regra].get(nome, 0) + int(p < 0)

        classicos = ["Monod", "Haldane", "Aiba", "Luong", "Interpolação", "Média"]
        res = {}
        for regra in pred:
            r = {m: float(rmse(pred[regra][m] - y)) for m in pred[regra]}
            nao_finitas = [m for m in r if not math.isfinite(r[m])]
            r = {m: (v if math.isfinite(v) else float("inf")) for m, v in r.items()}  # nao finita conta como pior caso
            ps10 = np.array([r[f"PySR {s}"] for s in TODAS])
            ps3 = np.array([r[f"PySR {s}"] for s in ARQ])
            melhor_cl = min(["Monod", "Haldane", "Aiba", "Luong"], key=lambda m: r[m])
            res[regra] = dict(
                rmse=r, melhor_classico=melhor_cl,
                pysr_mediana_3=float(np.median(ps3)), pysr_mediana_10=float(np.median(ps10)),
                pysr_min_10=float(ps10.min()), pysr_max_10=float(ps10.max()),
                pysr_q1_10=float(np.percentile(ps10, 25)), pysr_q3_10=float(np.percentile(ps10, 75)),
                sementes_abaixo={m: int(np.sum(ps10 < r[m])) for m in classicos},
                previsoes_negativas={k: v for k, v in neg[regra].items() if v},
                nao_finitas=nao_finitas,
                complexidade_mediana=float(np.median([c for s in TODAS for c in compl[regra][f"PySR {s}"]])))

        # (c) ruido das replicas: reamostra as 4 replicas de cada concentracao reservada
        idx = rng.integers(0, 4, size=(B, 6, 4))
        yb = np.take_along_axis(np.broadcast_to(reps, (B, 6, 4)), idx, axis=2).mean(axis=2)  # B x 6
        piso = float(np.sqrt(np.mean(sd ** 2 / 4)))
        ruido = {}
        for regra in pred:
            rb = {m: np.nan_to_num(rmse(pred[regra][m][None, :] - yb, axis=1), nan=np.inf) for m in pred[regra]}
            med10 = np.median(np.stack([rb[f"PySR {s}"] for s in TODAS]), axis=0)
            med3 = np.median(np.stack([rb[f"PySR {s}"] for s in ARQ]), axis=0)
            comp = {}
            for m in classicos:
                d10 = med10 - rb[m]
                d3 = med3 - rb[m]
                comp[m] = dict(
                    dif_mediana10=float(np.median(d10)), ic95_10=[float(np.percentile(d10, 2.5)),
                                                                  float(np.percentile(d10, 97.5))],
                    prob_pysr_menor_10=float(np.mean(d10 < 0)),
                    dif_mediana3=float(np.median(d3)), ic95_3=[float(np.percentile(d3, 2.5)),
                                                               float(np.percentile(d3, 97.5))],
                    prob_pysr_menor_3=float(np.mean(d3 < 0)))
            ic = {m: [float(np.percentile(rb[m], 2.5)), float(np.percentile(rb[m], 97.5))] for m in classicos}
            ic["PySR mediana 10"] = [float(np.percentile(med10, 2.5)), float(np.percentile(med10, 97.5))]
            ruido[regra] = dict(comparacoes=comp, ic95_rmse=ic)
        for rg in res:
            res[rg]["rmse"] = {m: (v if math.isfinite(v) else None) for m, v in res[rg]["rmse"].items()}
        out["linhagens"][strain] = dict(resultado=res, piso_ruido_rmse=piso, dp_replicas=sd.tolist(), ruido=ruido,
                                        previsoes={rg: {m: v.tolist() for m, v in pred[rg].items()} for rg in pred})

        f = lambda v: ("não finita" if (v is None or not math.isfinite(v)) else
                       f"{v:.5f}".replace(".", ",") if abs(v) < 1e3 else f"{v:.2e}".replace(".", ","))
        md += [f"## {NOMES[strain]}", "",
               "| Procedimento | RMSE, triagem original | RMSE, triagem de faixa |", "|---|---:|---:|"]
        for m in classicos:
            md.append(f"| {m} | {f(res['original']['rmse'][m])} | {f(res['faixa']['rmse'][m])} |")
        for s in TODAS:
            tag = " (arquivada)" if s in ARQ else " (nova)"
            md.append(f"| PySR semente {s}{tag} | {f(res['original']['rmse'][f'PySR {s}'])} | "
                      f"{f(res['faixa']['rmse'][f'PySR {s}'])} |")
        for regra, rot in [("original", "triagem original"), ("faixa", "triagem de faixa")]:
            rr = res[regra]
            md += ["", f"**{rot.capitalize()}.** Mediana PySR das 3 sementes arquivadas: {f(rr['pysr_mediana_3'])}. "
                   f"Mediana das 10: {f(rr['pysr_mediana_10'])} (faixa {f(rr['pysr_min_10'])} a {f(rr['pysr_max_10'])}; "
                   f"quartis {f(rr['pysr_q1_10'])} e {f(rr['pysr_q3_10'])}). "
                   f"Melhor clássico: {rr['melhor_classico']} ({f(rr['rmse'][rr['melhor_classico']])}). "
                   f"Sementes PySR com RMSE menor, em 10: " +
                   ", ".join(f"{m} {rr['sementes_abaixo'][m]}" for m in classicos) + ". "
                   f"Previsões reservadas negativas: {sum(rr['previsoes_negativas'].values())}; "
                   f"sementes com previsão não finita: {len(rr['nao_finitas'])}."]
        md += ["", f"**Ruído das réplicas.** Piso de ruído do RMSE (raiz da média de DP²/4 nas seis concentrações): "
               f"{f(piso)} h⁻¹. Reamostragem das réplicas reservadas, {B} vezes, equações fixas.", "",
               "| Comparador | Regra | RMSE PySR (mediana de 10) − RMSE comparador | IC 95% | Fração com PySR menor |",
               "|---|---|---:|---:|---:|"]
        for regra, rot in [("original", "original"), ("faixa", "faixa")]:
            for m in classicos:
                c = ruido[regra]["comparacoes"][m]
                md.append(f"| {m} | {rot} | {f(c['dif_mediana10'])} | {f(c['ic95_10'][0])} a {f(c['ic95_10'][1])} | "
                          f"{c['prob_pysr_menor_10']:.3f}".replace(".", ",") + " |")
        md.append("")

    (AQUI / "resumo_dez_sementes.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    (AQUI / "RESUMO_DEZ_SEMENTES.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()

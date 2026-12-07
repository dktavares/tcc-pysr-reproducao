"""Resumo das dez sementes em glicerol, o-cresol e Acinetobacter (15/11/2026).

Junta as sementes arquivadas (42-44) com as novas (45-51) e compara com os valores
classicos e de referencia ja registrados. Nao refaz nenhum ajuste classico.
Controle: o resumo com as tres sementes originais precisa reproduzir os numeros da v008.
"""
from pathlib import Path
import itertools, json, math
import numpy as np

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[3]
ATU = RAIZ / "Atualizações"
ARQ, NOVAS = [42, 43, 44], [45, 46, 47, 48, 49, 50, 51]
TODAS = ARQ + NOVAS
J = lambda p: json.loads(Path(p).read_text(encoding="utf-8"))


def rmse(e):
    e = np.asarray(e, float)
    return float(np.sqrt(np.mean(e ** 2))) if np.isfinite(e).all() else float("inf")


def resumo_loo(pred, y, comparadores):
    """pred[semente] = vetor de previsoes reservadas (uma por retirada)."""
    r = {s: rmse(np.array(pred[s], float) - y) for s in TODAS}
    v10 = np.array([r[s] for s in TODAS]); v3 = np.array([r[s] for s in ARQ])
    neg = {s: int(np.sum(np.array(pred[s], float) < 0)) for s in TODAS}
    return dict(rmse_por_semente={str(s): (v if math.isfinite(v) else None) for s, v in r.items()},
                mediana_3=float(np.median(v3)), mediana_10=float(np.median(v10)),
                min_10=float(v10.min()), max_10=float(v10.max()) if np.isfinite(v10).all() else None,
                comparadores=comparadores,
                sementes_abaixo={k: int(np.sum(v10 < c)) for k, c in comparadores.items()},
                previsoes_negativas=int(sum(neg.values())), nao_finitas=int(np.sum(~np.isfinite(v10))))


def glicerol():
    base = ATU / "2026-11-15_v008_glicerol" / "Evidencias" / "glicerol_benchmark" / "resultados"
    novo = AQUI / "resultados" / "glicerol"
    y = np.array([0.025, 0.035, 0.038, 0.050, 0.057, 0.045, 0.041, 0.030, 0.029])
    sint = J(base / "sintese" / "resumo.json")["resumo"]
    out = {}
    for arm in ["principal_0_315_g_L", "ablacao_local"]:
        pred = {}
        for s in TODAS:
            raiz = base if s in ARQ else novo
            pred[s] = []
            for h in range(9):
                sel = J(raiz / f"loo_{h + 1:02}" / f"semente_{s}" / "resultado.json")["selections"][arm]
                p = sel["predictions_mu_h_1"][h] if not sel.get("failed") else None
                pred[s].append(float("nan") if p is None else p)
        comp = {k: sint[arm][n]["rmse_h_1"] for k, n in [("Monod", "Monod"), ("Haldane", "Haldane"), ("Aiba", "Aiba"),
                                                         ("Luong", "Luong"), ("Interpolação", "interpolacao"), ("Média", "media")]}
        out[arm] = resumo_loo(pred, y, comp)
        assert abs(out[arm]["mediana_3"] - sint[arm]["PySR_mediana_sementes"]["rmse_h_1"]) < 1e-12
    return out


def ocresol():
    base = ATU / "2026-10-21_v006_equacoes" / "Pesquisa_e_testes"
    novo = AQUI / "resultados" / "ocresol"
    src = J(base / "fontes" / "ocresol_kaymaz2012.json")
    S = np.array([p["S0_mg_L"] for p in src["points"]]); y = np.array([p["mu_h_1"] for p in src["points"]])
    pred = {}
    for s in TODAS:
        pred[s] = []
        for h in range(6):
            raiz = (base / "resultados_ocresol") if s in ARQ else novo
            r = J(raiz / f"loo_{h + 1:02}" / f"semente_{s}" / "resultado.json")
            p = None if r.get("failed") else r["predictions_mu_h_1"][h]
            pred[s].append(float("nan") if p is None else p)
    cl = {}
    for h in range(6):
        for m in J(base / "resultados_ocresol" / f"loo_{h + 1:02}" / "classicos.json")["models"]:
            cl.setdefault(m["model"], []).append(m["predictions_mu_h_1"][h])
    comp = {k: rmse(np.array(v) - y) for k, v in cl.items()}
    tr = lambda h: np.arange(6) != h
    comp["Interpolação"] = rmse([np.interp(S[h], S[tr(h)], y[tr(h)]) - y[h] for h in range(6)])
    comp["Média"] = rmse([y[tr(h)].mean() - y[h] for h in range(6)])
    out = resumo_loo(pred, y, comp)
    assert abs(out["mediana_3"] - 0.04033) < 6e-6 and abs(comp["Haldane"] - 0.02120) < 6e-6, (out["mediana_3"], comp)
    return out


def acinetobacter():
    base = ATU / "2026-10-20_v004" / "reproducao" / "fechamento_tcc2_2026-10-20" / "resultados"
    novo = AQUI / "resultados" / "acinetobacter"
    S = np.array([100, 200, 300, 400, 500, 600, 700, 800, 1000], float)
    y = np.array([.12, .15, .15, .12, .11, .10, .08, .08, .07])
    med3, med10, cl, falhas, por_semente = [], [], {}, 0, {s: [] for s in TODAS}
    for i, par in enumerate(itertools.combinations(range(9), 2), 1):
        test = np.zeros(9, bool); test[list(par)] = True
        rs = {}
        for s in TODAS:
            r = J(base / f"acinetobacter_particao_{i:02}" / f"pysr_semente_{s}.json") if s in ARQ else \
                J(novo / f"particao_{i:02}" / f"pysr_semente_{s}.json")
            if r.get("failed"):
                falhas += 1; rs[s] = float("inf")
            else:
                rs[s] = rmse(np.array(r["predictions"], float)[test] - y[test])
            por_semente[s].append(rs[s])
        med3.append(float(np.median([rs[s] for s in ARQ]))); med10.append(float(np.median([rs[s] for s in TODAS])))
        for m in J(base / f"acinetobacter_particao_{i:02}" / "classicos.json")["models"]:
            cl.setdefault(m["model"], []).append(m["evaluation"]["rmse"])
        tr = ~test
        cl.setdefault("Interpolação", []).append(rmse(np.interp(S[test], S[tr], y[tr]) - y[test]))
        cl.setdefault("Média", []).append(rmse(y[tr].mean() - y[test]))
    med3, med10 = np.array(med3), np.array(med10)
    comp = {k: float(np.median(v)) for k, v in cl.items()}
    tol = 1e-7
    out = dict(mediana_das_divisoes_3=float(np.median(med3)), mediana_das_divisoes_10=float(np.median(med10)),
               comparadores_mediana=comp, falhas=falhas,
               haldane_menor_3=int(np.sum(np.array(cl["Haldane"]) < med3 - tol)), pysr_menor_3=int(np.sum(med3 < np.array(cl["Haldane"]) - tol)),
               haldane_menor_10=int(np.sum(np.array(cl["Haldane"]) < med10 - tol)), pysr_menor_10=int(np.sum(med10 < np.array(cl["Haldane"]) - tol)),
               interp_menor_10=int(np.sum(np.array(cl["Interpolação"]) < med10 - tol)),
               mediana_por_semente={str(s): float(np.median(por_semente[s])) for s in TODAS})
    assert abs(out["mediana_das_divisoes_3"] - 0.01489) < 6e-6 and out["haldane_menor_3"] == 34 and out["pysr_menor_3"] == 2, out
    assert abs(comp["Haldane"] - 0.00653) < 6e-6 and abs(comp["Interpolação"] - 0.01074) < 6e-6, comp
    return out


def main():
    out = dict(glicerol=glicerol(), ocresol=ocresol(), acinetobacter=acinetobacter())
    for caso in ["glicerol", "ocresol", "acinetobacter"]:
        out[caso + "_controle"] = J(AQUI / "resultados" / caso / "controle.json")
        out[caso + "_execucao"] = J(AQUI / "resultados" / caso / "concluido.json")
    (AQUI / "resumo_outros.json").write_text(json.dumps(out, ensure_ascii=False, indent=2), encoding="utf-8")
    f = lambda v: "não finita" if v is None or not math.isfinite(v) else f"{v:.5f}".replace(".", ",")
    md = ["# Glicerol, o-cresol e Acinetobacter com dez sementes", "",
          "Gerado por resumo_outros.py. Sementes 42 a 44 arquivadas; 45 a 51 novas. Erros em h⁻¹.",
          "O resumo com as três sementes originais reproduz os números da v008 (conferido no script).", ""]
    for nome, r in [("Glicerol, triagem principal (0 a 315 g/L)", out["glicerol"]["principal_0_315_g_L"]),
                    ("Glicerol, triagem local", out["glicerol"]["ablacao_local"]), ("o-Cresol", out["ocresol"])]:
        md += [f"## {nome}", "", "| Semente | RMSE reservado |", "|---|---:|"]
        md += [f"| {s} | {f(r['rmse_por_semente'][str(s)])} |" for s in TODAS]
        md += ["", f"Mediana de 3: {f(r['mediana_3'])}. Mediana de 10: {f(r['mediana_10'])} (de {f(r['min_10'])} a {f(r['max_10'])}).",
               "Comparadores: " + "; ".join(f"{k} {f(v)}" for k, v in r["comparadores"].items()) + ".",
               "Sementes PySR com RMSE menor, em 10: " + "; ".join(f"{k} {v}" for k, v in r["sementes_abaixo"].items()) + ".",
               f"Previsões reservadas negativas: {r['previsoes_negativas']}. Sementes com previsão não finita: {r['nao_finitas']}.", ""]
    a = out["acinetobacter"]
    md += ["## Acinetobacter (36 divisões)", "",
           f"Mediana, entre as divisões, da mediana dos RMSE das sementes: {f(a['mediana_das_divisoes_3'])} com 3 sementes e "
           f"{f(a['mediana_das_divisoes_10'])} com 10.",
           "Comparadores (mediana das divisões): " + "; ".join(f"{k} {f(v)}" for k, v in a["comparadores_mediana"].items()) + ".",
           f"Divisões em que Haldane tem erro menor que a mediana PySR: {a['haldane_menor_3']} de 36 com 3 sementes, "
           f"{a['haldane_menor_10']} de 36 com 10. PySR menor: {a['pysr_menor_3']} e {a['pysr_menor_10']}.",
           f"Divisões em que a interpolação tem erro menor que a mediana PySR de 10 sementes: {a['interp_menor_10']} de 36.",
           f"Buscas com falha: {a['falhas']}.",
           "Mediana do RMSE por semente (36 divisões): " + "; ".join(f"{s}: {f(v)}" for s, v in a["mediana_por_semente"].items()) + ".", ""]
    (AQUI / "RESUMO_OUTROS_CASOS.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()

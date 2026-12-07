"""Triagem da glicose na faixa de aplicação (15/11/2026).

O que faz
---------
Rele as candidatas PySR e as tentativas classicas JA SALVAS do teste de glicose
(v007/v008) e refaz SOMENTE a triagem e a selecao, trocando o fim da malha:

  malha original : 0 ate 1,05 x max(S do treino)            (protocolo da glicose)
  malha de faixa : 0 ate 1,05 x 10 g/L = 10,5 g/L, fixa     (mesma ideia do glicerol)

Nao ha nova busca PySR nem novo ajuste classico. Nenhum valor reservado de mu
entra na selecao: a malha de faixa usa apenas as concentracoes conhecidas.

Controle interno: com a malha original, o script precisa reproduzir exatamente
as selecoes e as previsoes arquivadas. Se nao reproduzir, para com erro.

Somente leitura na pasta de evidencias; todas as saidas ficam ao lado deste script.
"""
from pathlib import Path
import json, csv, math
import numpy as np
import sympy as sp

AQUI = Path(__file__).resolve().parent
RAIZ = AQUI.parents[3]
BASE = (RAIZ / "Atualizações" / "2026-11-15_v008_glicerol" / "Evidencias" / "base_v007"
        / "comparacao" / "novo_teste")
RES = BASE / "resultados"
SEEDS = [42, 43, 44]
STRAINS = ["EM42", "EM42_deltaDelta"]
XALL = np.array([0.1, 0.25, 0.5, 1.0, 2.0, 10.0])
FAIXA_FIM = 1.05 * float(XALL.max())  # 10,5 g/L
X0 = sp.Symbol("x0")


def fn(name, x, p):
    x = np.asarray(x, float)
    a, k = p[:2]
    with np.errstate(all="ignore"):
        if name == "Monod":
            return a * x / (k + x)
        if name == "Haldane":
            return a * x / (k + x + x * x / p[2])
        if name == "Aiba":
            return a * x / (k + x) * np.exp(-x / p[2])
        if name == "Luong":
            return a * x / (k + x) * np.maximum(1 - x / p[2], 0) ** p[3]
    raise ValueError(name)


def diagnostico(pred, ytrain, fim):
    z = np.linspace(0, fim, 2001)
    with np.errstate(all="ignore"):
        v = np.asarray(pred(z), float).reshape(-1)
    if len(v) == 1:
        v = np.full_like(z, float(v[0]))
    finite = v.shape == z.shape and bool(np.isfinite(v).all())
    cap = max(2 * max(ytrain), max(ytrain) + 0.05)
    return dict(
        finite=finite,
        nonnegative=finite and float(v.min()) >= -1e-8,
        amplitude_ok=finite and float(v.max()) <= cap,
        minimum=float(v.min()) if finite else None,
        maximum=float(v.max()) if finite else None,
    )


def ok(d):
    return all(d[k] for k in ["finite", "nonnegative", "amplitude_ok"])


def make_pred(sympy_text):
    # A coluna sympy_format e avaliada literalmente, SEM passar pelo sympify.
    # O sympify simplifica x0/x0**0.2 para x0**0.8 e x0/x0 para 1, o que apaga
    # indeterminacoes em x = 0 que o registro original tratou como falha de finitude.
    # Avaliar o texto como esta reproduz as 36 selecoes e todas as marcacoes arquivadas.
    codigo = compile(sympy_text, "<candidata>", "eval")
    assert set(codigo.co_names) <= {"x0", "exp"}, codigo.co_names

    def f(z):
        return eval(codigo, {"__builtins__": {}}, {"x0": z, "exp": np.exp})

    def pred(z):
        z = np.asarray(z, float).reshape(-1)
        with np.errstate(all="ignore"):
            g = np.asarray(f(z), dtype=float).reshape(-1)
            if len(g) == 1:
                g = np.full_like(z, float(g[0]))
            return z * g

    return pred


def seleciona_pysr(cands, ytrain, fim):
    """cands: lista de dicts do candidatas.csv. Devolve (indice, flags)."""
    flags = []
    for c in cands:
        try:
            flags.append(ok(diagnostico(c["pred"], ytrain, fim)))
        except Exception:
            flags.append(False)
    good = [i for i, f in enumerate(flags) if f]
    if not good:
        return None, flags
    lmin = min(cands[i]["loss"] for i in good)
    elig = [i for i in good if cands[i]["loss"] <= 1.5 * lmin]
    best = max(elig, key=lambda i: cands[i]["score"])
    return best, flags


def seleciona_classico(model, ytrain, fim):
    name = model["model"]
    valid = []
    for a in model["attempts"]:
        if a.get("failed"):
            continue
        p = np.asarray(a["parameters"], float)
        d = diagnostico(lambda z, p=p: fn(name, z, p), ytrain, fim)
        if a["sse"] is not None and math.isfinite(a["sse"]) and ok(d):
            valid.append(a)
    if not valid:
        return None
    return min(valid, key=lambda a: a["sse"])


def rmse(e):
    e = np.asarray(e, float)
    return float(np.sqrt(np.mean(e ** 2)))


def mae(e):
    return float(np.mean(np.abs(np.asarray(e, float))))


def main():
    dados = json.loads((BASE / "dados_conferidos.json").read_text(encoding="utf-8"))
    saida = {"faixa_fim_g_L": FAIXA_FIM, "linhagens": {}}
    linhas_csv = []
    controle = dict(selecoes_conferidas=0, selecoes_divergentes=0, max_dif_previsao=0.0,
                    flags_divergentes=0, classicos_conferidos=0, classicos_divergentes=0)

    for strain in STRAINS:
        pts = [p for p in dados["points"] if p["strain"] == strain]
        y = np.array([p["mu_mean_h_1"] for p in pts])
        assert np.array_equal(np.array([p["S0_g_L"] for p in pts]), XALL)
        # erros[regra][metodo] = lista de 6 residuos (previsto - observado), na ordem das retiradas
        erros = {r: {} for r in ["original", "faixa"]}
        mudancas = []
        for held in range(6):
            train = np.arange(6) != held
            xt, yt = XALL[train], y[train]
            pasta = RES / strain / f"loo_{held + 1:02}"
            cl = json.loads((pasta / "classicos.json").read_text(encoding="utf-8"))
            fins = {"original": 1.05 * float(xt.max()), "faixa": FAIXA_FIM}

            # referencias simples (nao dependem de triagem)
            for regra in fins:
                erros[regra].setdefault("Média", []).append(float(yt.mean()) - y[held])
                erros[regra].setdefault("Interpolação", []).append(
                    float(np.interp(XALL[held], xt, yt)) - y[held])

            # classicos
            for m in cl["models"]:
                nome = m["model"]
                for regra, fim in fins.items():
                    best = seleciona_classico(m, yt, fim)
                    if best is None:
                        erros[regra].setdefault(nome, []).append(float("nan"))
                        if regra == "faixa":
                            mudancas.append(dict(tipo="classico", modelo=nome, retirada=float(XALL[held]),
                                                 de=m.get("selected_initialization"), para=None))
                        continue
                    pred = float(fn(nome, XALL[held], np.asarray(best["parameters"], float)))
                    erros[regra].setdefault(nome, []).append(pred - y[held])
                    if regra == "original":
                        controle["classicos_conferidos"] += 1
                        arq = m["predictions_mu_h_1"][held]
                        if best["initialization"] != m["selected_initialization"] or abs(pred - arq) > 1e-9:
                            controle["classicos_divergentes"] += 1
                    elif best["initialization"] != m["selected_initialization"]:
                        mudancas.append(dict(tipo="classico", modelo=nome, retirada=float(XALL[held]),
                                             de=m["selected_initialization"], para=best["initialization"]))

            # PySR
            for seed in SEEDS:
                ps = pasta / f"semente_{seed}"
                arq = json.loads((ps / "resultado.json").read_text(encoding="utf-8"))
                with open(ps / "candidatas.csv", encoding="utf-8-sig", newline="") as fh:
                    rows = list(csv.DictReader(fh))
                cands = []
                for r in rows:
                    cands.append(dict(complexity=int(r["complexity"]), loss=float(r["loss"]),
                                      score=float(r["score"]), sympy=r["sympy_format"],
                                      adm_arq=r["admissible"] == "True", sel_arq=r["selected"] == "True",
                                      pred=make_pred(r["sympy_format"])))
                for regra, fim in fins.items():
                    idx, flags = seleciona_pysr(cands, yt, fim)
                    nome = f"PySR semente {seed}"
                    if regra == "original":
                        controle["flags_divergentes"] += sum(
                            int(f != c["adm_arq"]) for f, c in zip(flags, cands))
                        sel_arq = [i for i, c in enumerate(cands) if c["sel_arq"]]
                        assert len(sel_arq) == 1
                        controle["selecoes_conferidas"] += 1
                        if idx != sel_arq[0]:
                            controle["selecoes_divergentes"] += 1
                        p_all = cands[sel_arq[0]]["pred"](XALL)
                        dif = np.abs(p_all - np.array(arq["predictions_mu_h_1"], float))
                        rel = dif / np.maximum(1.0, np.abs(np.array(arq["predictions_mu_h_1"], float)))
                        controle["max_dif_previsao"] = max(controle["max_dif_previsao"], float(rel.max()))
                    if idx is None:
                        erros[regra].setdefault(nome, []).append(float("nan"))
                        continue
                    pred = float(cands[idx]["pred"](np.array([XALL[held]]))[0])
                    erros[regra].setdefault(nome, []).append(pred - y[held])
                    if regra == "faixa":
                        sel_arq = [i for i, c in enumerate(cands) if c["sel_arq"]][0]
                        linhas_csv.append(dict(
                            linhagem=strain, retirada_g_L=float(XALL[held]), semente=seed,
                            observado=float(y[held]),
                            previsao_original=float(cands[sel_arq]["pred"](np.array([XALL[held]]))[0]),
                            previsao_faixa=pred, complexidade_original=cands[sel_arq]["complexity"],
                            complexidade_faixa=cands[idx]["complexity"],
                            candidatas=len(cands), admissiveis_original=sum(c["adm_arq"] for c in cands),
                            admissiveis_faixa=sum(flags), mudou=idx != sel_arq,
                            expressao_g_faixa=cands[idx]["sympy"]))
                        if idx != sel_arq:
                            mudancas.append(dict(tipo="PySR", semente=seed, retirada=float(XALL[held]),
                                                 de=cands[sel_arq]["complexity"], para=cands[idx]["complexity"]))

        internos = [1, 2, 3, 4]
        extremos = [0, 5]
        resumo = {}
        for regra in erros:
            resumo[regra] = {}
            for metodo, e in erros[regra].items():
                e = np.array(e, float)
                resumo[regra][metodo] = dict(
                    rmse=rmse(e), mae=mae(e), rmse_internas=rmse(e[internos]), rmse_extremas=rmse(e[extremos]),
                    residuos=e.tolist(), negativas=int(np.sum(e + y < 0)))
            rs = [resumo[regra][f"PySR semente {s}"]["rmse"] for s in SEEDS]
            ms = [resumo[regra][f"PySR semente {s}"]["mae"] for s in SEEDS]
            resumo[regra]["PySR mediana"] = dict(
                rmse=float(np.median(rs)), mae=float(np.median(ms)), rmse_min=float(min(rs)), rmse_max=float(max(rs)),
                rmse_internas=float(np.median([resumo[regra][f"PySR semente {s}"]["rmse_internas"] for s in SEEDS])),
                rmse_extremas=float(np.median([resumo[regra][f"PySR semente {s}"]["rmse_extremas"] for s in SEEDS])))
        saida["linhagens"][strain] = dict(resumo=resumo, mudancas=mudancas)

    saida["controle_reproducao_malha_original"] = controle
    assert controle["selecoes_divergentes"] == 0, controle
    assert controle["flags_divergentes"] == 0, controle
    assert controle["classicos_divergentes"] == 0, controle
    assert controle["max_dif_previsao"] < 1e-6, controle

    (AQUI / "resultado_retriagem.json").write_text(
        json.dumps(saida, ensure_ascii=False, indent=2), encoding="utf-8")
    with open(AQUI / "selecoes_pysr_faixa.csv", "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(linhas_csv[0].keys()))
        w.writeheader()
        w.writerows(linhas_csv)

    def fmt(v):
        if v is None or (isinstance(v, float) and math.isnan(v)):
            return "n/d"
        return f"{v:.5f}".replace(".", ",") if abs(v) < 1e3 else f"{v:.3e}".replace(".", ",")

    md = ["# Retriagem da glicose na faixa de aplicação (0 a 10,5 g/L)", "",
          "Gerado por retriagem_glicose.py. Sem nova busca PySR e sem novo ajuste clássico.",
          "RMSE e MAE das seis previsões reservadas, em h⁻¹.", ""]
    md.append(f"Controle: com a malha original, o script reproduziu {controle['selecoes_conferidas']} de "
              f"{controle['selecoes_conferidas']} seleções PySR, todas as marcações de admissibilidade e "
              f"{controle['classicos_conferidos']} seleções clássicas arquivadas "
              f"(maior diferença relativa de previsão: {controle['max_dif_previsao']:.1e}).")
    md.append("")
    nomes = {"EM42": "EM42", "EM42_deltaDelta": "EM42 ΔΔ"}
    ordem = ["Monod", "Haldane", "Aiba", "Luong", "Interpolação", "Média",
             "PySR semente 42", "PySR semente 43", "PySR semente 44", "PySR mediana"]
    for strain in STRAINS:
        r = saida["linhagens"][strain]["resumo"]
        md += [f"## {nomes[strain]}", "",
               "| Procedimento | RMSE original | RMSE faixa | MAE faixa | RMSE internas (faixa) | RMSE extremas (faixa) |",
               "|---|---:|---:|---:|---:|---:|"]
        for m in ordem:
            md.append(f"| {m} | {fmt(r['original'][m]['rmse'])} | {fmt(r['faixa'][m]['rmse'])} | "
                      f"{fmt(r['faixa'][m]['mae'])} | {fmt(r['faixa'][m]['rmse_internas'])} | "
                      f"{fmt(r['faixa'][m]['rmse_extremas'])} |")
        mud = saida["linhagens"][strain]["mudancas"]
        md += ["", f"Seleções alteradas pela malha de faixa: {len(mud)}."]
        for m in mud:
            if m["tipo"] == "PySR":
                md.append(f"- PySR, semente {m['semente']}, retirada de {m['retirada']} g/L: "
                          f"complexidade de g {m['de']} → {m['para']}.")
            else:
                md.append(f"- {m['modelo']}, retirada de {m['retirada']} g/L: inicialização {m['de']} → {m['para']}.")
        md.append("")
    (AQUI / "RESULTADO_RETRIAGEM.md").write_text("\n".join(md), encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()

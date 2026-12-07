# -*- coding: utf-8 -*-
"""Compara modelos cineticos e PySR em dados experimentais publicados de fenol."""

from __future__ import annotations

import argparse
import json
import math
import warnings
from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares


RAIZ = Path(__file__).resolve().parent
PASTA_DADOS = RAIZ / "dados"
PASTA_RESULTADOS = RAIZ / "resultados"
SEED = 42


def grade_diagnostico(S_max: float) -> np.ndarray:
    """Malha linear e logaritmica para revelar polos entre os pontos medidos."""
    S_max = max(float(S_max), 1e-6)
    linear = np.linspace(0.0, S_max, 5001)
    logaritmica = np.geomspace(max(S_max * 1e-9, 1e-9), S_max, 20000)
    return np.unique(np.concatenate(([0.0], linear, logaritmica)))


def polos_reais_no_intervalo(expressao, variavel, S_max: float) -> list[float]:
    """Localiza polos racionais mesmo quando sao estreitos demais para uma grade."""
    import sympy as sp

    try:
        simplificada = sp.cancel(sp.together(expressao))
        denominador = sp.denom(simplificada)
        if denominador == 1:
            return []
        polinomio = sp.Poly(denominador, variavel)
        raizes = sp.nroots(polinomio, maxsteps=200)
    except Exception:
        # Com a biblioteca atual (+,-,*,/,square), o denominador deve ser
        # polinomial. Se nao for possivel audita-lo, a curva e rejeitada.
        return [math.nan]

    polos = []
    tolerancia = max(1e-10, float(S_max) * 1e-12)
    for raiz in raizes:
        valor = complex(raiz)
        if abs(valor.imag) <= 1e-8 and -tolerancia <= valor.real <= S_max + tolerancia:
            polos.append(float(valor.real))
    return sorted(polos)


def monod(S: np.ndarray, mu_max: float, Ks: float) -> np.ndarray:
    return mu_max * S / (Ks + S)


def haldane(S: np.ndarray, mu_max: float, Ks: float, Ki: float) -> np.ndarray:
    return mu_max * S / (Ks + S + S**2 / Ki)


def aiba(S: np.ndarray, mu_max: float, Ks: float, Ki: float) -> np.ndarray:
    return mu_max * S / (Ks + S) * np.exp(-S / Ki)


def yano(S: np.ndarray, mu_max: float, Ks: float, K1: float, K2: float) -> np.ndarray:
    return mu_max * S / (Ks + S + S**2 / K1 + S**3 / K2**2)


def edwards_interno(
    S: np.ndarray, mu_max: float, Ks: float, delta_Ki: float
) -> np.ndarray:
    """Parametrizacao que garante Ki > Ks na equacao de Edwards."""
    Ki = Ks + delta_Ki
    return mu_max * (np.exp(-S / Ki) - np.exp(-S / Ks))


@dataclass(frozen=True)
class Modelo:
    nome: str
    funcao: Callable[..., np.ndarray]
    parametros_internos: tuple[str, ...]
    formula: str

    @property
    def k(self) -> int:
        return len(self.parametros_internos)


MODELOS = (
    Modelo("Monod", monod, ("mu_max", "Ks"), "mu_max*S/(Ks+S)"),
    Modelo(
        "Haldane",
        haldane,
        ("mu_max", "Ks", "Ki"),
        "mu_max*S/(Ks+S+S^2/Ki)",
    ),
    Modelo(
        "Aiba",
        aiba,
        ("mu_max", "Ks", "Ki"),
        "mu_max*S/(Ks+S)*exp(-S/Ki)",
    ),
    Modelo(
        "Yano",
        yano,
        ("mu_max", "Ks", "K1", "K2"),
        "mu_max*S/(Ks+S+S^2/K1+S^3/K2^2)",
    ),
    Modelo(
        "Edwards",
        edwards_interno,
        ("mu_max", "Ks", "delta_Ki"),
        "mu_max*[exp(-S/Ki)-exp(-S/Ks)]",
    ),
)


def parametros_publicaveis(modelo: Modelo, valores: np.ndarray) -> dict[str, float]:
    if modelo.nome == "Edwards":
        return {
            "mu_max": float(valores[0]),
            "Ks": float(valores[1]),
            "Ki": float(valores[1] + valores[2]),
        }
    return {nome: float(valor) for nome, valor in zip(modelo.parametros_internos, valores)}


def limites_e_chutes(
    modelo: Modelo,
    S: np.ndarray,
    mu: np.ndarray,
    rng: np.random.Generator,
    n_chutes_aleatorios: int = 35,
) -> tuple[np.ndarray, np.ndarray, list[np.ndarray]]:
    max_s = max(float(np.max(S)), 1.0)
    min_s = max(float(np.min(S)), 1e-3)
    max_mu = max(float(np.max(mu)), 1e-4)
    limite_mu = max(10.0, 50.0 * max_mu)
    limite_c = max(10000.0, 100.0 * max_s)

    inferior = np.array([1e-8] + [1e-6] * (modelo.k - 1), dtype=float)
    superior = np.array([limite_mu] + [limite_c] * (modelo.k - 1), dtype=float)

    pico = float(S[int(np.argmax(mu))])
    base = [max_mu * 2.0, max(min_s / 2.0, 1e-3)]
    if modelo.k >= 3:
        base.append(max(max_s, pico * 2.0))
    if modelo.k >= 4:
        base.append(max(max_s * 2.0, pico * 3.0))
    chutes = [np.clip(np.array(base, dtype=float), inferior * 10, superior * 0.9)]

    piso_mu = max(max_mu / 20.0, 1e-6)
    piso_c = max(min_s / 100.0, 1e-4)
    for _ in range(n_chutes_aleatorios):
        valores = [10 ** rng.uniform(math.log10(piso_mu), math.log10(limite_mu / 2.0))]
        valores.extend(
            10 ** rng.uniform(math.log10(piso_c), math.log10(limite_c / 2.0))
            for _ in range(modelo.k - 1)
        )
        chutes.append(np.asarray(valores, dtype=float))
    return inferior, superior, chutes


def ajustar_modelo(
    modelo: Modelo,
    S: np.ndarray,
    mu: np.ndarray,
    seed: int = SEED,
    n_chutes_aleatorios: int = 35,
) -> tuple[np.ndarray, float]:
    rng = np.random.default_rng(seed)
    inferior, superior, chutes = limites_e_chutes(
        modelo, S, mu, rng, n_chutes_aleatorios=n_chutes_aleatorios
    )
    escala = max(float(np.max(np.abs(mu))), 1e-6)
    melhor = None

    def residuos(p: np.ndarray) -> np.ndarray:
        with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
            previsto = np.asarray(modelo.funcao(S, *p), dtype=float)
        if previsto.shape != mu.shape or not np.all(np.isfinite(previsto)):
            return np.full_like(mu, 1e6, dtype=float)
        return (previsto - mu) / escala

    for chute in chutes:
        try:
            ajuste = least_squares(
                residuos,
                x0=np.clip(chute, inferior * 1.01, superior * 0.99),
                bounds=(inferior, superior),
                max_nfev=30000,
                x_scale="jac",
            )
        except (ValueError, FloatingPointError):
            continue
        sse = float(np.sum((modelo.funcao(S, *ajuste.x) - mu) ** 2))
        if np.isfinite(sse) and (melhor is None or sse < melhor[0]):
            melhor = (sse, ajuste.x)

    if melhor is None:
        raise RuntimeError(f"Nao foi possivel ajustar {modelo.nome}.")
    return np.asarray(melhor[1], dtype=float), float(melhor[0])


def parametros_no_limite(
    modelo: Modelo, parametros: np.ndarray, S: np.ndarray, mu: np.ndarray
) -> str:
    inferior, superior, _ = limites_e_chutes(
        modelo, S, mu, np.random.default_rng(SEED)
    )
    nomes = list(modelo.parametros_internos)
    atingidos = []
    for nome, valor, minimo, maximo in zip(nomes, parametros, inferior, superior):
        perto_inferior = valor <= minimo * 1.05
        perto_superior = valor >= maximo * 0.995
        if perto_inferior or perto_superior:
            atingidos.append(nome)
    return ",".join(atingidos)


def metricas(observado: np.ndarray, previsto: np.ndarray) -> dict[str, float]:
    observado = np.asarray(observado, dtype=float)
    previsto = np.asarray(previsto, dtype=float)
    erro = previsto - observado
    sse = float(np.sum(erro**2))
    rmse = float(np.sqrt(np.mean(erro**2)))
    mae = float(np.mean(np.abs(erro)))
    denom = float(np.sum((observado - np.mean(observado)) ** 2))
    r2 = float(1.0 - sse / denom) if denom > 0 else math.nan
    mascara = np.abs(observado) > 1e-12
    mape = (
        float(np.mean(np.abs(erro[mascara] / observado[mascara])) * 100.0)
        if np.any(mascara)
        else math.nan
    )
    return {"sse": sse, "rmse": rmse, "mae": mae, "r2": r2, "mape_pct": mape}


def aicc(sse: float, n: int, k: int) -> float:
    if n <= k + 1:
        return math.nan
    sse_seguro = max(float(sse), np.finfo(float).tiny)
    aic = n * math.log(sse_seguro / n) + 2 * k
    return float(aic + (2 * k * (k + 1)) / (n - k - 1))


def loocv_rmse(modelo: Modelo, S: np.ndarray, mu: np.ndarray) -> float:
    if len(S) - 1 <= modelo.k:
        return math.nan
    previsoes = []
    observados = []
    for indice in range(len(S)):
        mascara = np.ones(len(S), dtype=bool)
        mascara[indice] = False
        try:
            parametros, _ = ajustar_modelo(
                modelo, S[mascara], mu[mascara], seed=SEED + indice + 1
            )
            previsao = float(modelo.funcao(np.array([S[indice]]), *parametros)[0])
        except Exception:
            return math.nan
        if not np.isfinite(previsao):
            return math.nan
        previsoes.append(previsao)
        observados.append(float(mu[indice]))
    return metricas(np.asarray(observados), np.asarray(previsoes))["rmse"]


def ler_catalogo() -> pd.DataFrame:
    catalogo = pd.read_csv(PASTA_DADOS / "catalogo_datasets.csv")
    obrigatorias = {"dataset_id", "arquivo", "titulo", "organismo", "natureza"}
    faltantes = obrigatorias - set(catalogo.columns)
    if faltantes:
        raise ValueError(f"Colunas ausentes no catalogo: {sorted(faltantes)}")
    return catalogo


def ler_dataset(registro: pd.Series) -> pd.DataFrame:
    caminho = PASTA_DADOS / str(registro["arquivo"])
    dados = pd.read_csv(caminho)
    obrigatorias = {"S_mg_L", "mu_h_1", "uso"}
    faltantes = obrigatorias - set(dados.columns)
    if faltantes:
        raise ValueError(f"{caminho.name}: colunas ausentes: {sorted(faltantes)}")
    dados = dados.copy()
    dados["S_mg_L"] = pd.to_numeric(dados["S_mg_L"], errors="raise")
    dados["mu_h_1"] = pd.to_numeric(dados["mu_h_1"], errors="raise")
    dados["uso"] = dados["uso"].astype(str).str.lower().str.strip()
    if not set(dados["uso"]).issubset({"treino", "validacao"}):
        raise ValueError(f"{caminho.name}: uso deve ser treino ou validacao.")
    if (dados[["S_mg_L", "mu_h_1"]].isna().any(axis=None)) or (dados["S_mg_L"] <= 0).any():
        raise ValueError(f"{caminho.name}: ha valores invalidos.")
    return dados.sort_values("S_mg_L").reset_index(drop=True)


def executar_pysr(
    dataset_id: str,
    S_treino: np.ndarray,
    mu_treino: np.ndarray,
    iteracoes: int,
    modo: str,
    seed: int = SEED,
) -> tuple[str, Callable[[np.ndarray], np.ndarray], pd.DataFrame, str]:
    from pysr import PySRRegressor
    import sympy as sp

    pasta_pysr = PASTA_RESULTADOS / "pysr_runs" / dataset_id / modo
    pasta_pysr.mkdir(parents=True, exist_ok=True)
    modelo = PySRRegressor(
        niterations=iteracoes,
        binary_operators=["+", "-", "*", "/"],
        unary_operators=["square"],
        maxsize=20,
        populations=25,
        progress=False,
        deterministic=True,
        parallelism="serial",
        random_state=seed,
        model_selection="best",
        output_directory=str(pasta_pysr),
    )

    X = S_treino.reshape(-1, 1)
    if modo == "guiado":
        alvo = mu_treino / S_treino
        pesos = (S_treino / np.max(S_treino)) ** 2
        modelo.fit(X, alvo, weights=pesos)
    else:
        modelo.fit(X, mu_treino)

    pareto = modelo.equations_.copy()

    if modo == "guiado":
        grade = grade_diagnostico(float(np.max(S_treino)) * 1.05)
        admissiveis = []
        motivos = []
        polos_coluna = []
        variavel = sp.Symbol("x0")
        for _, linha in pareto.iterrows():
            try:
                with np.errstate(all="ignore"):
                    g = np.asarray(
                        linha["lambda_format"](grade.reshape(-1, 1)), dtype=float
                    ).reshape(-1)
                    if g.size == 1:
                        g = np.full_like(grade, float(g[0]))
                    previsto = grade * g
                finito = previsto.shape == grade.shape and np.all(np.isfinite(previsto))
                nao_negativo = finito and float(np.min(previsto)) >= -1e-8
                sem_pico = finito and float(np.max(previsto)) <= max(
                    2.0 * float(np.max(mu_treino)), float(np.max(mu_treino)) + 0.05
                )
                expressao_mu = variavel * linha["sympy_format"]
                polos = polos_reais_no_intervalo(
                    expressao_mu, variavel, float(np.max(S_treino)) * 1.05
                )
                sem_polos = len(polos) == 0
                ok = bool(finito and nao_negativo and sem_pico and sem_polos)
                if ok:
                    motivo = "ok"
                elif not sem_polos:
                    motivo = "polo_real_no_intervalo"
                else:
                    motivo = "nao_finita_negativa_ou_pico_extremo"
            except Exception:
                ok = False
                motivo = "erro_ao_avaliar_grade"
                polos = [math.nan]
            admissiveis.append(ok)
            motivos.append(motivo)
            polos_coluna.append(
                ";".join("indeterminado" if math.isnan(p) else f"{p:.12g}" for p in polos)
            )
        pareto["fisicamente_admissivel"] = admissiveis
        pareto["triagem_fisica"] = motivos
        pareto["polos_reais_intervalo"] = polos_coluna
        candidatas = pareto.loc[pareto["fisicamente_admissivel"]].copy()
        if candidatas.empty:
            raise RuntimeError("Nenhuma equacao PySR passou pela triagem fisica.")
        menor_perda = float(candidatas["loss"].min())
        elegiveis = candidatas.loc[candidatas["loss"] <= 1.5 * menor_perda]
        indice = elegiveis["score"].astype(float).idxmax()
        linha_escolhida = pareto.loc[indice]
        funcao_g = linha_escolhida["lambda_format"]

        def preditor(valores: np.ndarray) -> np.ndarray:
            valores = np.asarray(valores, dtype=float).reshape(-1)
            with np.errstate(all="ignore"):
                g = np.asarray(funcao_g(valores.reshape(-1, 1)), dtype=float).reshape(-1)
                if g.size == 1:
                    g = np.full_like(valores, float(g[0]))
                return valores * g

        equacao_g = str(linha_escolhida["sympy_format"]).replace("x0", "S")
        equacao = f"S*({equacao_g})"
        nome = "PySR guiado"
    else:
        def preditor(valores: np.ndarray) -> np.ndarray:
            return np.asarray(
                modelo.predict(np.asarray(valores, dtype=float).reshape(-1, 1)), dtype=float
            ).reshape(-1)

        equacao = str(modelo.sympy()).replace("x0", "S")
        nome = "PySR livre"

    return equacao, preditor, pareto, nome


def alerta_curva_pysr(
    preditor: Callable[[np.ndarray], np.ndarray], S_max: float, mu_max_observado: float
) -> str:
    grade = grade_diagnostico(S_max * 1.05)
    try:
        previsto = np.asarray(preditor(grade), dtype=float).reshape(-1)
    except Exception:
        return "erro_ao_avaliar_grade"
    alertas = []
    if previsto.shape != grade.shape or not np.all(np.isfinite(previsto)):
        alertas.append("valor_nao_finito")
        return ",".join(alertas)
    if abs(float(previsto[0])) > 1e-6:
        alertas.append("mu_em_S_zero_diferente_de_zero")
    if float(np.min(previsto)) < -1e-8:
        alertas.append("mu_negativo")
    if float(np.max(previsto)) > max(2.0 * mu_max_observado, mu_max_observado + 0.05):
        alertas.append("pico_extremo")
    return ",".join(alertas)


def modelos_publicados_acinetobacter() -> list[tuple[str, Modelo, np.ndarray, dict[str, float]]]:
    caminho = PASTA_DADOS / "parametros_publicados_acinetobacter_2023.csv"
    tabela = pd.read_csv(caminho)
    por_nome = {modelo.nome: modelo for modelo in MODELOS}
    saida = []
    for _, linha in tabela.iterrows():
        nome = str(linha["modelo"])
        modelo = por_nome[nome]
        if nome == "Monod":
            internos = np.array([linha["mu_max"], linha["Ks"]], dtype=float)
        elif nome in {"Haldane", "Aiba"}:
            internos = np.array([linha["mu_max"], linha["Ks"], linha["Ki"]], dtype=float)
        elif nome == "Yano":
            internos = np.array(
                [linha["mu_max"], linha["Ks"], linha["K1"], linha["K2"]],
                dtype=float,
            )
        elif nome == "Edwards":
            internos = np.array(
                [linha["mu_max"], linha["Ks"], linha["Ki"] - linha["Ks"]],
                dtype=float,
            )
        else:
            continue
        publicaveis = {
            chave: float(linha[chave])
            for chave in ("mu_max", "Ks", "Ki", "K1", "K2")
            if chave in linha and pd.notna(linha[chave])
        }
        saida.append((nome, modelo, internos, publicaveis))
    return saida


def gerar_grafico(
    registro: pd.Series,
    dados: pd.DataFrame,
    ajustes: list[tuple[str, Callable[[np.ndarray], np.ndarray]]],
    sufixo: str,
) -> Path:
    dataset_id = str(registro["dataset_id"])
    S = dados["S_mg_L"].to_numpy(float)
    grade = np.linspace(0.0, float(np.max(S)) * 1.05, 600)
    treino = dados["uso"].eq("treino").to_numpy()
    validacao = dados["uso"].eq("validacao").to_numpy()

    fig, ax = plt.subplots(figsize=(9, 5.5))
    ax.scatter(
        S[treino],
        dados.loc[treino, "mu_h_1"],
        color="black",
        s=45,
        zorder=4,
        label="Dados de treino",
    )
    if np.any(validacao):
        ax.scatter(
            S[validacao],
            dados.loc[validacao, "mu_h_1"],
            facecolors="white",
            edgecolors="tab:red",
            linewidths=2,
            s=75,
            zorder=5,
            label="Dados reservados para validacao",
        )

    if len(ajustes) > 7:
        prioritarios = {
            "Monod",
            "Haldane",
            "Haldane publicado",
            "Aiba publicado",
            "Edwards publicado",
        }
        ajustes = [
            item
            for item in ajustes
            if item[0] in prioritarios or item[0].startswith("PySR")
        ]

    cores = plt.cm.tab10(np.linspace(0, 1, max(len(ajustes), 1)))
    for cor, (nome, preditor) in zip(cores, ajustes):
        with np.errstate(all="ignore"):
            previsto = preditor(grade)
        if np.all(np.isfinite(previsto)):
            estilo = "--" if nome.startswith("PySR") else "-"
            largura = 2.5 if nome.startswith("PySR") else 1.7
            ax.plot(grade, previsto, label=nome, color=cor, ls=estilo, lw=largura)

    ax.set_xlabel("Concentracao inicial de fenol, S (mg/L)")
    ax.set_ylabel("Taxa especifica de crescimento, mu (h-1)")
    ax.set_title(str(registro["titulo"]))
    ax.grid(alpha=0.25)
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=8, ncol=2)
    fig.tight_layout()
    caminho = PASTA_RESULTADOS / f"grafico_{dataset_id}{sufixo}.png"
    fig.savefig(caminho, dpi=180)
    plt.close(fig)
    return caminho


def analisar_dataset(
    registro: pd.Series,
    usar_pysr: bool,
    pysr_iteracoes: int,
    pysr_modo: str,
    pysr_seed: int = SEED,
) -> dict[str, object]:
    dataset_id = str(registro["dataset_id"])
    sufixo = f"_pysr_{pysr_modo}" if usar_pysr else ""
    dados = ler_dataset(registro)
    treino = dados["uso"].eq("treino").to_numpy()
    validacao = dados["uso"].eq("validacao").to_numpy()
    S_treino = dados.loc[treino, "S_mg_L"].to_numpy(float)
    mu_treino = dados.loc[treino, "mu_h_1"].to_numpy(float)
    S_validacao = dados.loc[validacao, "S_mg_L"].to_numpy(float)
    mu_validacao = dados.loc[validacao, "mu_h_1"].to_numpy(float)

    if len(S_treino) < 3:
        raise ValueError(f"{dataset_id}: poucos pontos de treino.")

    linhas = []
    preditores: list[tuple[str, Callable[[np.ndarray], np.ndarray]]] = []
    predicoes = dados[["S_mg_L", "mu_h_1", "uso"]].copy()

    for modelo in MODELOS:
        try:
            parametros, sse = ajustar_modelo(modelo, S_treino, mu_treino)
            preditor = lambda valores, m=modelo, p=parametros: np.asarray(
                m.funcao(np.asarray(valores, dtype=float), *p), dtype=float
            )
            prev_treino = preditor(S_treino)
            met_treino = metricas(mu_treino, prev_treino)
            if len(S_validacao):
                met_validacao = metricas(mu_validacao, preditor(S_validacao))
            else:
                met_validacao = {chave: math.nan for chave in ("rmse", "mae", "r2", "mape_pct")}
            parametros_saida = parametros_publicaveis(modelo, parametros)
            linha = {
                "dataset_id": dataset_id,
                "modelo": modelo.nome,
                "tipo_ajuste": "ajustado_ao_treino",
                "n_parametros": modelo.k,
                "n_treino": len(S_treino),
                "n_validacao": len(S_validacao),
                "r2_treino": met_treino["r2"],
                "rmse_treino": met_treino["rmse"],
                "mae_treino": met_treino["mae"],
                "aicc_treino": aicc(sse, len(S_treino), modelo.k),
                "loocv_rmse": loocv_rmse(modelo, S_treino, mu_treino),
                "r2_validacao": met_validacao["r2"],
                "rmse_validacao": met_validacao["rmse"],
                "mae_validacao": met_validacao["mae"],
                "mape_validacao_pct": met_validacao["mape_pct"],
                "formula": modelo.formula,
                "parametros": json.dumps(parametros_saida, ensure_ascii=False, sort_keys=True),
                "alerta_parametros": parametros_no_limite(
                    modelo, parametros, S_treino, mu_treino
                ),
                "status": "ok",
            }
            linhas.append(linha)
            preditores.append((modelo.nome, preditor))
            predicoes[modelo.nome] = preditor(dados["S_mg_L"].to_numpy(float))
        except Exception as erro:
            linhas.append(
                {
                    "dataset_id": dataset_id,
                    "modelo": modelo.nome,
                    "tipo_ajuste": "ajustado_ao_treino",
                    "n_parametros": modelo.k,
                    "n_treino": len(S_treino),
                    "n_validacao": len(S_validacao),
                    "status": f"falha: {type(erro).__name__}: {erro}",
                }
            )

    if dataset_id == "acinetobacter_towneri_2023":
        for nome, modelo, parametros, parametros_saida in modelos_publicados_acinetobacter():
            preditor = lambda valores, m=modelo, p=parametros: np.asarray(
                m.funcao(np.asarray(valores, dtype=float), *p), dtype=float
            )
            met_treino = metricas(mu_treino, preditor(S_treino))
            met_validacao = metricas(mu_validacao, preditor(S_validacao))
            linhas.append(
                {
                    "dataset_id": dataset_id,
                    "modelo": f"{nome} (publicado)",
                    "tipo_ajuste": "parametros_publicados_sem_reajuste",
                    "n_parametros": modelo.k,
                    "n_treino": len(S_treino),
                    "n_validacao": len(S_validacao),
                    "r2_treino": met_treino["r2"],
                    "rmse_treino": met_treino["rmse"],
                    "mae_treino": met_treino["mae"],
                    "aicc_treino": math.nan,
                    "loocv_rmse": math.nan,
                    "r2_validacao": met_validacao["r2"],
                    "rmse_validacao": met_validacao["rmse"],
                    "mae_validacao": met_validacao["mae"],
                    "mape_validacao_pct": met_validacao["mape_pct"],
                    "formula": modelo.formula,
                    "parametros": json.dumps(
                        parametros_saida, ensure_ascii=False, sort_keys=True
                    ),
                    "alerta_parametros": "",
                    "status": "ok",
                }
            )
            preditores.append((f"{nome} publicado", preditor))
            predicoes[f"{nome}_publicado"] = preditor(
                dados["S_mg_L"].to_numpy(float)
            )

    pysr_equacao = None
    pysr_erro = None
    if usar_pysr:
        try:
            pysr_equacao, preditor_pysr, pareto, pysr_nome = executar_pysr(
                dataset_id,
                S_treino,
                mu_treino,
                pysr_iteracoes,
                pysr_modo,
                seed=pysr_seed,
            )
            pareto.to_csv(
                PASTA_RESULTADOS / f"pareto_pysr_{pysr_modo}_{dataset_id}.csv", index=False
            )
            met_treino = metricas(mu_treino, preditor_pysr(S_treino))
            if len(S_validacao):
                met_validacao = metricas(mu_validacao, preditor_pysr(S_validacao))
            else:
                met_validacao = {chave: math.nan for chave in ("rmse", "mae", "r2", "mape_pct")}
            linhas.append(
                {
                    "dataset_id": dataset_id,
                    "modelo": pysr_nome,
                    "tipo_ajuste": "ajustado_ao_treino",
                    "n_parametros": math.nan,
                    "n_treino": len(S_treino),
                    "n_validacao": len(S_validacao),
                    "r2_treino": met_treino["r2"],
                    "rmse_treino": met_treino["rmse"],
                    "mae_treino": met_treino["mae"],
                    "aicc_treino": math.nan,
                    "loocv_rmse": math.nan,
                    "r2_validacao": met_validacao["r2"],
                    "rmse_validacao": met_validacao["rmse"],
                    "mae_validacao": met_validacao["mae"],
                    "mape_validacao_pct": met_validacao["mape_pct"],
                    "formula": pysr_equacao,
                    "parametros": "",
                    "alerta_parametros": alerta_curva_pysr(
                        preditor_pysr, float(np.max(S_treino)), float(np.max(mu_treino))
                    ),
                    "status": "ok",
                }
            )
            preditores.append((pysr_nome, preditor_pysr))
            predicoes[pysr_nome.replace(" ", "_")] = preditor_pysr(
                dados["S_mg_L"].to_numpy(float)
            )
        except Exception as erro:
            pysr_erro = f"{type(erro).__name__}: {erro}"
            warnings.warn(f"PySR nao foi concluido para {dataset_id}: {pysr_erro}")

    tabela = pd.DataFrame(linhas)
    if len(S_validacao):
        tabela["criterio_ordenacao"] = tabela["rmse_validacao"]
        criterio = "RMSE nos pontos reservados para validacao"
    elif tabela["loocv_rmse"].notna().any():
        tabela["criterio_ordenacao"] = tabela["loocv_rmse"]
        criterio = "RMSE da validacao cruzada deixe-um-de-fora"
    else:
        tabela["criterio_ordenacao"] = tabela["aicc_treino"]
        criterio = "AICc de treino; interpretar com cautela por causa do tamanho amostral"
    tabela = tabela.sort_values(
        ["criterio_ordenacao", "n_parametros"], na_position="last"
    ).reset_index(drop=True)
    tabela.insert(0, "posicao", np.arange(1, len(tabela) + 1))

    PASTA_RESULTADOS.mkdir(parents=True, exist_ok=True)
    caminho_tabela = PASTA_RESULTADOS / f"comparacao_{dataset_id}{sufixo}.csv"
    caminho_predicoes = PASTA_RESULTADOS / f"predicoes_{dataset_id}{sufixo}.csv"
    tabela.to_csv(caminho_tabela, index=False, float_format="%.8g")
    predicoes.to_csv(caminho_predicoes, index=False, float_format="%.8g")
    caminho_grafico = gerar_grafico(registro, dados, preditores, sufixo)

    candidatas = tabela.loc[tabela["status"].eq("ok") & tabela["criterio_ordenacao"].notna()]
    melhor = None if candidatas.empty else str(candidatas.iloc[0]["modelo"])
    resumo = {
        "dataset_id": dataset_id,
        "titulo": str(registro["titulo"]),
        "natureza": str(registro["natureza"]),
        "n_total": int(len(dados)),
        "n_treino": int(len(S_treino)),
        "n_validacao": int(len(S_validacao)),
        "criterio_de_ordenacao": criterio,
        "melhor_modelo_neste_criterio": melhor,
        "pysr_executado": bool(usar_pysr and pysr_erro is None),
        "pysr_modo": pysr_modo if usar_pysr else None,
        "pysr_equacao": pysr_equacao,
        "pysr_erro": pysr_erro,
        "arquivos": {
            "comparacao": caminho_tabela.name,
            "predicoes": caminho_predicoes.name,
            "grafico": caminho_grafico.name,
        },
    }
    with (PASTA_RESULTADOS / f"resumo_{dataset_id}{sufixo}.json").open("w", encoding="utf-8") as arq:
        json.dump(resumo, arq, ensure_ascii=False, indent=2)
    return resumo


def escrever_resumo_geral(
    resumos: list[dict[str, object]], sufixo: str = ""
) -> Path:
    linhas = [
        "# Resumo automatico da validacao",
        "",
        "Este arquivo registra o resultado computacional. A interpretacao cientifica deve considerar `FONTES_E_LIMITACOES.md`.",
        "",
        "| Dataset | Natureza | Treino | Validacao | Criterio | Primeiro colocado |",
        "|---|---|---:|---:|---|---|",
    ]
    for r in resumos:
        linhas.append(
            f"| {r['dataset_id']} | {r['natureza']} | {r['n_treino']} | {r['n_validacao']} | "
            f"{r['criterio_de_ordenacao']} | {r['melhor_modelo_neste_criterio']} |"
        )
    linhas.extend(
        [
            "",
            "Observacao: primeiro colocado significa apenas menor valor no criterio disponivel para este conjunto. Nao equivale automaticamente ao melhor modelo biologico ou a superioridade geral.",
            "",
        ]
    )
    caminho = PASTA_RESULTADOS / f"RESUMO_GERAL{sufixo}.md"
    caminho.write_text("\n".join(linhas), encoding="utf-8")
    return caminho


def argumentos() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Compara modelos cineticos em dados experimentais publicados de fenol."
    )
    parser.add_argument(
        "--dataset",
        default="todos",
        help="ID do catalogo ou 'todos'.",
    )
    parser.add_argument(
        "--pysr",
        action="store_true",
        help="Executa tambem a regressao simbolica PySR (mais demorada).",
    )
    parser.add_argument(
        "--pysr-iteracoes",
        type=int,
        default=120,
        help="Numero de iteracoes do PySR (padrao: 120).",
    )
    parser.add_argument(
        "--pysr-modo",
        choices=("guiado", "livre"),
        default="guiado",
        help="'guiado' impoe mu(S)=S*g(S); 'livre' e o controle sem essa estrutura.",
    )
    parser.add_argument(
        "--pysr-seed",
        type=int,
        default=SEED,
        help=f"Semente aleatoria do PySR (padrao: {SEED}).",
    )
    return parser.parse_args()


def main() -> None:
    args = argumentos()
    PASTA_RESULTADOS.mkdir(parents=True, exist_ok=True)
    catalogo = ler_catalogo()
    if args.dataset != "todos":
        catalogo = catalogo.loc[catalogo["dataset_id"].eq(args.dataset)]
        if catalogo.empty:
            opcoes = ", ".join(ler_catalogo()["dataset_id"].tolist())
            raise SystemExit(f"Dataset desconhecido. Opcoes: {opcoes}")

    if args.pysr and len(catalogo) > 1:
        print("[aviso] PySR sera executado em todos os conjuntos selecionados.")

    resumos = []
    for _, registro in catalogo.iterrows():
        print(f"\n=== {registro['dataset_id']} ===")
        resumo = analisar_dataset(
            registro,
            args.pysr,
            args.pysr_iteracoes,
            args.pysr_modo,
            pysr_seed=args.pysr_seed,
        )
        resumos.append(resumo)
        print(f"Criterio: {resumo['criterio_de_ordenacao']}")
        print(f"Primeiro colocado: {resumo['melhor_modelo_neste_criterio']}")
        if resumo["pysr_equacao"]:
            print(f"Equacao PySR: mu = {resumo['pysr_equacao']}")

    sufixo_resumo = f"_pysr_{args.pysr_modo}" if args.pysr else ""
    caminho = escrever_resumo_geral(resumos, sufixo_resumo)
    print(f"\nResultados salvos em: {PASTA_RESULTADOS}")
    print(f"Resumo: {caminho}")


if __name__ == "__main__":
    main()

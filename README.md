# Regressão simbólica aplicada à cinética microbiana

Este repositório reúne o código e os resultados computacionais do Trabalho de Conclusão de Curso. O trabalho compara equações obtidas com PySR e modelos cinéticos clássicos nas mesmas divisões de treino e avaliação. Os controles sintéticos mostram por que aproximar uma curva e recuperar a equação que a gerou são resultados diferentes.

## 1. Conferir os resultados salvos

Use Python 3.14. No Windows, clone em uma pasta de caminho curto: alguns arquivos de resultados têm nomes longos. O exemplo abaixo usa PowerShell e não exige ativar o ambiente virtual.

```powershell
git clone -c core.longpaths=true https://github.com/dktavares/tcc-pysr-reproducao.git tcc-pysr
cd tcc-pysr
py -3.14 -m venv .venv
$pythonTcc = ".\.venv\Scripts\python.exe"
& $pythonTcc -m pip install -r requirements-verificacao.txt
& $pythonTcc verificar_exemplo.py
```

Em Linux ou macOS, crie o ambiente com `python3.14 -m venv .venv` e use `.venv/bin/python` no lugar de `& $pythonTcc`.

O script recalcula **84 valores de RMSE** a partir das previsões salvas e refaz um ajuste clássico de Monod. O resultado esperado é a conferência dos 84 erros e parâmetros de Monod próximos de `[0.8, 0.4]`, com RMSE na malha abaixo de `1e-8`. Esta etapa não usa Julia nem executa o PySR.

## 2. Reajustar um caso com dados da literatura

```powershell
& $pythonTcc analises/pseudomonas/ajuste_literal/ajustar_formulacao_literal.py --saida saida-aisami
```

O script lê os sete pontos digitalizados da Figura 3 de Aisami et al. (2019) já incluídos no repositório. Reajusta duas formas de Luong por mínimos quadrados, usando cinco pontos de treino e dois reservados, e recalcula o erro das previsões arquivadas do PySR nos mesmos pontos. Consulte `metricas_comparacao.csv` na pasta de saída. Para repetir o comando, escolha outra pasta nova ou vazia; os resultados de referência não são sobrescritos.

As previsões simbólicas são recuperadas dos registros, sem uma nova busca PySR neste passo. Os parâmetros publicados também aparecem na tabela como referência descritiva, pois não foram ajustados com a mesma divisão deste teste.

## 3. Executar uma busca nova no PySR

Para o teste de integração, instale as dependências completas. O ambiente dos experimentos usava Python 3.14, PySR 1.5.10, Julia 1.11.9 e SymbolicRegression.jl 1.11.3. A inicialização da ponte Python–Julia precisa estar concluída antes de usar o modo offline.

```powershell
$benchmarkTcc = "Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes"
& $pythonTcc -m pip install -r "$benchmarkTcc/requirements_cientifico.txt"
$env:JULIA_PKG_OFFLINE = "false"
& $pythonTcc -c "from pysr import PySRRegressor"
& $pythonTcc "$benchmarkTcc/executar_benchmark.py" --smoke
```

O primeiro carregamento do PySR pode precisar de rede para preparar o Julia. O resultado esperado é `SMOKE PASSED`. O teste faz uma busca curta em um único caso sintético; ele não refaz o estudo. Para repetir uma análise completa, leia seu protocolo e trabalhe em uma cópia com pasta de resultados vazia. Alguns scripts pulam resultados que já existem.

## 4. Conferir os resultados arquivados de glicerol

```powershell
& $pythonTcc verificar_glicerol.py
```

O script usa apenas a biblioteca padrão. Confere as 162 previsões salvas e recalcula RMSE e MAE para os modelos clássicos, as referências simples e as três sementes PySR. No domínio principal, o resultado esperado é RMSE de **0,00435 h⁻¹** para Aiba e **0,00584 h⁻¹** para a mediana das três sementes PySR. A checagem não refaz os ajustes nem verifica a fonte original. Consulte [a preparação e os limites de reprodução](Atualizações/2026-11-15_v008_glicerol/Evidencias/glicerol_benchmark/PREPARACAO.md).

## Localização das análises

| Análise | Programa ou pasta |
| --- | --- |
| Controles sintéticos | [Pesquisa e testes](Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes/) |
| Acinetobacter | [Scripts e fonte](analises/acinetobacter/) e [registros das 36 divisões](Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes/antecedentes/acinetobacter/) |
| Pseudomonas AQ5-04 | [Análise e comparação das formas de Luong](analises/pseudomonas/) |
| o-cresol | [Script](Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes/executar_ocresol.py) e [protocolo](Atualizações/2026-10-21_v006_equacoes/Pesquisa_e_testes/PROTOCOLO_OCRESOL.md) |
| Glicose | [Dados e scripts de extração e ajuste](Atualizações/2026-11-14_v007_fechamento/Evidencias/comparacao/novo_teste/) |
| Glicerol | [Protocolo, scripts e resultados](Atualizações/2026-11-15_v008_glicerol/Evidencias/glicerol_benchmark/) |
| Rhodococcus | [Análise diagnóstica](analises/rhodococcus/) |
| Estudos de sensibilidade | [Triagem, sementes e réplicas](Documentação_2026-11-15/estudos_de_sensibilidade/analises/) |

Os dados do repositório são controles sintéticos e extratos numéricos. Os artigos e os suplementos originais não estão incluídos. Para refazer o fluxo histórico de glicose, obtenha o suplemento indicado em `dados_conferidos.json` (DOI do depósito: `10.5281/zenodo.20346027`) e coloque o arquivo original como `fonte_original.xlsx` ao lado de `executar_novo_teste.py`, em uma cópia de trabalho. O script confere o SHA-256 da planilha antes de ajustar os modelos.

[PROVENIENCIA.json](PROVENIENCIA.json) registra a origem e os hashes dos arquivos arquivados. Os registros distinguem os hashes dos arquivos publicados dos hashes de origem. Os dados, os resultados e os hashes da execução histórica foram preservados. As conferências descritas neste repositório são computacionais e não constituem revisão por pesquisador externo.

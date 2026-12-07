# Protocolo: sementes adicionais na glicose

Protocolo registrado em 15/11/2026, antes das buscas adicionais.

## Por que

A v008 usa três sementes (42, 43 e 44). Em EM42 ΔΔ o RMSE variou de 0,02453 a 0,09298 h⁻¹ entre elas, e a semente de maior erro perdeu para a interpolação e para a média. Em EM42 a faixa foi de 0,42 a 10⁴¹. Com três valores tão espalhados, a mediana diz pouco. A pergunta aqui é se a leitura da v008 (vantagem em ΔΔ, desvantagem em EM42) se mantém com dez sementes.

## O que fica fixo

- Dados: `dados_conferidos.json` da v008, sem alteração.
- Código de busca: as funções `pysr_fit` e `metric` são importadas do `executar_novo_teste.py` original. Mesma configuração: 80 iterações, 12 populações, maxsize 25, precisão 64, serial e determinístico, operadores +, −, ×, ÷, ^, square e exp, forma guiada μ = x·g(x), mesma triagem e mesma regra de seleção.
- Divisões: as mesmas seis retiradas por linhagem.

## O que muda

- Sementes novas: 45, 46, 47, 48, 49, 50 e 51. São as sete seguintes às originais. Não foram testadas antes.
- Total: 2 linhagens × 6 retiradas × 7 sementes = 84 buscas.

## Regras

1. Antes das sementes novas, repetir duas buscas arquivadas com a semente 42 (ΔΔ retirada 1 e EM42 retirada 6) e comparar com o arquivo. Isso diz se a execução é reprodutível neste computador. O resultado do controle é registrado seja qual for.
2. Nenhuma semente é descartada ou trocada. Falhas e previsões negativas ficam no resultado.
3. O indicador principal continua sendo o da v008: RMSE das seis previsões reservadas por semente, resumido pela mediana e pela faixa. Agora com dez sementes (as três originais mais as sete novas).
4. A triagem na faixa de aplicação (0 a 10,5 g/L) é calculada à parte, como na análise 01, e nunca substitui a triagem original.
5. Isto é análise de sensibilidade posterior. Os resultados da v008 com três sementes não são apagados nem renomeados. As sementes continuam sendo repetições computacionais, não réplicas biológicas.

## O que eu espero poder dizer no fim

Uma de duas coisas, e as duas servem para o TCC:
- a vantagem em ΔΔ aparece na maioria das dez sementes, e então a frase da v008 fica mais firme; ou
- a vantagem some ou fica dividida, e então a conclusão honesta é que não houve vantagem demonstrada do PySR em nenhuma série.

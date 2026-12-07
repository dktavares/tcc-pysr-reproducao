# Protocolo: sementes adicionais em glicerol, o-cresol e Acinetobacter

Protocolo registrado em 15/11/2026 após a análise de glicose e antes das buscas adicionais nestes três casos.

## Por que

Na glicose, a vantagem do PySR em ΔΔ sumiu ao passar de três para dez sementes. Os outros três casos avaliados por retiradas sucessivas continuam com três sementes. Neles o PySR já perdia para o melhor modelo clássico. A pergunta é se isso se mantém com dez sementes.

## O que fica fixo

| Caso | Programa original (importado, sem alteração) | Divisões | Configuração |
|---|---|---|---|
| Glicerol | `executar_glicerol.py`, função `pysr_fit` | 9 retiradas | 12 populações, maxsize 25, biblioteca ampliada, as duas triagens |
| o-Cresol | `executar_ocresol.py`, função `search` | 6 retiradas | 12 populações, maxsize 25, biblioteca ampliada |
| Acinetobacter | `validar_modelos_congelado.py`, função `executar_pysr`, com o mesmo bloco de seleção do `executar_avaliacao_controlada.py` | 36 pares reservados | 25 populações, maxsize 20, biblioteca racional |

Dados, triagem e regra de seleção são os de cada caso. Os ajustes clássicos não são refeitos: os valores de comparação são os já registrados.

## O que muda

Sementes 45 a 51, as mesmas usadas na glicose. Total: 63 + 42 + 252 = 357 buscas.

## Regras

1. Em cada caso, repetir antes uma busca arquivada da semente 42 e comparar com o registro. O resultado do controle é anotado seja qual for.
2. Nenhuma semente é descartada ou trocada. Falhas, previsões negativas e não finitas ficam no resultado.
3. Indicador: o mesmo de cada caso na v008. Glicerol e o-cresol: RMSE das previsões reservadas por semente, resumido pela mediana. Acinetobacter: por divisão, mediana dos RMSE das sementes; depois a mediana das 36 divisões e a contagem de divisões em que Haldane tem erro menor.
4. É análise de sensibilidade posterior. Os números com três sementes continuam no texto.

## O que eu espero

Que o sentido não mude (PySR atrás do melhor clássico nos três). Se mudar em algum, o texto da v009 muda junto, para o lado que os dados mostrarem.

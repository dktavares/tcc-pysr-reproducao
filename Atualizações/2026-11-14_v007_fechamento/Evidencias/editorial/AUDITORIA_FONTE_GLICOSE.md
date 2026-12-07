# Conferência da fonte de glicose

Conferência de 14/11/2026. A extração das duas linhagens passou nas verificações da fonte: 48 estimativas de velocidade, 12 médias e 12 desvios-padrão correspondem às células originais. Isso aprova o uso do extrato na modelagem; não confirma o desempenho de qualquer modelo.

## Identificação da fonte

- Artigo: Popelářová et al. (2026), [Mind the Porins](https://enviromicro-journals.onlinelibrary.wiley.com/doi/10.1111/1751-7915.70406).
- Repositório declarado pelos autores: [Zenodo 10.5281/zenodo.20346027](https://doi.org/10.5281/zenodo.20346027).
- Arquivo conferido: `<CAMINHO_LOCAL_OMITIDO>, 641.862 bytes.
- MD5: `730070991a92f377f59ba75d89726342`.
- SHA-256: `1eabd469bad2b3d91aeb625f2c7c730cad9134bd160ff22ad5472e57167558c1`.
- Nome exato da aba: `Supp. Fig. S2`; parte XML `xl/worksheets/sheet6.xml`.
- Linhagens escolhidas: EM42 e EM42 Δgcd ΔhexR, esta última abreviada como EM42 ΔΔ. Não confundir a segunda com EM42 ΔoprB ou EM42 ΔΔ ΔoprB.

## Origem das velocidades

A seção 2.3 do artigo descreve o uso de QurvE para os parâmetros de crescimento, DeODorizer para E. coli e inclinações manuais de ln(OD600) versus tempo em casos especificados, incluindo 0,1 g/L. A Figura S2 informa quatro réplicas biológicas e velocidades em função da glicose. A temperatura para P. putida é 30 °C.

O dado adotado nesta comparação é a estimativa de μ já reportada pelos autores, em h⁻¹. Não é uma constante ajustada de Monod/Haldane, nem uma leitura direta de OD. Embora o arquivo também contenha séries temporais ópticas, não reconstruímos as janelas de crescimento das 48 taxas. Por isso, não escrever que todas foram recalculadas por mínimos quadrados de ln(OD) neste TCC.

O uso de estimadores diferentes entre 0,1 g/L e outras condições deve ser mencionado como limitação. A relação estudada é entre μ estimado e concentração inicial de glicose S₀, em g/L, não uma validação da lei instantânea de um cultivo completo.

## Conferência de células e cálculo das médias

O bloco `GROWTH RATES` contém as réplicas. Para EM42, os quatro valores estão em `F:I`; para EM42 Δgcd ΔhexR, em `N:Q`. As linhas corretas são 145, 146, 147, 148, 149 e 151. As concentrações são lidas de `A` nas mesmas linhas.

| S₀ em g/L | EM42 média em h⁻¹ | EM42 DP amostral em h⁻¹ | EM42 ΔΔ média em h⁻¹ | EM42 ΔΔ DP amostral em h⁻¹ |
|---:|---:|---:|---:|---:|
| 0,10 | 0,52275 | 0,06124 | 0,39450 | 0,08897 |
| 0,25 | 0,69875 | 0,05301 | 0,55875 | 0,05733 |
| 0,50 | 0,80825 | 0,04258 | 0,60750 | 0,03604 |
| 1,00 | 0,96175 | 0,07434 | 0,60725 | 0,01790 |
| 2,00 | 0,83700 | 0,08037 | 0,56775 | 0,03621 |
| 10,00 | 0,92875 | 0,05649 | 0,50750 | 0,07158 |

Os números da tabela são médias e desvios calculados a partir das taxas arredondadas no arquivo dos autores; casas adicionais da média não constituem resolução adicional de medição. O DP é amostral, com divisor n−1, consistente com `STDEV` da fonte. Não é erro-padrão nem intervalo de confiança.

As 48 taxas foram comparadas, valor a valor, com `comparacao/novo_teste/dados_conferidos.json`. As 12 médias e os 12 DP foram recalculados independentemente e comparados com o extrato e os valores armazenados no resumo da fonte. Todos os desvios ficaram abaixo de 10⁻¹². Foram conferidos também os identificadores de células e n=4 em cada concentração.

## Riscos de extração verificados

1. A linha 150 representa 5 g/L e possui dados de E. coli, mas não das duas linhagens escolhidas. Nas linhas de resumo correspondentes, a ausência aparece como `-`. Ela foi excluída corretamente; não virou velocidade zero nem substituiu a linha de 10 g/L.
2. As médias principais usam `D156:D160` e `D162` para EM42, e `H156:H160` e `H162` para EM42 ΔΔ. Confundir essas colunas com as de E. coli ou dos mutantes oprB produziria uma curva diferente.
3. Fórmulas compartilhadas do Excel podem ter o texto da fórmula somente na primeira célula do grupo. Não interpretar as demais como valores brutos sem cálculo. A auditoria usou as réplicas e refez média/DP, sem depender apenas do cache.
4. O cálculo explícito de inclinação em `CO13:CR13` é um exemplo de E. coli a 0,1 g/L. Não pertence às duas linhagens modeladas. As seis abscissas em `CO3:CT3` cobrem aproximadamente 3,00 a 4,25 h; `CO4:CT7` contém OD das quatro réplicas e `CO8:CT11`, seus logaritmos.
5. As quatro inclinações desse exemplo foram reproduzidas independentemente. Concordam com as células de fórmula em tolerância de 10⁻¹² e com os valores arredondados `B145:E145`. Isso verifica o exemplo mostrado pelos autores, não todas as reconstruções de μ.
6. Os coeficientes da Tabela S7 do artigo não integram os 48 valores experimentais usados no extrato. Se forem empregados depois para desenhar uma curva publicada, devem aparecer como previsão separada, não como dados adicionais nem reajuste próprio.

## Uso permitido na redação

A fonte é um estudo novo em relação às bases anteriormente utilizadas no TCC. Ela permite uma aplicação adicional com observações de origem independente e incertezas entre réplicas disponíveis. Como as escolhas de linhagens e a modelagem usam informação sobre o estudo, não se trata de teste cego absoluto. Como os modelos são reajustados na própria nova série, também não é transferência de uma única equação aprendida em fenol para glicose.

Há seis concentrações por linhagem, não 24 níveis independentes. Na avaliação deixe-uma-concentração-de-fora, retirar a concentração inteira é indispensável. As duas linhagens não devem ser unidas em uma curva. O desvio-padrão é descritivo nesta rodada, sem introdução retrospectiva de pesos experimentais.

## Reprodução da auditoria

O script `editorial/auditar_fonte_glicose.py` usa apenas o XML original, operações aritméticas, logaritmos e o extrato preparado. Não importa as rotinas usadas na extração e na modelagem e não calcula erros de modelos cinéticos. O resultado completo está em `editorial/AUDITORIA_FONTE_GLICOSE.json`, com o hash do extrato conferido.

Nenhuma célula do XLSX foi alterada ou exportada, e nenhum ajuste PySR/clássico foi realizado nesta auditoria.

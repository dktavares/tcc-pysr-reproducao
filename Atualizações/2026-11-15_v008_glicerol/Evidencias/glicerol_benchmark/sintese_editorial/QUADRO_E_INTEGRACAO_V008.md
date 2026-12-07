# Glicerol comercial: síntese editorial para a v008

**Estado em 15/11/2026:** esta é uma consolidação editorial das saídas congeladas. O [registro da conferência computacional](../auditoria/ADENDO_AUDITORIA.md) confirmou seleções, previsões e métricas, mas manteve status geral **FALHOU** por uma transcrição textual não fiel entre 374 candidatas: `loo_05/semente_42`, índice 8, inadmissível e não selecionada. As expressões **selecionadas** dos exemplos abaixo conferiram com as árvores brutas; não afirmar fidelidade de todas as transcrições originais. A síntese mantém essa ressalva; a verificação das expressões selecionadas não atesta a fidelidade da exportação de todas as candidatas. Fonte adicional: Sadhukhan, Villa e Sarkar (2016), DOI 10.1016/j.btre.2016.03.008, linha *Commercial (lab grade)* da Tabela 1. São **nove velocidades específicas derivadas e arredondadas**, com nove concentrações inteiras de 10 a 300 g/L e sem dispersão identificada para a série. O teste não é cego, não estima mecanismo de inibição e não isola o glicerol como única fonte assimilável, pois o meio também continha extrato de levedura e peptona.

## Erro reservado

Cada procedimento foi ajustado a oito concentrações e previu a nona. RMSE e MAE estão em h⁻¹; as sete reservas internas e as duas extremas são diagnósticos, não substituem as nove reservas. **Os braços A (triagem 0–315 g/L) e B (triagem local) têm exatamente os mesmos números em todas as células abaixo**; não são duas validações independentes. “PySR mediana” resume três erros agregados por semente, não uma equação.

| Procedimento — ambos os braços A/B | RMSE 9 | MAE 9 | RMSE 7 internas | MAE 7 internas | RMSE 2 extremas | MAE 2 extremas |
|---|---:|---:|---:|---:|---:|---:|
| Monod | 0,01135 | 0,00897 | 0,01016 | 0,00733 | 0,01478 | 0,01472 |
| Haldane–Andrews | 0,00523 | 0,00437 | 0,00508 | 0,00429 | 0,00572 | 0,00466 |
| Aiba–Edward | 0,00435 | 0,00376 | 0,00429 | 0,00357 | 0,00454 | 0,00444 |
| Luong | 0,00565 | 0,00454 | 0,00432 | 0,00350 | 0,00884 | 0,00821 |
| Média do treino | 0,01112 | 0,00936 | 0,01031 | 0,00821 | 0,01356 | 0,01337 |
| Interpolação, extremos constantes | 0,00581 | 0,00501 | 0,00538 | 0,00487 | 0,00711 | 0,00550 |
| PySR, semente 42 | 0,00537 | 0,00475 | 0,00448 | 0,00392 | 0,00771 | 0,00768 |
| PySR, semente 43 | 0,00584 | 0,00536 | 0,00536 | 0,00482 | 0,00726 | 0,00725 |
| PySR, semente 44 | 0,00592 | 0,00518 | 0,00483 | 0,00417 | 0,00873 | 0,00872 |
| **PySR, mediana das sementes** | **0,00584** | **0,00518** | **0,00483** | **0,00417** | **0,00771** | **0,00768** |

Faixa do RMSE PySR nas nove reservas: **0,00537–0,00592 h⁻¹**; faixa do MAE: **0,00475–0,00536 h⁻¹**. Em ambas as triagens, Aiba teve menor RMSE/MAE total que as três sementes PySR e menor RMSE nas reservas internas e extremas que a mediana PySR. A mediana PySR (0,00584) ficou numericamente próxima da interpolação (0,00581), sem teste que estabeleça equivalência. Não ordenar fontes de artigos distintos por RMSE absoluto nem tratar as três sementes ou nove divisões sobrepostas como ensaios biológicos independentes.

## O que a ablação efetivamente mostrou

As **27/27 seleções PySR** e os **36/36 pares de seleções clássicas** (72 seleções nos dois braços) permaneceram iguais entre A e B: **zero mudanças**. Entre 374 candidatas PySR e 576 tentativas clássicas, **zero classificações de admissibilidade** mudaram com o fim da malha; as previsões reservadas são idênticas. Assim, esta ablação não demonstrou benefício nem prejuízo da faixa ampliada **neste conjunto**. A coincidência dos dois ramos não prova validade contínua das equações entre os 2001 pontos da malha nem elimina o problema observado anteriormente na extrapolação da glicose.

O contraste de erro reservado com Aiba está sobretudo nas extremidades, não na escolha entre os filtros. Pelo diagnóstico de diferença mediana entre sementes no **erro quadrático por concentração** (PySR menos Aiba), a maior contribuição foi em **10 g/L** (3,96×10⁻⁵ h⁻²), seguida de **300 g/L** (3,74×10⁻⁵ h⁻²). Em 10 g/L, μ observado = 0,025 h⁻¹, Aiba reajustado previu 0,01962 e PySR previu 0,01668; 0,01743; 0,01672 (sementes 42–44). Em 300 g/L, μ observado = 0,029, Aiba previu 0,02550 e PySR 0,02196; 0,02207; 0,01984. Esses são diagnósticos retrospectivos, não critérios usados para selecionar candidatas. A figura `previsoes_reservadas_principal.png` mostra apenas observações e previsões **reservadas** do braço A, sem linhas unindo pontos PySR: suas nove previsões por semente vêm de nove ajustes sobre treinos diferentes, não de uma curva única. Não foram desenhadas barras de erro que a fonte não fornece.

## Estrutura, limites e curva dos autores

As 27 expressões PySR selecionadas no braço principal têm `complexity_g` mediana **8**, intervalo **6–20**. Essa é a complexidade da árvore de `g` antes do fator externo em `μ=xg(x)`, não número de parâmetros identificáveis. A mediana do RMSE de treino dessas 27 execuções é 0,00257 h⁻¹; os treinos têm oito pontos e se sobrepõem. Todos os 36 ajustes clássicos selecionados convergiram; **cinco dos nove Luong** atingiram o limite superior do expoente `n=5` (reservas de 10, 20, 30, 50 e 200 g/L), enquanto Monod, Haldane e Aiba não tiveram parâmetro selecionado no limite pela tolerância registrada. Luong tem quatro parâmetros para oito concentrações de treino; esse diagnóstico não deve ser omitido.

Dois exemplos escolhidos por regra **editorial retrospectiva**, ambos semente 42, mostram estruturas sem atribuir a elas o erro mediano da validação:

- `loo_05`, reserva **interna de 100 g/L** (`x=1`): `μ=x*(-0.015219720461723209 + 0.07665062762861137/(x + 0.19183664611392784))`, `complexity_g=7`, RMSE do treino 0,00231 h⁻¹ e erro absoluto reservado 0,00791 h⁻¹ (previsto 0,04909; observado 0,05700).
- `loo_09`, reserva **extrema de 300 g/L** (`x=3`): `μ=x*(0.4375920182382034/(x**2 + exp(x)/0.3954749482981108 - 2.400445352259218*exp(-8*x)))`, `complexity_g=17`, RMSE do treino 0,00183 h⁻¹ e erro reservado 0,00704 h⁻¹ (previsto 0,02196; observado 0,02900).

Nos exemplos, `x=S/(100 g/L)` é adimensional e μ é expressa em h⁻¹. Não atribuir a primeira equação automaticamente a uma família clássica equivalente por simplificação, nem chamar a segunda de mecanismo identificado. O arquivo `selecoes_A_B.csv` guarda os 27 exemplos efetivamente selecionados e os parâmetros/flags dos clássicos, sem misturar complexidade de árvore com número de coeficientes.

Os coeficientes **publicados** da Tabela 2 foram usados apenas para reproduzir curvas com os **nove pontos completos**, fora do teste LOO. O RMSE relativo próprio `(previsto−observado)/observado`, adimensional, foi 0,08107 para Aiba, 0,09985 para Haldane e 0,24835 para Monod; o artigo imprime 0,081, 0,100 e 0,244, respectivamente. Aiba e Haldane arredondam aos números impressos, Monod não coincide exatamente com os coeficientes exibidos. Isso é compatível com arredondamento/procedimento não totalmente explicitado, sem autorizar ajustá-los para forçar coincidência. Os RMSE **absolutos próprios no conjunto completo** foram 0,00279, 0,00335 e 0,00898 h⁻¹, respectivamente. Nem a métrica relativa publicada nem esses erros de ajuste completo são comparadores em holdout para o PySR ou para os clássicos reajustados.

**Sugestão de integração ao texto:** “No conjunto adicional de glicerol comercial, a comparação deixe-uma-concentração-de-fora favoreceu numericamente a forma Aiba–Edward reajustada (RMSE 0,00435 h⁻¹), enquanto a mediana PySR foi 0,00584 h⁻¹ nas três sementes. As duas regras de triagem de domínio selecionaram exatamente as mesmas expressões e ajustes neste conjunto. O resultado reforça que a utilidade de uma equação depende dos pontos reservados, da seleção e do domínio avaliado; não estabelece superioridade geral, mecanismo de inibição nem validade operacional. A série contém apenas nove taxas tabeladas, sem dispersão identificada, e o meio possui componentes orgânicos além do glicerol.” **Se integrado, acompanhar com a ressalva documental do adendo de auditoria; o status do conjunto de transcrições não é aprovação integral.**

Rastreabilidade: `consolidar_editorial.py` recalculou as métricas a partir das previsões por divisão/semente e conferiu-as com `resultados/sintese/resumo.json`, sem chamar PySR. `conferencia_editorial.json` guarda hashes dos sete insumos congelados e dos 36 arquivos de ajustes, contagens e diagnósticos. Os CSVs são tabelas planas intermediárias: uma linha por métrica, seleção ou previsão, com unidades nos cabeçalhos. A consolidação não alterou fonte, protocolo, gate, runner, resultados congelados ou manuscrito.

# Comparação com dados de glicose

Fonte: Popelářová et al. (2026), DOI 10.1111/1751-7915.70406; planilha original, aba Supp. Fig. S2.
São seis concentrações e quatro réplicas por concentração em cada linhagem. O alvo é a média das taxas de crescimento tabuladas pelos autores. Cada divisão retira uma concentração inteira, com todas as suas réplicas; ajusta-se às cinco restantes. Não se seleciona por erro reservado.
O RMSE e o MAE agregam seis previsões reservadas por procedimento. Para o PySR, apresentam-se a mediana dos três erros agregados por semente e sua faixa, sem escolher a melhor semente. Todos os erros estão em h⁻¹.

## EM42

| Procedimento | RMSE em h⁻¹ | MAE em h⁻¹ | Divisões com limite atingido |
|---|---:|---:|---:|
| Monod | 0.06164 | 0.04117 | 0 |
| Haldane | 0.17555 | 0.11562 | 5 |
| Aiba | 0.22211 | 0.13624 | 5 |
| Luong | 0.38585 | 0.20161 | 6 |
| Interpolação | 0.11547 | 0.10392 | Não se aplica |
| Média | 0.17731 | 0.14570 | Não se aplica |
| PySR, mediana das três sementes | 1.721e+09 | 7.026e+08 | Não se aplica |

Faixa dos RMSE PySR: 0.42405 a 4.561e+41 h⁻¹. Construir um ranking universal entre artigos a partir desses erros não é apropriado.

### Retiradas internas e dos extremos

Diagnóstico previsto no protocolo, sem substituir o resultado principal das seis retiradas. As quatro retiradas internas correspondem a 0,25; 0,5; 1 e 2 g/L. As duas externas retiram 0,1 ou 10 g/L.

| Procedimento | RMSE interno | MAE interno | RMSE extremos | MAE extremos |
|---|---:|---:|---:|---:|
| Monod | 0.07537 | 0.05883 | 0.00587 | 0.00585 |
| Haldane | 0.07857 | 0.06514 | 0.28303 | 0.21657 |
| Aiba | 0.07906 | 0.06550 | 0.36809 | 0.27771 |
| Luong | 0.08759 | 0.06898 | 0.65673 | 0.46687 |
| Interpolação | 0.10075 | 0.08894 | 0.14035 | 0.13387 |
| Média | 0.11934 | 0.09675 | 0.25657 | 0.24360 |
| PySR, semente 42 | 0.31592 | 0.19797 | 2.981e+09 | 2.108e+09 |
| PySR, semente 43 | 0.13759 | 0.11453 | 7.899e+41 | 5.586e+41 |
| PySR, semente 44 | 0.21525 | 0.17938 | 0.66843 | 0.55336 |
| PySR, mediana das três sementes | 0.21525 | 0.17938 | 2.981e+09 | 2.108e+09 |

## EM42 Δgcd ΔhexR

| Procedimento | RMSE em h⁻¹ | MAE em h⁻¹ | Divisões com limite atingido |
|---|---:|---:|---:|
| Monod | 0.09522 | 0.07941 | 1 |
| Haldane | 0.10185 | 0.07445 | 0 |
| Aiba | 0.13511 | 0.09109 | 0 |
| Luong | 0.14572 | 0.09624 | 6 |
| Interpolação | 0.08141 | 0.06381 | Não se aplica |
| Média | 0.08822 | 0.07163 | Não se aplica |
| PySR, mediana das três sementes | 0.04192 | 0.02847 | Não se aplica |

Faixa dos RMSE PySR: 0.02453 a 0.09298 h⁻¹. Construir um ranking universal entre artigos a partir desses erros não é apropriado.

### Retiradas internas e dos extremos

Diagnóstico previsto no protocolo, sem substituir o resultado principal das seis retiradas. As quatro retiradas internas correspondem a 0,25; 0,5; 1 e 2 g/L. As duas externas retiram 0,1 ou 10 g/L.

| Procedimento | RMSE interno | MAE interno | RMSE extremos | MAE extremos |
|---|---:|---:|---:|---:|
| Monod | 0.04948 | 0.04578 | 0.14934 | 0.14668 |
| Haldane | 0.03733 | 0.03135 | 0.16832 | 0.16065 |
| Aiba | 0.03890 | 0.03299 | 0.22746 | 0.20730 |
| Luong | 0.03941 | 0.03348 | 0.24615 | 0.22178 |
| Interpolação | 0.04785 | 0.03959 | 0.12371 | 0.11225 |
| Média | 0.06002 | 0.05373 | 0.12705 | 0.10745 |
| PySR, semente 42 | 0.01805 | 0.01336 | 0.03396 | 0.02921 |
| PySR, semente 43 | 0.00879 | 0.00742 | 0.07154 | 0.07057 |
| PySR, semente 44 | 0.03731 | 0.01956 | 0.15216 | 0.14871 |
| PySR, mediana das três sementes | 0.01805 | 0.01336 | 0.07154 | 0.07057 |

## Diagnóstico da extrapolação em 10 g/L

Quando 10 g/L é reservado, a maior concentração do treinamento é 2 g/L e a malha de admissibilidade termina em 2,1 g/L. Ela não verifica o ponto de 10 g/L. Uma expressão pode ser finita, positiva e limitada nessa malha e explodir além dela. Isso é uma falha de generalização do procedimento, não falha de execução. Nenhuma previsão foi removida, truncada ou usada para reescolher a expressão.

| Linhagem | Semente | μ observado em h⁻¹ | μ previsto em h⁻¹ | Velocidade negativa | Magnitude acima do limite do treino |
|---|---:|---:|---:|---|---|
| EM42 | 42 | 0.92875 | -4.216e+09 | Sim | Sim |
| EM42 | 43 | 0.92875 | -1.117e+42 | Sim | Sim |
| EM42 | 44 | 0.92875 | 0.00043 | Não | Não |
| EM42_deltaDelta | 42 | 0.50750 | 0.46096 | Não | Não |
| EM42_deltaDelta | 43 | 0.50750 | 0.44866 | Não | Não |
| EM42_deltaDelta | 44 | 0.50750 | 0.32657 | Não | Não |

Expressões selecionadas nas três retiradas de 10 g/L em EM42. A variável x = S/(1 g/L) é adimensional. As expressões e suas sementes foram mantidas exatamente como registradas:

- Semente 42: `x*(x**x*(-0.04215604902199775) + (x - 1*(-0.011123745437373019))**(-0.7605692004521342))`; previsão em 10 g/L = -4.216e+09 h⁻¹.
- Semente 43: `x*(-(0.6745581061037161 - (-0.0041558377837592805)*exp(x**2)) + exp(0.6251579452667279/(x - 1*(-0.2520036224327536))))`; previsão em 10 g/L = -1.117e+42 h⁻¹.
- Semente 44: `x*(0.2626488071776041**x*((x - 1*(-0.7748049262311543))*exp(exp(0.06763532651535452**x)) - 1.5113525608121847))`; previsão em 10 g/L = 0.00043 h⁻¹.

## Limites e rastreabilidade

Os seis níveis de concentração, e não as 24 réplicas, definem a cobertura cinética. As divisões se sobrepõem, não são réplicas independentes. Luong tem quatro coeficientes para cinco médias de treinamento e permanece complementar. Não foi usado AICc nesta rodada.
As taxas dos autores são derivadas e arredondadas, não leituras brutas de OD. Médias e desvios-padrão foram recalculados das taxas individuais; apenas o exemplo explícito de ajuste log-linear de E. coli foi reproduzido, sem selecionar novas janelas temporais para essas linhagens.
Execuções conferidas: 36 buscas PySR e 48 ajustes clássicos. Falhas de execução: 0 e 0, respectivamente. Falhas adicionais de finitude nas previsões PySR: 0. Previsões reservadas negativas do PySR: 2; são valores finitos, mas fisicamente inadequados. Diferença máxima do recálculo de previsões: 7.772e-16; de métricas: 2.220e-16.
Os filtros de finitude, sinal e amplitude foram aplicados aos dois procedimentos antes da seleção. A malha finita não prova validade contínua, e os orçamentos computacionais não são iguais. Todos os registros e sementes permanecem preservados.

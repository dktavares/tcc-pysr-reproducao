# Caso experimental complementar com o-cresol

Protocolo registrado depois da conferência da fonte e antes de ajustes ou buscas desse caso. Trata-se de uma avaliação retrospectiva; a figura completa já foi examinada.

Fonte primária: Kaymaz, Babaoğlu e Pazarlioglu (2012), DOI 10.2225/vol15-issue1-fulltext-4. PDF https://www.scielo.cl/pdf/ejb/v15n1/a03.pdf, Figura 5, página 6. A Tabela 1 de parâmetros está na página 7. Organismo: Pseudomonas putida DSM 548 (pJP4). São cultivos em batelada com o-cresol como fonte de carbono, meio mineral, 28 °C e 150 rpm. As velocidades foram estimadas pelos autores a partir das fases exponenciais de crescimento. Não são séries temporais brutas.

A figura é rasterizada. Foram extraídos os seis losangos laranja, sem usar uma curva ajustada. A imagem original tem 521 × 299 pixels. A calibração usa (57,249) para (S0=0, μ=0), x=505 para S0=600 mg/L e y=9 para μ=0,3 h⁻¹. As concentrações permanecem como coordenadas calibradas, sem arredondar para valores nominais. A escala de três pixels verticais equivale a 0,00375 h⁻¹; isso não é um desvio experimental. Réplicas e desvios de μ não foram identificados e não são inventados.

Os parâmetros publicados de Haldane são μm=0,519 h⁻¹, Ks=223,84 mg/L e Ki=130,883 mg/L. Seu máximo global é aproximadamente 0,144 h⁻¹, abaixo de vários marcadores. Não haverá correção arbitrária de escala ou troca de parâmetros. A reprodução dessa curva é um diagnóstico separado, não uma referência numérica confirmada nem um ajuste nas mesmas divisões.

Avaliação: seis divisões deixe-um-de-fora, cinco pontos de treinamento em cada uma. A transformação é x=S0/(100 mg/L) e a velocidade permanece numericamente em h⁻¹. Monod, Haldane, Aiba e Luong serão reajustados ao mesmo treinamento pelo procedimento de 16 inicializações do benchmark. Ajustes com parâmetros em limite serão identificados. Média e interpolação linear com extensão plana são referências simples.

PySR: biblioteca ampliada, 80 iterações, 12 populações, maxsize 25 de g, precisão 64 bits, sementes 42, 43 e 44, modo guiado μ=xg(x), pesos (x/max(x_treino))². Seleção por treinamento e score, após a mesma triagem numérica posterior do benchmark. Total: 18 buscas PySR e 24 ajustes clássicos. Os seis pontos nunca serão usados para ajustar uma equação e avaliá-la como se fossem reservados.

Registram-se erros por semente e ponto. O resumo usa RMSE das seis previsões fora do ajuste por semente e a mediana desses três RMSE, mantendo separado o erro das previsões medianas por concentração. Previsões negativas ou não finitas fora do domínio verificado não serão corrigidas nem usadas para selecionar outra equação. Se houver falha preditiva, ela será reportada sem produzir uma mediana de três RMSE completos inexistentes.

Os resultados só sustentam uma análise complementar do procedimento em outro substrato, sem confirmar mecanismo, parâmetros biológicos ou superioridade universal. A inconsistência dos coeficientes publicados e a digitalização são limitações centrais. O arquivo de dados, a extração, o PDF e os códigos serão identificados por hash antes das buscas.

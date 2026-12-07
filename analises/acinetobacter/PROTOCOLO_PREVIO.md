# Protocolo fixado antes das novas buscas

## Finalidade

Completar a avaliação do procedimento PySR do TCC sem escolher dados, sementes ou equações por desempenho favorável. Os resultados antigos permanecem arquivados. Esta rodada não é cega: os conjuntos publicados e seus limites já foram examinados.

## Comparação simétrica em Acinetobacter

- Fonte numérica: Tabela 2 de Szilveszter et al. (2023), os mesmos nove pontos do TCC, sem nova digitalização ou alteração.
- Concentrações (mg/L): 100, 200, 300, 400, 500, 600, 700, 800, 1000.
- Velocidades (h⁻¹): 0,12; 0,15; 0,15; 0,12; 0,11; 0,10; 0,08; 0,08; 0,07.
- Todas as 36 combinações de dois pontos reservados; sete observações de treinamento por divisão.
- PySR: três sementes predefinidas 42, 43 e 44 por divisão, total de 108 buscas, 80 iterações, 25 populações, complexidade máxima 20, operadores +, −, ×, ÷ e square, modo guiado μ=Sg(S), alvo μ/S e pesos (S/max(S_treino))². Execução serial determinística.
- Mesma rotina congelada usada no teste de Aisami, SHA-256 `8a9b6fb1af10e12bfac241040e49aca4293663ff38e49024a8163ff9d4275af2`.
- Triagem original preservada: finitude, não negatividade com tolerância 10⁻⁸, ausência de polos racionais reais e limite de pico max(2 max(μ_treino), max(μ_treino)+0,05) em uma malha linear/logarítmica entre 0 e 1,05 max(S_treino).
- Seleção: candidatas admissíveis, perda até 1,5 vezes a menor perda admissível, maior score original. Nenhum ponto reservado participa da seleção.
- Referências reajustadas: Monod, Haldane, Aiba, Yano e Edwards; mínimos quadrados, uma inicialização base e 35 aleatórias, semente 42, limites e escala derivados somente do treinamento, conforme a rotina congelada.
- Para cada curva clássica, registrar os mesmos diagnósticos numéricos de faixa e pico. Não apagar silenciosamente resultados com alerta.
- Relatar RMSE e MAE reservados, resultados de todas as sementes e falhas. Para comparar por divisão, usar a mediana dos três RMSE PySR, não a melhor semente.
- Síntese: mediana e intervalo interquartil dos RMSE por divisão, RMSE agregado dos 72 resíduos reservados por modelo/semente, contagem descritiva das divisões em que a mediana PySR tem erro menor que cada referência. Não chamar 72 de tamanho amostral experimental, não calcular teste de significância com as divisões como réplicas independentes.

## Controles sintéticos adicionais

- Três geradores: Monod μm=0,4 h⁻¹, Ks=50 mg/L; Haldane μm=0,4 h⁻¹, Ks=50 mg/L, Ki=500 mg/L; fator literal de Luong μm=0,4 h⁻¹, Ks=50 mg/L, Sm=2000 mg/L, n=1,8.
- Concentrações positivas fixas: 5, 10, 20, 40, 60, 80, 100, 150, 200, 300, 400, 600, 800, 1000, 1200, 1400, 1600 e 1800 mg/L.
- Reservar 20, 80, 300, 800 e 1400 mg/L; as 13 concentrações restantes treinam o PySR.
- Duas condições: sem ruído e ruído normal aditivo com desvio padrão igual a 2% da maior velocidade verdadeira na malha. Realização única por gerador com semente 20261020 mais o índice do gerador. Sem clipping de valores ou previsões.
- Três sementes PySR 42–44 em cada condição, mesmo orçamento e triagem do experimento publicado, total de 18 buscas.
- Calcular erro reservado contra a curva verdadeira e também contra as observações perturbadas. Os pontos sintéticos não são medições de literatura.
- Recuperação de família: após simplificação racional exata das constantes decimais, Monod exige numerador proporcional a S e denominador de grau um; Haldane, numerador proporcional a S e denominador de grau dois, com parâmetros positivos. Registrar coeficientes e erros relativos, sem confundir pequeno RMSE com recuperação da estrutura.
- O gerador com potência 1,8 não pertence à biblioteca racional usada: avaliar aproximação, não exigir recuperação exata da expressão. Não alterar os operadores depois de ver os resultados.

## Integridade e interrupções

Salvar dados, configuração, hashes, versões, duração, curvas selecionadas, métricas e candidatas de cada busca. Uma execução incompleta fica identificada como incompleta; não extrapolar seu resultado para o lote. Usar o ambiente científico já instalado, offline, sem instalar nem atualizar pacotes.

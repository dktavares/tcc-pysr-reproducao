# Sensibilidade à precisão impressa da nova tabela

Análise complementar definida antes de ler os resultados leave-one-out de Rhodococcus. Não muda as buscas principais, seus dados, perdas ou seleção.

A linha de μ na Tabela 7 tem três casas decimais. Examinar um cenário convencional de arredondamento com perturbações uniformes independentes entre −0,0005 e +0,0005 h⁻¹ para cada um dos seis valores positivos. Esse intervalo é uma hipótese de sensibilidade à impressão, não um desvio padrão biológico fornecido pelo artigo.

Gerar 2000 cenários com semente 20261021. Usar as previsões leave-one-out já arquivadas de cada modelo clássico e a mediana das três previsões PySR em cada concentração. Não refazer o treinamento nem selecionar uma nova equação. Recalcular RMSE em cada cenário e comparar cada variante PySR com Haldane, referência escolhida antes de examinar a ordenação.

Relatar a faixa dos RMSE e a proporção de cenários em que cada variante tem erro inferior ao de Haldane. Essa proporção não é probabilidade de superioridade, valor-p ou intervalo de confiança. O procedimento varia apenas os valores usados como referência na avaliação: não propaga o efeito do arredondamento no treinamento, não substitui réplicas e não altera as conclusões da rodada principal.

Registrar o hash deste protocolo na síntese. Se faltarem previsões em alguma divisão ou semente, não calcular a comparação agregada da variante incompleta e registrar a ausência.

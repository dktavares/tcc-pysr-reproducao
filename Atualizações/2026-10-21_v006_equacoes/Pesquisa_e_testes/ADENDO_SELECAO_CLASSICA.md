# Comparador clássico selecionado sem conhecer a equação geradora

Adendo de análise registrado durante a execução, antes de inspecionar os erros de teste ou as equações encontradas nesta rodada. Não modifica o protocolo, os dados, as buscas PySR nem os ajustes em andamento. A comparação principal com a família geradora permanece identificada como referência de estrutura conhecida.

Acrescenta-se um comparador secundário para os controles com oito ou 24 observações: escolher entre os quatro modelos clássicos ajustados utilizando apenas os resíduos de treinamento e o AICc. A escolha não recebe o nome do gerador nem os valores da malha de teste. Isso distingue uma referência com estrutura conhecida de um procedimento que também precisa escolher uma família.

Critério: AICc = n ln(SSE/n) + 2k + 2k(k+1)/(n−k−1), k = p+1, sendo p o número de coeficientes cinéticos e um parâmetro adicional a variância residual. Usa-se max(SSE,10⁻³⁰) somente no logaritmo, para evitar log(0) no controle sem ruído. Escolhe-se o menor AICc; em empate numérico de 10⁻¹⁰, o menor p e depois a ordem Monod, Haldane, Aiba, Luong. Só são elegíveis ajustes finitos e com n>k+1. Os controles têm n suficiente para todas as quatro famílias. No caso sem ruído, AICc é apenas uma regra operacional de classificação, não evidência probabilística sob um mecanismo aleatório inexistente.

Os erros de teste desse procedimento serão registrados ao lado do modelo de estrutura conhecida e das referências simples. Não se compara o valor de AICc com o score do PySR. O resultado não será escolhido pelo erro de teste. Esse adendo não será aplicado retroativamente às séries experimentais de cinco pontos de treinamento, nas quais o critério poderia excluir modelos por insuficiência de graus de liberdade.

Referência: Hurvich, C. M.; Tsai, C.-L. Regression and time series model selection in small samples. Biometrika, 76(2), 297–307, 1989. DOI 10.1093/biomet/76.2.297. A formulação usa a verossimilhança gaussiana com variância desconhecida; constantes comuns entre modelos do mesmo conjunto são omitidas. Sua adoção aqui é secundária e exploratória.

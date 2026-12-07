# Roteiro de fechamento dos capítulos finais

Plano editorial em 14/11/2026, baseado na v006 e nas correções do orientador. Não registra novos testes nem altera o TCC. A v006 já possui capítulo de resultados, discussão integrada e conclusão; a tarefa é consolidar e revisar, não começar esses capítulos do zero.

## Pergunta que organiza o fechamento

Como o procedimento de regressão simbólica com PySR se compara a modelos cinéticos de estrutura fixa ajustados por mínimos quadrados quanto à previsão, à forma das curvas e à estabilidade das equações nos casos estudados?

Mínimos quadrados é o critério de estimação dos coeficientes de uma equação escolhida, não uma equação cinética concorrente. O quadro deve separar modelo, procedimento de ajuste e avaliação. A busca PySR também ajusta constantes e usa perda quadrática nos protocolos existentes; não cabe descrevê-la como uma alternativa que dispensa ajuste numérico.

## Organização do capítulo 6

### Abertura com a comparação

Manter a procedência dos dados e acrescentar um quadro curto no início ou na discussão integrada. Cada linha deve identificar conjunto e protocolo, seguido de resultados dos procedimentos avaliados nas mesmas divisões. Não misturar num mesmo ranking o RMSE de duas observações reservadas, uma mediana sobre 36 divisões e o erro de previsões medianas ponto a ponto.

Usar dois níveis de síntese:

1. Um quadro metodológico curto: equação de estrutura fixa + mínimos quadrados; PySR + seleção de expressão; referências simples. Indicar o que é procurado, hipóteses impostas e resultado produzido.
2. Um quadro de desempenho por conjunto: protocolo e número de pontos; RMSE de avaliação dos clássicos e do PySR; referência simples; observação sobre limites e instabilidade. Se necessário, dividir em dois quadros legíveis, sem reduzir fonte para encaixar tudo.

As tabelas completas por caso e os registros de todas as sementes continuam disponíveis. A síntese não deve selecionar apenas a melhor semente ou o modelo mais favorável depois de examinar o erro de avaliação.

### Controles com equações conhecidas

Preservar a seção 6.2. Destacar o que os controles conseguem testar: representação, erro fora do ajuste e seleção. Explicar a vantagem informacional dos modelos clássicos quando a família geradora pertence à lista de candidatos. Não chamar aproximação numérica de recuperação algébrica.

### Caso principal e aplicações complementares

Conservar Acinetobacter como comparação principal existente, pelos nove valores tabelados e pelas divisões comuns já executadas. Os casos digitalizados e Bacillus devem ter peso proporcional à qualidade da fonte. O novo conjunto só entra como comparação adicional após conferir dados, unidades, réplicas e definição de velocidade. Cada microrganismo/linhagem permanece separado.

Se não for possível concluir e conferir uma base nova até o prazo de congelamento, escrever explicitamente que ela foi triada e não testada; não usar uma pesquisa bibliográfica como nova validação.

### Discussão integrada

Na seção 6.8, responder quatro perguntas com referência aos quadros e gráficos:

- Onde as previsões PySR foram competitivas e onde não foram?
- A equação selecionada preserva comportamento admissível na faixa avaliada? Houve extrapolações inadequadas?
- Quanto o resultado variou entre sementes e configurações?
- A flexibilidade de buscar a estrutura trouxe ganho verificável ou acrescentou complexidade sem melhorar a previsão?

Explicar o diagnóstico de Monod como problema de seleção, sem apresentar uma regra de seleção nova como validada se ela não tiver protocolo prospectivo e teste independente. Não atribuir toda a diferença à biblioteca de operadores quando normalização, populações e precisão também mudaram entre etapas.

## Organização da conclusão

Revisar o capítulo 7 somente depois de congelar os resultados. Ele deve conter poucos parágrafos:

1. Resposta direta à pergunta, limitada aos dados e às configurações utilizadas.
2. Evidências centrais do quadro comparativo, incluindo resultados desfavoráveis ao PySR. Distinguir capacidade de aproximar de superioridade de previsão e de identificação biológica.
3. Contribuição prática: procedimento documentado de comparação e seleção, limites detectados e arquivos reprodutíveis.
4. Limitações e um próximo passo específico. Não abrir uma nova agenda extensa nem prometer superioridade futura.

O novo conjunto, se concluído, pode alterar o alcance da conclusão. A ausência de um novo teste não invalida automaticamente os existentes, mas preserva as limitações já declaradas.

## Sequência até segunda-feira 16 de novembro

| Momento | Entrega | Condição para avançar |
|---|---|---|
| Sábado 14/11 | Mapa de correções, quadro com registros existentes e triagem de uma base nova | Fonte acessível, observações identificadas e protocolo fixado antes das buscas novas |
| Domingo 15/11, primeira etapa | Executar e conferir a rodada nova, se a base passar na triagem | Mesmas divisões para os procedimentos, todas as sementes e falhas preservadas |
| Domingo 15/11, etapa final | Congelar resultados e integrar quadro, discussão, conclusão e correções | Nenhum número sem vínculo com registro; nenhum teste incompleto descrito como concluído |
| Segunda 16/11 | Verificação final e entrega de uma única versão | Referências, numeração, símbolos, figuras, sumário quando aplicável e todas as páginas conferidas |

Este cronograma é uma recomendação de execução, não agendamento automático. Antecipar a revisão visual é preferível a acrescentar outra base na última hora.

## Critério de encerramento editorial

O texto está pronto para a próxima entrega quando os comentários têm resposta verificável, os quadros permitem comparar métodos no mesmo protocolo, a discussão não excede as evidências e a versão final foi inspecionada visualmente. Não é necessário que o PySR vença para concluir o trabalho.

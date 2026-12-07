# Protocolo da comparação de equações cinéticas

Registrado antes da rodada principal de 21/10/2026. O foco é o procedimento de regressão simbólica com PySR em comparação com equações cinéticas de estrutura fixa. Fenol é uma aplicação, não o objeto exclusivo. Esta etapa não faz planejamento de novos ensaios nem experimentos de bancada.

## Controles conhecidos

Usam-se variáveis de cálculo adimensionais x e v. Os geradores são Monod, v=0,8x/(0,4+x); Haldane, v=1,2x/(0,4+x+x²/1,5); Aiba, v=1,2x exp(−x/1,5)/(0,4+x); Luong original, v=1,2x(1−x/6)^1,8/(0,4+x). Os números são escolhas de controle, não parâmetros medidos de organismos.

Cada gerador tem sete configurações, com sementes de busca 42, 43 e 44:

1. Referência: 24 pontos, sem ruído, cobertura 0,05 a 5, 80 iterações, biblioteca ampliada.
2. Poucos dados: oito pontos que são um subconjunto fixo dos 24 da referência.
3. Ruído: 24 pontos, ruído normal aditivo com desvio de 2% do pico verdadeiro.
4. Sem baixa concentração: 24 pontos entre 1,5 e 5, sem ruído.
5. Condição combinada: oito pontos entre 1,5 e 5 e ruído de 2% do pico verdadeiro.
6. Orçamento maior: mesmos dados da referência, com 320 iterações.
7. Biblioteca restrita: mesmos dados da referência, 80 iterações, somente operações racionais.

Total: 4 × 7 × 3 = 84 buscas PySR. As alterações isoladas são comparadas com a referência; a condição combinada é um teste de estresse, não um desenho fatorial completo. Nas condições ruidosas, cada semente é pareada com uma realização independente do ruído, reutilizada quando o desenho permitir; sua variação mistura ruído dos dados e inicialização da busca. Não há teste de significância com apenas três execuções.

## Procedimento PySR

Mantém-se o modo guiado v=xg(x), alvo v/x e pesos (x/max(x_treino))², que tornam a perda proporcional ao erro quadrático em v. Isso introduz a hipótese de origem nula quando g é finita; não é descoberta livre dessa condição nem uma imposição de inibição.

Biblioteca ampliada: +, −, ×, ÷, potência e exp, mais square. Para potência, a base tem complexidade máxima dez e o expoente complexidade máxima um; esse expoente pode ser constante ou variável. Para exp, o argumento tem complexidade máxima dez. A biblioteca contém representações dos quatro geradores no domínio avaliado, inclusive o expoente não inteiro de Luong. A biblioteca restrita usa +, −, ×, ÷ e square: ela pode aproximar Aiba e Luong, mas não exige recuperação estrutural exata dessas famílias.

Configuração: 12 populações, maxsize 25 de g, precisão de 64 bits, execução serial determinística e seleção pelo score original entre candidatas com perda até 1,5 vezes a menor perda admissível. Há triagem posterior de finitude, sinal e amplitude numa malha de 2001 concentrações entre zero e 1,05 max(x_treino). O limite de amplitude é max(2 max(v_treino), max(v_treino)+0,05). A malha não é prova de ausência de polos ou de validade contínua. Não se usa o erro reservado na escolha de candidata.

Não se aplica a função personalizada de restrições durante a evolução: esta rodada examina informação dos dados, biblioteca e orçamento. Os resultados dessa função na v005 permanecem separados. As 12 populações e a normalização mudam em relação às rodadas anteriores; diferenças entre etapas não serão atribuídas a um único fator.

## Modelos clássicos e referências simples

Monod, Haldane, Aiba e Luong são ajustados aos mesmos dados de treino por mínimos quadrados com 16 inicializações, uma genérica e 15 log-uniformes, sem iniciar nos coeficientes verdadeiros. Limites positivos: escala 10⁻⁵ a 10, constantes de concentração 10⁻⁴ a 100; para Luong, Sm acima da maior concentração de treino e até 100, n entre 0,05 e 5. A extensão operacional de Luong é zero a partir de Sm. A solução é escolhida somente pela soma de quadrados de treinamento. Limites atingidos e diagnósticos são registrados, não escondidos.

Os ajustes são reutilizados nas configurações que têm exatamente os mesmos dados, sem contá-los como novos ajustes. Há 60 conjuntos distintos (4 geradores × 5 condições de dados × 3 sementes), com quatro ajustes por conjunto, total de 240 ajustes clássicos. A comparação principal usa o modelo clássico da família geradora com estrutura conhecida, uma vantagem declarada desse controle, e não uma seleção feita pelo erro de teste. Os outros três modelos e as referências simples também ficam nos arquivos.

Referências simples: média do treinamento e interpolação linear com extensão constante pelos extremos fora do treino. Não são interpretadas como leis cinéticas de origem nula.

## Avaliação

Uma malha fixa de 401 pontos intermediários logarítmicos entre 0,05 e 5 é reservada à avaliação e não entra no treinamento nem na seleção. A referência é a função geradora sem ruído. Registram-se RMSE, MAE, RMSE dividido pelo pico verdadeiro na malha, erro dentro e fora da faixa de treinamento, complexidade, diagnóstico de forma e duração.

A recuperação estrutural automática limita-se às famílias racionais Monod e Haldane, por normalização de polinômios com parâmetros positivos. Para Aiba e Luong, o resultado principal é a aproximação e a previsão; um erro baixo não será denominado recuperação exata da família sem uma verificação algébrica adicional.

Custos de PySR e de ajuste clássico são registrados, mas não serão descritos como orçamentos de tempo iguais. Há somente dois níveis de iterações, sem alegar que o maior representa convergência global.

## Integridade

O manifesto registra este protocolo, o código, as versões, todos os dados, os geradores e os desenhos antes das buscas. Nenhuma semente será substituída e nenhuma condição será omitida por resultado desfavorável. Falhas de execução serão preservadas. Testes de integração não contam nas 84 buscas. A rodada só é declarada concluída quando todos os registros forem conferidos.

A busca de um caso experimental além do fenol é uma etapa separada, com conferência de fonte, unidades e definição de velocidade antes de qualquer novo ajuste. Não se misturam dados de organismos diferentes numa mesma curva.

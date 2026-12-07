# Rodada para a reunião de 21 de outubro de 2026

Protocolo preparado antes dos ajustes e das buscas desta rodada. Preservar a v004 e todas as rodadas anteriores. A finalidade é avaliar uma nova série numérica publicada e testar uma mudança explícita na busca do PySR, sem selecionar configurações pelo erro reservado.

## Fontes e casos

1. **Rhodococcus UKMP-5M, Suhaila et al., 2013:** Tabela 7, página 641, PDF público do periódico. A tabela foi conferida visualmente. Seis concentrações positivas: 200, 300, 500, 700, 900 e 1300 mg/L; μ = 0,001; 0,009; 0,011; 0,013; 0,006; 0,002 h⁻¹. O controle S0 = 0 tem μ = 0,003 h⁻¹ e será preservado como diagnóstico, não convertido em zero. O modo guiado não pode usar μ/S em S=0; os seis pontos positivos definem o ajuste. Não se inventa um desvio padrão para μ. O artigo não publica uma curva de Haldane: a comparação será com os valores tabelados e com modelos clássicos reajustados aqui.
2. **Bacillus simplex:** reutilizar exatamente os seis valores digitalizados anteriormente. Manter treinamento em 200, 700, 800 e 1200 mg/L e avaliação em 400 e 1000 mg/L. Esta é uma repetição metodológica de um caso conhecido, não um artigo novo nem uma validação externa.

Em Rhodococcus, fazer seis divisões leave-one-out: cinco pontos treinam e um é avaliado em cada divisão. As divisões compartilham dados e não são experimentos independentes. A concentração reservada mínima ou máxima exige extrapolação relativa ao treinamento. Não usar todos os pontos como treinamento para depois chamar o erro de validação.

## Procedimentos comparados

**PySR com triagem posterior:** cópia congelada da rotina da v004, modo guiado μ=Sg(S), alvo μ/S, pesos (S/max(S_treino))²; operadores +, −, ×, ÷ e square; 80 iterações, 25 populações, maxsize 20 para g; sementes 42, 43 e 44; serial e determinístico. Mantém o filtro completo posterior e o critério de seleção original.

**PySR com restrições durante a busca:** mesmos dados, operadores, orçamento, sementes e parametrização. A função de avaliação calcula a mesma perda ponderada e rejeita também candidatas que violem finitude, sinal ou limite de amplitude em uma malha fixa de 129 concentrações entre 0 e 1,05 max(S_treino). A malha combina 65 pontos lineares e 65 logarítmicos com o extremo compartilhado. O limite superior da velocidade é max(2 max(μ_treino), max(μ_treino)+0,05) h⁻¹; tolerância negativa −10⁻⁸ h⁻¹. Não se impõe um pico de inibição nem a equação de Haldane.

A malha interna não prova admissibilidade em um intervalo contínuo nem detecta todo polo estreito. Por isso, ambas as variantes passam pela mesma triagem posterior: malha linear 5001 + logarítmica 20000 e exame algébrico dos polos racionais no mesmo domínio. A seleção usa somente perdas de treinamento entre candidatas admissíveis: perda até 1,5 vezes a menor admissível e maior score original. Não escolher a melhor semente pelo teste.

**Clássicos:** Monod, Haldane, Aiba, Yano e Edwards, reajustados nos mesmos pontos por mínimos quadrados não lineares e 36 inicializações com semente 42, conforme a rotina congelada. Registrar limites de parâmetros e aplicar o mesmo diagnóstico de domínio/amplitude às previsões, sem ocultar ajustes desfavoráveis ou eliminar resultados depois de observar seu erro. Os filtros da busca evolutiva e as parametrizações clássicas não são o mesmo algoritmo de otimização; comparar erro e admissibilidade separadamente.

## Quantidade e apresentação

- Rhodococcus: 6 divisões × 2 variantes × 3 sementes = 36 buscas PySR e 30 ajustes clássicos.
- Bacillus: 1 divisão × 2 variantes × 3 sementes = 6 buscas PySR e 5 ajustes clássicos.
- Total principal previsto: **42 buscas PySR e 35 ajustes clássicos**, cada ajuste clássico com 36 inicializações. Testes técnicos de integração, se necessários, ficam em pasta separada e não entram nessa contagem.

Em Rhodococcus, relatar RMSE e MAE das seis previsões fora do ajuste; para PySR, apresentar cada semente e a mediana das três previsões por concentração. Essa mediana não é uma única equação. Registrar taxa de falhas, admissibilidade e extremos, sem atribuir erro zero a falhas. Apresentar a distribuição entre sementes, não apenas a mais favorável. Não realizar teste de significância com seis divisões sobrepostas.

Os protocolos e dados são novos registros; o caso Bacillus e a nova variante foram escolhidos após conhecer os resultados anteriores. Não chamar a comparação de cega ou comprovação de superioridade geral. A finalidade da mudança é testar a hipótese de que incorporar a triagem na busca preserva alternativas viáveis que poderiam não sobreviver à frente arquivada.

## Verificação e rastreabilidade

Antes das buscas principais, registrar hashes do protocolo, da rotina congelada, do executor, do PDF e do JSON transcrito, além das versões. Verificar tecnicamente a função objetivo em expressões conhecidas e testar a integração com poucas iterações, sem interpretar esse teste como resultado científico. Toda execução principal salva equação, candidatas, previsões, treinamento/avaliação, alertas, semente e duração. Recalcular as métricas a partir dos arquivos salvos antes de escrever conclusões.

Se o artigo não sustentar um tipo de dado ou se uma variante falhar, registrar a limitação. Para incluir outra série, conferir a fonte e registrar um protocolo separado.

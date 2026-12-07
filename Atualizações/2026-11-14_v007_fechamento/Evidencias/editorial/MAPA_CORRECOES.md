# Mapa das correções do orientador

**Registro histórico da auditoria da v006.** As situações "pendente" abaixo descrevem essa versão, antes da integração. Os pedidos foram incorporados na v007; ver `FECHAMENTO_CORRECOES_v007.md` e o relatório da entrega. O mapa original foi mantido para rastreabilidade.

Conferência em 14/11/2026. O PDF contém 16 páginas e 27 anotações com conteúdo textual, incluindo pedidos repetidos de itálico. A comparação abaixo foi feita com o texto, as equações OMML e a formatação estrutural do Word v006. Não foi produzida uma nova renderização nem alterado qualquer documento do TCC nesta auditoria.

## Fontes conferidas

- PDF do orientador: `<CAMINHO_LOCAL_OMITIDO>
- SHA-256 do PDF: `3e0213eaaa973e8ac925c527a72fdee3271398049723170405623e7bdd9e8eea`.
- Word auditado: `<CAMINHO_LOCAL_OMITIDO>
- SHA-256 do Word: `0d028c8344cf34e73a8a58661d02ca72ee0622cbd02b40034ac5c7c4524dec5b`.

O PDF é um recorte anterior, até a seção 5.3.4. A v006 inclui resultados posteriores, discussão, conclusão, referências e apêndices. Incorporar as correções pontuais à v006; não usar o PDF para substituir métodos e resultados já atualizados.

## Checklist editorial

| Página do PDF | Pedido ou marcação | Situação na v006 | Ação para o fechamento |
|---|---|---|---|
| 1 | Apresentar a regressão simbólica como técnica numérica e o PySR como pacote Python | Parcial. A distinção é explicada na seção 5.3, mas a introdução ainda diz apenas que se utiliza o PySR | Ajustar localmente a introdução, sem reescrever toda a contextualização |
| 4 | Incluir lista de símbolos e siglas no início, depois de terminar o texto | Pendente. Não há essa lista no Word | Montar após congelar equações e termos; registrar significado e unidade dos símbolos, sem inventar unidades para variáveis adimensionais |
| 4 | Explicar o que é densidade óptica e sua relação com técnica espectrofotométrica | Pendente. O texto conserva a condição de proporcionalidade à biomassa, mas não define a medição | Acrescentar poucas linhas explicando leitura óptica/turbidez, branco, intervalo de proporcionalidade e necessidade de calibração; não apresentar OD como concentração direta |
| 4 | Inserir “por exemplo” na menção à remoção de fenol | Pendente no trecho correspondente | Fazer o ajuste local para manter fenol como exemplo e não objeto exclusivo |
| 6 | Separar as duas relações agrupadas na Equação 4 | Pendente. O máximo de concentração e o pico de velocidade permanecem sob um único número | Usar 4.1/4.2 ou renumerar sequencialmente; atualizar todas as chamadas, inclusive apêndices e referências cruzadas |
| 6, 7 e 10 | Itálico em “et al.” | Pendente nas ocorrências verificadas. Há 25 runs contendo a expressão sem itálico explícito | Aplicar a preferência do orientador em todo o texto e revisar as referências sem alterar autores/anos |
| 7 | Acrescentar a equação de Yano após sua descrição | Pendente. Há o parágrafo sobre quatro coeficientes e termo cúbico, mas não uma equação OMML correspondente | Reproduzir exatamente a forma usada pelo código e pela fonte primária, explicando coeficientes/unidades e a distinção de outras convenções chamadas Yano |
| 8 | Especificar scipy.optimize | Parcial. A frase geral cita SciPy e o parágrafo seguinte já cita scipy.optimize.least_squares | Tornar a primeira menção específica, sem duplicar a explicação; conservar curve_fit como procedimento diferente quando aproxima uma curva PySR |
| 9 | Explicar que as sementes geram números pseudoaleatórios | Pendente no texto principal. A v006 registra sementes e valores em protocolos, mas não explica o termo nesse trecho | Definir na primeira ocorrência e registrar os valores efetivamente utilizados, sem dizer que três sementes são réplicas biológicas |
| 10 | Separar RMSE e MAE atualmente sob Equação 9 | Pendente. Há dois blocos matemáticos, mas apenas o segundo carrega “(9)” | Usar 9.1/9.2 ou a renumeração global escolhida para a Equação 4 |
| 10 | Trocar “um” por “1” na explicação de R² | Pendente | Alteração textual simples, mantendo a interpretação de R² negativo e a ressalva de validade biológica |
| 10 | Identificar a Tabela 2 como pertencente ao artigo de Szilveszter | Pendente no trecho solicitado. A procedência aparece em outros trechos, mas a frase ainda usa “da Tabela 2” | Escrever “da Tabela 2 de Szilveszter et al. (2023)” para evitar confusão com a Tabela 2 do próprio TCC |
| 10 | Destacar “deixe-um-de-fora” em itálico | Pendente nas ocorrências verificadas | Padronizar a primeira definição e as ocorrências conforme o orientador; preservar a descrição das divisões reais |
| 12 | Explicitar Julia como linguagem | Parcial. O contexto é correto, mas ainda se lê “desenvolvida em Julia” | Usar “desenvolvida na linguagem Julia” |
| 13 | Figura da árvore de aS/(b + S) | Pendente. O texto explica a árvore e há sete figuras de resultados, mas nenhuma dessa representação | Inserir um diagrama vetorial simples, com divisão na raiz, multiplicação a × S no numerador e adição b + S no denominador; são sete nós e dois coeficientes |
| 13 e 14 | Itálico em square | Pendente nas ocorrências verificadas | Aplicar itálico e definir o operador na primeira ocorrência; não confundir com o quadrado dos resíduos |
| 14 | Itálico e tradução de loss, complexity e score | Pendente. O parágrafo mantém os três nomes sem tradução entre parênteses | Inserir “loss (perda), complexity (complexidade) e score (pontuação)”, com termos estrangeiros em itálico |
| 14 e 15 | Itálico em model_selection = best e best | Pendente nas ocorrências verificadas | Padronizar as expressões sem alterar o critério de seleção descrito e sem chamar score de R² |
| 16 | Espaço após títulos e antes/depois das equações | Parcial estruturalmente. Equações têm 5 pt antes e depois; estilos de títulos usam espaçamentos distintos, e Heading 3 não define espaçamento posterior | Ajustar por estilo e conferir visualmente. Não resolver inserindo linhas vazias indiscriminadamente |

“Parcial” significa que o conceito já aparece ou que há alguma formatação, mas o pedido específico não está integralmente atendido. A contagem de runs não equivale à contagem exata de palavras e não substitui a conferência visual.

## O que já está atendido e deve ser preservado

- A seção 5.2.2 e a seção 6.3 já registram PySR e modelos clássicos nas mesmas 36 divisões de Acinetobacter. A frase do PDF antigo que dizia não haver todas as buscas ficou superada pelos testes posteriores; não deve voltar ao texto.
- A v006 distingue equação publicada e modelo reajustado aos pontos de treinamento.
- Há definição de RMSE, MAE, R² e score, com ressalvas de interpretação. Falta atender os detalhes editoriais, não desenvolver novamente toda a teoria.
- Os resultados de Acinetobacter, Pseudomonas, Bacillus, Rhodococcus e o-cresol estão separados. Não unir seus pontos em uma única curva.
- O ganho de uma configuração PySR contra outra não é apresentado como ganho contra Haldane. Manter essa distinção.
- A discussão não declara superioridade geral, equivalência estatística ou validação biológica universal.
- O Word contém 14 tabelas, sete figuras e 20 blocos OMML. Esses números são uma inspeção estrutural, não certificação de que todas as páginas estejam corretas.

## Prioridades para a próxima cópia

1. Inserir o quadro sintético de comparações e as correções conceituais curtas: OD, pacote/linguagem, sementes e procedência da tabela.
2. Acrescentar a equação de Yano e a figura da árvore, atualizar numeração e chamadas.
3. Incorporar somente os novos resultados que tenham fonte e protocolo conferidos. Não escrever uma conclusão de novos testes ainda incompletos.
4. Congelar o texto científico, criar símbolos/siglas e padronizar itálicos e espaçamento.
5. Exportar a nova cópia para verificação e inspecionar todas as páginas antes de entregar. Conservar o PDF recebido e a v006 intactos.

O retorno do orientador não exige refazer a fundamentação inteira. Até segunda-feira, 16/11, o maior risco editorial é gastar tempo ampliando a revisão e deixar sem síntese os resultados que já existem.

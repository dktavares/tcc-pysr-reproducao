# Registro da rodada de glicerol

Registro de preparação e execução em 15/11/2026.

## Caminho até a escolha

A busca focal inicial não encontrou substituto novo com dados tabelados dentro dos critérios. Leonhardt/acetato foi inspecionado como alternativa: 30 curvas foram organizadas para QA, mas ainda falta estimar e conferir μ, e seis séries contêm caudas sem vetor temporal correspondente. Não se inventaram tempos ou velocidades; essa frente permanece documentada sem benchmark concluído.

A fonte dos dados é a Tabela 1 de Sadhukhan, Villa e Sarkar (2016), DOI 10.1016/j.btre.2016.03.008. A transcrição foi conferida com os nove pares referentes ao glicerol comercial e os coeficientes publicados na fonte primária. O HTML arquivado tem 197.941 bytes e SHA-256 `119a579f6c98b496315c67c3fc10a9bc474979d410a1c60f4fc439b75642799f`.

Escolheu-se apenas a linha comercial antes dos novos ajustes. As linhas purificada e bruta não viram réplicas nem estudos independentes. A fonte fornece taxas derivadas e arredondadas, não sinal bruto nem incerteza por ponto. A relação é aparente nas condições de cultivo; não se assume efeito exclusivo do glicerol ou mecanismo bioquímico.

## Protocolo a congelar antes da primeira busca

Nove retiradas de concentração inteira, oito pontos no treino; três sementes por divisão, totalizando 27 buscas PySR e 36 ajustes de quatro famílias clássicas, com 16 inicializações cada. Comparação principal em faixa predeclarada até 315 g/L, com ablação secundária do filtro local reutilizando as mesmas candidatas e tentativas. Nenhuma seleção por erro reservado; manter falhas e previsões inválidas nos registros. Modelos publicados de conjunto completo são apenas diagnóstico documental, não concorrentes treinados nas mesmas reservas.

Os arquivos do protocolo, do runner, da fonte, da transcrição e da auditoria são conferidos por hashes no gate e no manifesto anterior aos ajustes. O texto da v007 e os registros antigos não serão sobrescritos. O novo estudo não é validação cega: a fonte foi escolhida após pesquisa e suas tabelas foram consultadas para elegibilidade.

## Situação deste registro

Atualização em 15/11: gate e manifesto concluídos antes dos ajustes. Foram executadas 27 buscas PySR e 36 ajustes família-divisão (576 tentativas clássicas); o arquivo de conclusão registra 133,73 s após a importação do ambiente. Não houve nova busca para a segunda triagem. Aiba teve RMSE reservado de 0,004347 h⁻¹; a mediana dos três RMSE PySR foi 0,005838 h⁻¹. As seleções e as previsões foram idênticas nas duas malhas.

Um script de conferência separado recalculou seleções, previsões e métricas contra árvores brutas e parâmetros. Encontrou uma divergência de exportação textual em uma candidata não selecionada, descartada nas duas malhas. Por esse critério de fidelidade de todas as transcrições, o relatório automático conserva FALHOU; não se declara aprovação integral. As expressões selecionadas conferiram. O adendo e uma cópia derivada das 374 expressões preservam a ressalva e a proveniência, sem editar os resultados congelados ou refazer testes.

A integração editorial usa os resultados numéricos conferidos com essa ressalva específica. A v007 permanece intacta. Detalhes: auditoria/ADENDO_AUDITORIA.md e sintese_editorial/QUADRO_E_INTEGRACAO_V008.md. Os parágrafos anteriores registram o caminho cronológico e não foram convertidos em um relato fictício de validação cega.

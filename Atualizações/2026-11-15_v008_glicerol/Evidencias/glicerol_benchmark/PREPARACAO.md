# Glicerol comercial: arquivos e reprodução

O pacote público contém os nove pares extraídos da Tabela 1 de Sadhukhan, Villa e Sarkar (2016), os scripts e os resultados arquivados. O HTML original e os registros de preparação exigidos pelo programa de ajuste não fazem parte do pacote.

## Conferir os resultados arquivados

Na raiz do repositório, rode `python verificar_glicerol.py`. O script confere o extrato, as 162 previsões salvas e o cálculo do RMSE e do MAE nas duas regras de triagem. Não instala dependências, não treina modelos e não substitui a conferência da transcrição no artigo.

O [registro da conferência computacional](auditoria/ADENDO_AUDITORIA.md) descreve a divergência de exportação textual em uma candidata descartada; a ressalva continua válida. A conferência foi implementada em um script que não importa as funções de ajuste. Isso não caracteriza revisão por pesquisador externo.

## Repetir os ajustes em uma cópia separada

`GATE_OK.json` e `resultados/manifesto_antes_dos_ajustes.json` registram os hashes da execução original. Os resultados e os hashes históricos não foram regravados na revisão editorial. A mensagem de erro de `executar_glicerol.py` e o texto do protocolo mudaram, então o registro histórico não autoriza uma nova execução desses arquivos.

Para uma nova execução, é preciso reunir e conferir os arquivos de fonte e preparação conforme o [protocolo](PROTOCOLO_GLICEROL.md) e os caminhos definidos em `executar_glicerol.py`. Use uma cópia sem os resultados anteriores e o ambiente Python–Julia descrito no repositório. Somente após conferir a fonte, gere um novo `GATE_OK.json` com os sete hashes mostrados por `python executar_glicerol.py hashes`, `"approved": true` e uma nota que identifique a conferência realizada. No diretório deste script, rode `python executar_glicerol.py fit` e, quando terminar, `python executar_glicerol.py evaluate`. O programa recusa hashes divergentes e não mistura resultados de execuções diferentes.

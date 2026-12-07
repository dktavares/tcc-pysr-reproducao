# Conferência computacional dos resultados de glicose

Conferência concluída em 14/11/2026. A rodada passou na auditoria de dados, previsões e indicadores. Isso confirma a reprodução dos cálculos arquivados, não a adequação física de todas as equações.

## Procedimento de conferência

O script `editorial/auditar_resultados_glicose.py` lê os JSON e CSV individuais e usa operações do módulo `math` e da biblioteca padrão. Não importa os helpers de execução ou consolidação, não usa PySR/SciPy/SymPy e não realiza ajustes novos. As quatro equações clássicas e o avaliador restrito das expressões PySR foram implementados independentemente apenas para recalcular previsões e erros.

Foram confirmados:

- 36 registros PySR e 48 ajustes clássicos, sem falhas de execução nesses registros.
- Seis previsões reservadas para cada modelo e para cada semente em cada linhagem.
- As mesmas cinco médias de treino em cada divisão, sem a concentração reservada.
- Média do treinamento e interpolação linear com extensão constante calculadas somente dos pontos de treino.
- Escolha de cada clássico pela menor soma dos quadrados entre inicializações admissíveis.
- As 36 escolhas PySR reproduzem a regra de perda até 1,5 vez o mínimo admissível e maior score no CSV de candidatas. A rotina de seleção não consulta erro reservado; esse erro é calculado depois da escolha.
- Hashes atuais de fonte, extrato, script de extração, protocolo e script de execução iguais aos do manifesto registrado antes dos ajustes.

Houve 956 comparações numéricas. A maior diferença absoluta foi 1,1102230246251565 × 10⁻¹⁶, e a maior diferença relativa, 1,158614114859875 × 10⁻¹⁵. A tolerância utilizada foi 10⁻¹² absoluta ou relativa.

## Indicadores recalculados

RMSE e MAE em h⁻¹, agregados das seis previsões deixe-uma-concentração-de-fora por linhagem. A linha PySR resume a mediana de três erros agregados por semente; não representa o erro de uma equação única nem da média das previsões.

| Procedimento | EM42 RMSE | EM42 MAE | EM42 ΔΔ RMSE | EM42 ΔΔ MAE |
|---|---:|---:|---:|---:|
| Monod por mínimos quadrados | 0,0616355 | 0,0411698 | 0,0952190 | 0,0794149 |
| Haldane por mínimos quadrados | 0,1755484 | 0,1156206 | 0,1018496 | 0,0744486 |
| Aiba por mínimos quadrados | 0,2221072 | 0,1362377 | 0,1351108 | 0,0910924 |
| Luong por mínimos quadrados | 0,3858513 | 0,2016059 | 0,1457153 | 0,0962450 |
| Média do treinamento | 0,1773073 | 0,1457000 | 0,0882159 | 0,0716333 |
| Interpolação com extremos constantes | 0,1154674 | 0,1039201 | 0,0814099 | 0,0638125 |
| PySR mediana de três sementes | 1,721013494 × 10⁹ | 7,026008170 × 10⁸ | 0,0419227 | 0,0284720 |

Para EM42, os RMSE individuais das sementes 42, 43 e 44 são, respectivamente, aproximadamente 1,7210 × 10⁹; 4,5607 × 10⁴¹; e 0,424054 h⁻¹. Para EM42 ΔΔ, são 0,0245298; 0,0419227; e 0,0929800 h⁻¹. Não selecionar só a semente mais favorável nem omitir a linhagem EM42 para sustentar vantagem geral.

## Falhas de comportamento mantidas na avaliação

Não houve previsão reservada não finita, mas houve duas previsões negativas do PySR em EM42 ao reservar 10 g/L:

- Semente 42: aproximadamente −4,215604900 × 10⁹ h⁻¹.
- Semente 43: aproximadamente −1,117137879 × 10⁴² h⁻¹.

Essas previsões são matematicamente finitas, mas fisicamente inadequadas para a grandeza modelada. O filtro de admissibilidade daquela divisão cobre 0 a 2,1 g/L, pois 10 g/L não está no treinamento. Logo, satisfazer o filtro não demonstrou comportamento válido na extrapolação até 10 g/L. Os valores foram preservados, sem truncamento a zero, e explicam os erros agregados extremos. Zero falhas de execução não equivale a zero falhas de previsão.

A mediana PySR em EM42 ΔΔ é menor que a dos comparadores resumidos nesta rodada. Essa evidência deve ser apresentada junto com a variação entre sementes e a falha em EM42, dentro do protocolo registrado. Não sustenta superioridade universal, equivalência entre métodos ou transferência automática entre linhagens.

## Arquivos e limites

O detalhamento está em `editorial/AUDITORIA_RESULTADOS_GLICOSE.json`, incluindo vetores completos, métricas por semente, verificações de seleção e hashes. A síntese auditada é `comparacao/novo_teste/sintese/resumo_novo_teste.json`. Nada foi alterado nos resultados originais e nenhum novo ajuste foi executado nesta auditoria.

A base continua pequena, com seis concentrações por linhagem; as réplicas foram resumidas em médias para o ajuste. Esta auditoria numérica não mede incerteza de estimação das taxas, identificabilidade dos coeficientes ou validade biológica dos modelos.

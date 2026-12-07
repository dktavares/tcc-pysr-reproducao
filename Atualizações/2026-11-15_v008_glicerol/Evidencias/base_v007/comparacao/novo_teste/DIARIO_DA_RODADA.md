# Registro da rodada de glicose

Data de trabalho: 14/11/2026. Foram preservados todos os arquivos das versões anteriores. Esta etapa não atualizou o Word do TCC; seus dados e quadros estão disponíveis para integração editorial.

## Origem e preparação

A fonte é o arquivo original `Popelarova et al. 2026_SOURCE_DATA.xlsx`, disponível no repositório de dados citado no artigo de Popelářová et al. (2026), DOI 10.1111/1751-7915.70406. Foi preservada uma cópia idêntica, `fonte_original.xlsx`, SHA-256 `1eabd469bad2b3d91aeb625f2c7c730cad9134bd160ff22ad5472e57167558c1`.

A extração leu diretamente o OOXML da aba `Supp. Fig. S2`, sem modificar ou recalcular o arquivo original no Excel. Foram mantidas as linhagens EM42 e EM42 Δgcd ΔhexR, escolhidas antes dos resultados, cada uma com seis concentrações de glicose e quatro taxas individuais por concentração. A ausência de dados de 5 g/L para essas linhagens não foi preenchida.

As 12 médias e os 12 desvios-padrão foram recalculados das 48 taxas individuais e comparados aos valores salvos pelos autores, com diferenças máximas de 5,55 × 10⁻¹⁷ e 5,69 × 10⁻¹⁶. O exemplo explícito de ajuste log-linear de E. coli foi reproduzido; não foram escolhidas novas janelas temporais para reestimar as taxas das duas linhagens. O alvo permanece a taxa derivada e arredondada publicada pelos autores, não uma medida bruta de instrumento.

## Execução

O protocolo e o código foram registrados por hashes antes dos ajustes, no manifesto `resultados/manifesto_antes_dos_ajustes.json`, às 22:28:56 UTC. A rodada terminou às 22:32:05 UTC. Foram executadas 36 buscas PySR (duas linhagens × seis retiradas por concentração × três sementes) e 48 ajustes clássicos (quatro modelos por divisão e linhagem). Não houve falhas de execução. O protocolo não foi alterado durante ou após a rodada.

A importação restrita inicial do PySR ficou aguardando acesso ao ambiente fora da pasta de trabalho, antes mesmo de haver processo Julia separado. Foi verificada a identidade do processo criado por esta tarefa, encerrado somente esse teste de importação, e a rodada foi executada com acesso escalado ao cache existente. Nenhum pacote foi instalado ou atualizado e não foram executadas duas instâncias de Julia em paralelo.

O manifesto da rodada registra Python 3.14.0, PySR 1.5.10, NumPy 2.3.5, SciPy 1.16.3, SymPy 1.14.0 e pandas 3.0.2. Uma conferência separada e somente leitura do arquivo `Manifest.toml` do ambiente Julia gerenciado por `pyjuliapkg` identificou Julia 1.11.9 e SymbolicRegression.jl 1.11.3; o hash desse manifesto instalado é `7c19c82d035aa426888af019f74edd3d309ff9db59241153ad343dc0fc0ef813`. Essa conferência documental do ambiente não foi inserida retroativamente no manifesto prévio nem se apresentou como uma consulta dentro do processo numérico já encerrado.

A soma dos tempos registrados das buscas foi 158,70 s; dos ajustes clássicos, 3,68 s. O tempo da rodada medido após a importação foi 162,56 s e inclui gravações e controles. Esses tempos não igualam orçamentos computacionais dos métodos, não incluem toda a inicialização do ambiente e não representam desempenho em outros computadores.

## Conferência e resultado

A consolidação releu todos os 36 registros PySR e os 48 registros clássicos, verificou os cinco hashes congelados e recalculou as previsões. As expressões PySR foram avaliadas independentemente com SymPy/NumPy, sem importar Julia. A diferença máxima entre previsões foi 7,77 × 10⁻¹⁶ e entre métricas, 2,22 × 10⁻¹⁶.

Em EM42 Δgcd ΔhexR, a mediana dos três RMSE PySR foi 0,04192 h⁻¹, contra 0,09522 para Monod, 0,10185 para Haldane, 0,13511 para Aiba, 0,14572 para Luong e 0,08141 para interpolação. A faixa PySR foi de 0,02453 a 0,09298 h⁻¹. Esse é um resultado favorável ao procedimento na mediana das sementes, não superioridade em todas as execuções, significância estatística ou validação universal.

Em EM42, Monod teve RMSE de 0,06164 h⁻¹ e o PySR apresentou grave instabilidade: mediana de 1,721 × 10⁹ h⁻¹, com faixa de 0,42405 a 4,561 × 10⁴¹ h⁻¹. O pior comportamento ocorreu na retirada de 10 g/L: com treinamento até 2 g/L, o filtro verificava somente até 2,1 g/L. Duas expressões produziram velocidades negativas muito grandes em magnitude no ponto reservado. Os valores são finitos, mas fisicamente inadequados, e não são falhas de execução nem foram descartados. A terceira semente também subestimou fortemente a observação de 10 g/L.

O diagnóstico predefinido separando as quatro retiradas internas e as duas dos extremos foi acrescentado à consolidação sem alterar a seleção ou os resultados individuais. Ele não substitui o resultado principal das seis retiradas. As equações responsáveis e suas previsões foram preservadas no quadro e no JSON de síntese.

## Arquivos de leitura

- `sintese/QUADRO_NOVO_TESTE.md`: quadro comparativo, estratificação e diagnóstico da extrapolação.
- `sintese/resumo_novo_teste.json`: valores completos e conferência numérica.
- `sintese/previsoes_reservadas.csv`: uma linha por previsão reservada, com método e semente.
- `dados_conferidos.json` e `dados_medias.csv`: observações, unidades, réplicas e células de origem.
- `resultados/`: registros de todas as divisões, tentativas clássicas, sementes e candidatas PySR.

Não foram criadas curvas com coeficientes publicados ausentes da fonte consultada. O quadro compara as formas cinéticas reajustadas apenas no treinamento e o procedimento PySR sob o protocolo registrado. O conjunto tem melhor rastreabilidade e informação de réplicas que as figuras digitalizadas anteriores, mas continua com somente seis concentrações por linhagem.

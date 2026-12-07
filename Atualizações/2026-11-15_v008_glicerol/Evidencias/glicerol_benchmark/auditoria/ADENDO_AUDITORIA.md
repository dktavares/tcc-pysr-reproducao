# Conferência computacional dos resultados de glicerol

## Resultado e ressalva decisiva

As contagens, os diagnósticos de malha, as seleções, as previsões e as métricas registradas foram conferidos numericamente contra as expressões brutas e parâmetros arquivados. Foi encontrada **uma divergência de representação textual em uma das 374 candidatas**: candidata 8 de `loo_05/semente_42`. Ela foi inadmissível nas duas malhas e não foi selecionada. Portanto, essa divergência não explica alteração das seleções ou das métricas conferidas. O relatório automático mantém o status **FALHOU** porque exige fidelidade também das transcrições de todas as candidatas; oito linhas de divergência representam oito pontos de treino da mesma candidata, não oito falhas independentes. Não afirmar que todas as equações originais em `equation_normalized_x` são transcrições executáveis fiéis.

O exame é numérico e documental; não é uma revisão por pesquisador externo e não comprova mecanismo biológico, validade física contínua, identificação dos parâmetros nem generalização. Nenhuma busca GP, ajuste ou nova seleção foi executado. Não foram alterados runner, dados, protocolo, gate, resultados ou os sete arquivos congelados. A verificação contra o gate e o manifesto passou com os arquivos da execução original; isso não demonstra por si só a cronologia real do acesso a dados reservados.

## Abrangência e limitações

- Script: `auditar_independente.py`, sem importar funções do runner. SHA-256 `b7b3fe27850d7917cfdc2e12d9389f0e5767813851b3d7a4dfff1f06bcd9a35f`. Máquina de expressão: AST com operações autorizadas e NumPy para semântica IEEE. Resultado detalhado: `relatorio_final.json`, SHA-256 `aeddc3170c9f62c1f57d2b1c4d7509a3da53c25a69965bc416b6f95daaf1ab5a`, 30.032 verificações, oito discrepâncias de um único caso.
- Foram encontrados nove arquivos de clássicos, **27 buscas**, **36 família-divisão**, **576 tentativas** e **374 candidatas**. Os dois braços usam esses mesmos registros, não 54 buscas. Os grupos LOO, treino, normalização de concentração, média, interpolação com extensão constante, perdas ponderadas, SSE, malhas de 2001 pontos, caps, mínimos/máximos, admissibilidade, seleção clássica e seleção PySR foram recalculados. As previsões reservadas, indicadores de nove pontos e decomposições sete internas/dois extremos foram confrontados com a síntese. As curvas publicadas foram verificadas apenas como diagnóstico documental, não como comparadores holdout.
- As perdas PySR foram verificadas usando `Σ wᵢ (g(xᵢ) − μᵢ/xᵢ)² / Σwᵢ`, com `wᵢ=(xᵢ/max(x_treino))²`. A escolha conferiu o score original e sua representação/status, sem recomputá-lo após filtrar. Todos os 374 scores desta rodada têm status finito. O Hall of Fame registra perda e complexidade, mas não fornece autenticação independente do score; sua proveniência depende do registro do PySR/runner.
- Todas as 576 tentativas tiveram seus índices de parâmetros em limites conferidos. Nos dois braços, o expoente de Luong atingiu o limite superior 5 nas retiradas 1, 2, 3, 4 e 7; nenhuma das seleções clássicas foi marcada como não convergente. Isso é alerta de identificabilidade, não prova de parâmetros biológicos. Não foram detectadas previsões reservadas negativas PySR; se houvesse, o verificador não as truncaria.
- Os JSONs registram o índice de cada inicialização, o resultado e seu status, mas **não armazenam os 16 vetores iniciais**. A leitura do runner mostra como seriam gerados, porém a presente auditoria não pode confirmar por esses registros quais valores iniciais foram efetivamente usados em cada otimização. As 576 tentativas estão registradas como convergentes; esse status não prova ótimo global.
- As 374 expressões derivadas foram comparadas às árvores brutas nos nove níveis e em 2001 pontos de 0 a 3,15; nenhuma diferença. Também se comparou a transcrição original de **cada expressão selecionada em qualquer braço** ao bruto nos mesmos pontos, sem diferenças acima de `atol=10⁻¹¹` e `rtol=10⁻⁵`. É verificação na malha e nos níveis, não identidade algébrica global nem prova de ausência de polos entre pontos. Valores não finitos são identificados como tal, nunca convertidos em zero.

## Caso de transcrição

Hall of Fame, expressão **g** literal (índice 8):

```text
((-2.3926200488778715 / (x0 * -0.19113114999567846)) * 0.0006618289525762126) + (0.139199470765849 / (exp(x0) + (x0 + -0.3798683255874515)))
```

Texto `equation_normalized_x` guardado no resultado, para **μ=xg(x)**:

```text
x*(0.139199470765849/(x + exp(x) - 0.3798683255874515) - 2.3926200488778715*0.0006618289525762126/x*(-0.19113114999567846))
```

A primeira forma divide por `x × (-0,191131...)`; a segunda, quando reinterpretada como texto Python, divide por x e multiplica por `(-0,191131...)`. A forma derivada preserva os parênteses do bruto, sem cancelar x. Para x=0,1, o bruto e o lambda construído do objeto SymPy produzem μ=0,02515139127822862 h⁻¹; o texto reinterpretado produz 0,017169134031324428 h⁻¹. A diferença é 0,0079822572469042 h⁻¹ para x positivo nessa comparação. Em x=0 ambas as avaliações não são finitas; não se pode cancelar x e declarar automaticamente o valor zero.

O experimento reproduzível `diagnostico_sympy.py` usa SymPy 1.14.0 e `parse_expr(..., evaluate=False)`: o objeto preserva o inverso do produto, mas seu `str` reproduz a expressão ambígua acima; reanalisá-la muda seu significado. Seu lambda confere com a expressão bruta. Esse experimento reconstitui a forma, mas não recupera o objeto em memória da execução anterior; a concordância dos registros de perda e diagnóstico com o bruto é uma evidência adicional. Detalhes e amostras estão em `diagnostico_sympy.json`.

A candidata 8 tem perda `1,4390116908011324e-06`, score `0,022324897104964665` e complexidade g=16. Ela é não finita em zero e, por isso, inadmissível nos dois braços. Ambas as seleções registradas são a **candidata 4**, não a 8; há 7 candidatas admissíveis e 4 elegíveis em cada braço, perda selecionada `1,947017664911762e-06` e score `0,2837162704382928`. O caso ilustra por que erro de transcrição não deve ser confundido com erro de seleção.

## Arquivo derivado e uso

`expressoes_derivadas_hof.json` é uma cópia separada, não uma alteração do resultado congelado. Guarda todas as 374 árvores com parênteses preservados, flags de seleção para cada braço, hash do respectivo Hall of Fame e hash do JSON de resultado. Na sintaxe do arquivo, `**` é potência, `square(z)=z*z`, `exp` é exponencial e `x=S/(100 g/L)`; o fator externo é explicitamente multiplicado por x. SHA-256 do arquivo derivado: `a9e51d2897d6acf987b83fa4fd7d019acb5d8fdb1ea15218db65e75da12a79e2`. Gerador independente: `derivar_expressoes.py`, sem acesso a ajustes. A versão derivada registra a procedência e a distinção entre candidatas selecionadas e não selecionadas; não substitui as fontes arquivadas e não justifica nova seleção retrospectiva.

Antes de citar equações em um documento, usar as expressões derivadas e identificar divisão, semente e braço; evitar cancelar fatores em pontos singulares. Os resultados numéricos podem ser apresentados como **conferidos com ressalva documental específica**, sempre com a diferença entre admissibilidade em malha finita e validade biológica. O conjunto completo das transcrições originais, entretanto, não passou integralmente.

# Glicerol, o-cresol e Acinetobacter com dez sementes

Gerado por resumo_outros.py. Sementes 42 a 44 arquivadas; 45 a 51 novas. Erros em h⁻¹.
O resumo com as três sementes originais reproduz os números da v008 (conferido no script).

## Glicerol, triagem principal (0 a 315 g/L)

| Semente | RMSE reservado |
|---|---:|
| 42 | 0,00537 |
| 43 | 0,00584 |
| 44 | 0,00592 |
| 45 | 0,00537 |
| 46 | 0,00608 |
| 47 | 0,00512 |
| 48 | 0,00509 |
| 49 | 0,00395 |
| 50 | 0,00524 |
| 51 | 0,00482 |

Mediana de 3: 0,00584. Mediana de 10: 0,00531 (de 0,00395 a 0,00608).
Comparadores: Monod 0,01135; Haldane 0,00523; Aiba 0,00435; Luong 0,00565; Interpolação 0,00581; Média 0,01112.
Sementes PySR com RMSE menor, em 10: Monod 10; Haldane 4; Aiba 1; Luong 7; Interpolação 7; Média 10.
Previsões reservadas negativas: 0. Sementes com previsão não finita: 0.

## Glicerol, triagem local

| Semente | RMSE reservado |
|---|---:|
| 42 | 0,00537 |
| 43 | 0,00584 |
| 44 | 0,00592 |
| 45 | 0,00537 |
| 46 | 0,00608 |
| 47 | 0,00512 |
| 48 | 0,00509 |
| 49 | 0,00395 |
| 50 | 0,00524 |
| 51 | 0,00482 |

Mediana de 3: 0,00584. Mediana de 10: 0,00531 (de 0,00395 a 0,00608).
Comparadores: Monod 0,01135; Haldane 0,00523; Aiba 0,00435; Luong 0,00565; Interpolação 0,00581; Média 0,01112.
Sementes PySR com RMSE menor, em 10: Monod 10; Haldane 4; Aiba 1; Luong 7; Interpolação 7; Média 10.
Previsões reservadas negativas: 0. Sementes com previsão não finita: 0.

## o-Cresol

| Semente | RMSE reservado |
|---|---:|
| 42 | 0,04033 |
| 43 | 0,05615 |
| 44 | 0,03474 |
| 45 | 0,06775 |
| 46 | 0,04788 |
| 47 | 0,12199 |
| 48 | 0,12261 |
| 49 | 0,12150 |
| 50 | 0,03761 |
| 51 | 0,02665 |

Mediana de 3: 0,04033. Mediana de 10: 0,05201 (de 0,02665 a 0,12261).
Comparadores: Monod 0,05632; Haldane 0,02120; Aiba 0,03033; Luong 0,05068; Interpolação 0,04504; Média 0,05488.
Sementes PySR com RMSE menor, em 10: Monod 6; Haldane 0; Aiba 1; Luong 5; Interpolação 4; Média 5.
Previsões reservadas negativas: 3. Sementes com previsão não finita: 0.

## Acinetobacter (36 divisões)

Mediana, entre as divisões, da mediana dos RMSE das sementes: 0,01489 com 3 sementes e 0,01482 com 10.
Comparadores (mediana das divisões): Monod 0,03247; Haldane 0,00653; Aiba 0,01167; Yano 0,00653; Edwards 0,01025; Interpolação 0,01074; Média 0,03247.
Divisões em que Haldane tem erro menor que a mediana PySR: 34 de 36 com 3 sementes, 35 de 36 com 10. PySR menor: 2 e 1.
Divisões em que a interpolação tem erro menor que a mediana PySR de 10 sementes: 31 de 36.
Buscas com falha: 0.
Mediana do RMSE por semente (36 divisões): 42: 0,01427; 43: 0,01432; 44: 0,01503; 45: 0,01416; 46: 0,01449; 47: 0,01468; 48: 0,01404; 49: 0,01344; 50: 0,01490; 51: 0,01457.

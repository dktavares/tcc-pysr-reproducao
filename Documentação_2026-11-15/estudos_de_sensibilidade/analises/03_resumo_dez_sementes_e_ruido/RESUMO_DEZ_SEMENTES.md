# Glicose: dez sementes, duas triagens e teste contra o ruído das réplicas

Gerado por resumo.py. As sementes 42 a 44 são as arquivadas na v008; 45 a 51 são as novas (mesmo protocolo, ver pasta 02). RMSE das seis previsões reservadas, em h⁻¹.

## EM42

| Procedimento | RMSE, triagem original | RMSE, triagem de faixa |
|---|---:|---:|
| Monod | 0,06164 | 0,06164 |
| Haldane | 0,17555 | 0,17555 |
| Aiba | 0,22211 | 0,22211 |
| Luong | 0,38585 | 0,38585 |
| Interpolação | 0,11547 | 0,11547 |
| Média | 0,17731 | 0,17731 |
| PySR semente 42 (arquivada) | 1,72e+09 | 0,25797 |
| PySR semente 43 (arquivada) | 4,56e+41 | 0,11352 |
| PySR semente 44 (arquivada) | 0,42405 | 0,42405 |
| PySR semente 45 (nova) | 0,11934 | 0,11934 |
| PySR semente 46 (nova) | 0,09641 | 0,09641 |
| PySR semente 47 (nova) | 0,12884 | 0,12884 |
| PySR semente 48 (nova) | 0,39597 | 0,39597 |
| PySR semente 49 (nova) | não finita | 0,08535 |
| PySR semente 50 (nova) | 0,10415 | 0,10415 |
| PySR semente 51 (nova) | 650,49810 | 0,26080 |

**Triagem original.** Mediana PySR das 3 sementes arquivadas: 1,72e+09. Mediana das 10: 0,41001 (faixa 0,09641 a não finita; quartis 0,12172 e 1,29e+09). Melhor clássico: Monod (0,06164). Sementes PySR com RMSE menor, em 10: Monod 0, Haldane 4, Aiba 4, Luong 4, Interpolação 2, Média 4. Previsões reservadas negativas: 3; sementes com previsão não finita: 1.

**Triagem de faixa.** Mediana PySR das 3 sementes arquivadas: 0,25797. Mediana das 10: 0,12409 (faixa 0,08535 a 0,42405; quartis 0,10649 e 0,26009). Melhor clássico: Monod (0,06164). Sementes PySR com RMSE menor, em 10: Monod 0, Haldane 6, Aiba 6, Luong 8, Interpolação 4, Média 6. Previsões reservadas negativas: 0; sementes com previsão não finita: 0.

**Ruído das réplicas.** Piso de ruído do RMSE (raiz da média de DP²/4 nas seis concentrações): 0,03133 h⁻¹. Reamostragem das réplicas reservadas, 20000 vezes, equações fixas.

| Comparador | Regra | RMSE PySR (mediana de 10) − RMSE comparador | IC 95% | Fração com PySR menor |
|---|---|---:|---:|---:|
| Monod | original | 0,34528 | 0,31553 a 0,37036 | 0,000 |
| Haldane | original | 0,23360 | 0,22887 a 0,23704 | 0,000 |
| Aiba | original | 0,18732 | 0,18392 a 0,19026 | 0,000 |
| Luong | original | 0,02412 | 0,01955 a 0,02880 | 0,000 |
| Interpolação | original | 0,29299 | 0,26898 a 0,31568 | 0,000 |
| Média | original | 0,23195 | 0,20584 a 0,25744 | 0,000 |
| Monod | faixa | 0,06096 | 0,04603 a 0,07076 | 0,000 |
| Haldane | faixa | -0,05089 | -0,07247 a -0,02939 | 1,000 |
| Aiba | faixa | -0,09711 | -0,12018 a -0,07371 | 1,000 |
| Luong | faixa | -0,26033 | -0,28542 a -0,23431 | 1,000 |
| Interpolação | faixa | 0,00854 | -0,00913 a 0,02522 | 0,168 |
| Média | faixa | -0,05219 | -0,08449 a -0,02243 | 1,000 |

## EM42 ΔΔ

| Procedimento | RMSE, triagem original | RMSE, triagem de faixa |
|---|---:|---:|
| Monod | 0,09522 | 0,09522 |
| Haldane | 0,10185 | 0,10185 |
| Aiba | 0,13511 | 0,13511 |
| Luong | 0,14572 | 0,14572 |
| Interpolação | 0,08141 | 0,08141 |
| Média | 0,08822 | 0,08822 |
| PySR semente 42 (arquivada) | 0,02453 | 0,02453 |
| PySR semente 43 (arquivada) | 0,04192 | 0,04192 |
| PySR semente 44 (arquivada) | 0,09298 | 0,09298 |
| PySR semente 45 (nova) | 0,20806 | 0,20806 |
| PySR semente 46 (nova) | 0,20919 | 0,20919 |
| PySR semente 47 (nova) | 0,16000 | 0,16000 |
| PySR semente 48 (nova) | 0,13264 | 0,13412 |
| PySR semente 49 (nova) | 1,91e+04 | 0,05640 |
| PySR semente 50 (nova) | 0,36397 | 0,14439 |
| PySR semente 51 (nova) | 0,21723 | 0,05300 |

**Triagem original.** Mediana PySR das 3 sementes arquivadas: 0,04192. Mediana das 10: 0,18403 (faixa 0,02453 a 1,91e+04; quartis 0,10289 e 0,21522). Melhor clássico: Monod (0,09522). Sementes PySR com RMSE menor, em 10: Monod 3, Haldane 3, Aiba 4, Luong 4, Interpolação 2, Média 2. Previsões reservadas negativas: 2; sementes com previsão não finita: 0.

**Triagem de faixa.** Mediana PySR das 3 sementes arquivadas: 0,04192. Mediana das 10: 0,11355 (faixa 0,02453 a 0,20919; quartis 0,05385 e 0,15610). Melhor clássico: Monod (0,09522). Sementes PySR com RMSE menor, em 10: Monod 5, Haldane 5, Aiba 6, Luong 7, Interpolação 4, Média 4. Previsões reservadas negativas: 0; sementes com previsão não finita: 0.

**Ruído das réplicas.** Piso de ruído do RMSE (raiz da média de DP²/4 nas seis concentrações): 0,02832 h⁻¹. Reamostragem das réplicas reservadas, 20000 vezes, equações fixas.

| Comparador | Regra | RMSE PySR (mediana de 10) − RMSE comparador | IC 95% | Fração com PySR menor |
|---|---|---:|---:|---:|
| Monod | original | 0,08843 | 0,04379 a 0,13224 | 0,000 |
| Haldane | original | 0,08175 | 0,05916 a 0,10769 | 0,000 |
| Aiba | original | 0,04879 | 0,02963 a 0,07316 | 0,000 |
| Luong | original | 0,03828 | 0,01985 a 0,06228 | 0,000 |
| Interpolação | original | 0,10176 | 0,05933 a 0,14516 | 0,000 |
| Média | original | 0,09506 | 0,05458 a 0,13600 | 0,000 |
| Monod | faixa | 0,01782 | -0,02153 a 0,05177 | 0,181 |
| Haldane | faixa | 0,01137 | 0,00037 a 0,01511 | 0,023 |
| Aiba | faixa | -0,02169 | -0,03008 a -0,01840 | 1,000 |
| Luong | faixa | -0,03226 | -0,04009 a -0,02869 | 1,000 |
| Interpolação | faixa | 0,03118 | -0,00405 a 0,06284 | 0,041 |
| Média | faixa | 0,02461 | -0,00810 a 0,05291 | 0,066 |

# Retriagem da glicose na faixa de aplicação (0 a 10,5 g/L)

Gerado por retriagem_glicose.py. Sem nova busca PySR e sem novo ajuste clássico.
RMSE e MAE das seis previsões reservadas, em h⁻¹.

Controle: com a malha original, o script reproduziu 36 de 36 seleções PySR, todas as marcações de admissibilidade e 48 seleções clássicas arquivadas (maior diferença relativa de previsão: 1.1e-16).

## EM42

| Procedimento | RMSE original | RMSE faixa | MAE faixa | RMSE internas (faixa) | RMSE extremas (faixa) |
|---|---:|---:|---:|---:|---:|
| Monod | 0,06164 | 0,06164 | 0,04117 | 0,07537 | 0,00587 |
| Haldane | 0,17555 | 0,17555 | 0,11562 | 0,07857 | 0,28303 |
| Aiba | 0,22211 | 0,22211 | 0,13624 | 0,07906 | 0,36809 |
| Luong | 0,38585 | 0,38585 | 0,20161 | 0,08759 | 0,65673 |
| Interpolação | 0,11547 | 0,11547 | 0,10392 | 0,10075 | 0,14035 |
| Média | 0,17731 | 0,17731 | 0,14570 | 0,11934 | 0,25657 |
| PySR semente 42 | 1,721e+09 | 0,25797 | 0,13393 | 0,31592 | 0,00587 |
| PySR semente 43 | 4,561e+41 | 0,11352 | 0,08396 | 0,13759 | 0,02817 |
| PySR semente 44 | 0,42405 | 0,42405 | 0,30404 | 0,21525 | 0,66843 |
| PySR mediana | 1,721e+09 | 0,25797 | 0,13393 | 0,21525 | 0,02817 |

Seleções alteradas pela malha de faixa: 2.
- PySR, semente 42, retirada de 10.0 g/L: complexidade de g 14 → 5.
- PySR, semente 43, retirada de 10.0 g/L: complexidade de g 14 → 5.

## EM42 ΔΔ

| Procedimento | RMSE original | RMSE faixa | MAE faixa | RMSE internas (faixa) | RMSE extremas (faixa) |
|---|---:|---:|---:|---:|---:|
| Monod | 0,09522 | 0,09522 | 0,07941 | 0,04948 | 0,14934 |
| Haldane | 0,10185 | 0,10185 | 0,07445 | 0,03733 | 0,16832 |
| Aiba | 0,13511 | 0,13511 | 0,09109 | 0,03890 | 0,22746 |
| Luong | 0,14572 | 0,14572 | 0,09624 | 0,03941 | 0,24615 |
| Interpolação | 0,08141 | 0,08141 | 0,06381 | 0,04785 | 0,12371 |
| Média | 0,08822 | 0,08822 | 0,07163 | 0,06002 | 0,12705 |
| PySR semente 42 | 0,02453 | 0,02453 | 0,01864 | 0,01805 | 0,03396 |
| PySR semente 43 | 0,04192 | 0,04192 | 0,02847 | 0,00879 | 0,07154 |
| PySR semente 44 | 0,09298 | 0,09298 | 0,06261 | 0,03731 | 0,15216 |
| PySR mediana | 0,04192 | 0,04192 | 0,02847 | 0,01805 | 0,07154 |

Seleções alteradas pela malha de faixa: 0.

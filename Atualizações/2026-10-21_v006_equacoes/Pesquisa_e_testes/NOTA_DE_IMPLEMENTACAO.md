# Escalas e interpretação do controle

O código, congelado no manifesto antes das buscas, usa para definir a amplitude do ruído o máximo do gerador numa malha de 20.001 pontos entre x=0,0001 e x=6. O desvio é 2% desse máximo. Para Monod, esse máximo na malha é 0,75, não a assíntota de 0,8; a expressão “pico verdadeiro” do protocolo deve ser lida como esse máximo de cálculo. Os valores de sigma estão preservados em cada caso e não são estimados a partir dos pontos reservados.

Na apresentação do erro relativo, o denominador será o máximo verdadeiro da malha de avaliação de 401 pontos entre 0,05 e 5, conforme a definição de avaliação do protocolo. Não se confundem essa normalização e a escala usada para gerar o ruído. Nenhum resultado, dado ou parâmetro foi modificado por esta nota.
# Contagem de registros e dados numericamente distintos

O protocolo congelado chama os 60 identificadores `data_id` de conjuntos distintos. Eles são 4 famílias × 5 condições de dados × 3 sementes, mas, nas condições sem ruído, x e y se repetem entre as três sementes. Assim, a contagem correta deve distinguir 60 registros de treinamento, 240 ajustes clássicos executados e o número de pares de arrays x/y numericamente diferentes, calculado na síntese por hash dos valores. As repetições sem ruído não são novas observações nem réplicas experimentais. As condições de mais iterações e biblioteca restrita reutilizam os ajustes já calculados da referência. O código e o protocolo anteriores às buscas não foram alterados para esconder essa imprecisão de redação.

## Conferência da família algébrica

A classificação auxiliar gravada pela busca simplificou coeficientes de ponto flutuante. A auditoria das frentes de Monod revelou que isso pode criar resíduos algébricos espúrios e classificar como diferente uma expressão da própria família. A síntese corrige a análise tratando os dígitos decimais das equações salvas como racionais exatos antes de cancelar fatores e examinar graus e sinais. Não se elimina termo pequeno por tolerância. O relatório mantém a classificação originalmente gravada e a corrigida para cada divergência. Essa correção não altera equações, seleção, coeficientes, previsões, métricas, protocolo congelado ou buscas executadas. A contagem do TCC usa a auditoria exata, não o rótulo auxiliar original.

Uma inspeção retrospectiva das três frentes de Monod de referência examina ainda candidatas não selecionadas. Ela explica o efeito do limite relativo de perda em resíduos já extremamente pequenos. Não reescolhe equações nem constitui uma nova validação independente.


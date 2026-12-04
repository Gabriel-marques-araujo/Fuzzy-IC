# Análise dos controladores fuzzy

Autores: Gabriel Marques e Pedro Otávio.

Todos os números abaixo são calculados pelo `fuzzy_control.py` e registrados nos
CSVs de `artifacts/`. O mapeamento segue as funções de pertinência e regras
transcritas do enunciado. O MRE usa erro relativo absoluto médio sobre os dez alvos
da Tabela 1.

## (a) Controladores e resultados de teste

Foram implementados Mamdani (E mínimo, implicação mínimo, agregação máximo e
centróide em 1.201 pontos) e Sugeno de ordem zero (mesmos antecedentes e
consequentes constantes 0,4; 0,9; 1,5; 2,2; 2,8 m³/s). As dez previsões e erros
estão em `artifacts/base_tests.csv`.

## (b) Erro e comparação

| Medida | Mamdani | Sugeno |
|---|---:|---:|
| MRE (%) | 29.11 | 28.70 |
| MRE s/2 (%) | 17.07 | 17.35 |
| Mediana (%) | 14.06 | 15.14 |
| Pior caso (%) | 137.47 (teste 2) | 130.88 (teste 2) |

Sugeno tem MRE numericamente menor por 0.41
ponto percentual; a diferença é pequena e os controladores vencem em
5 e 5 testes, respectivamente, portanto
não há vencedor robusto nesta amostra. No teste 2 (900 °C, 4,5 atm), só o termo
Temperatura Média está ativo (grau 0,5), e as regras disponíveis conduzem à Vazão
Média Baixa, em torno de 1 m³/s. A saída prevista fica distante do alvo 0,42 m³/s.
Isso demonstra uma discrepância entre o mapeamento especificado e esse valor de
referência, mas não permite determinar sozinho se a causa é o alvo, as regras ou as
funções de pertinência. O teste 7 também tem erro relativo elevado nos dois
modelos. Com os dados disponíveis, não é possível atribuir o MRE total somente ao
controlador ou somente aos valores de referência. Consulte os erros individuais em
`base_tests.csv`.

## (c) Superfícies e curvas de nível

As superfícies 3D e mapas de contorno foram gerados em `surface3d_*.png` e
`contour_*.png`. Eles mostram o mapeamento completo sobre a malha de temperatura e
pressão.

## (d) Matrizes de saída

`matrix_mamdani.csv` e `matrix_sugeno.csv` contêm a malha 10×10; linhas representam
temperatura e colunas pressão. Os extremos dos universos estão incluídos.

## (e) Aproximação pela matriz

Cinco vizinhos dos casos originais foram avaliados diretamente e por interpolação
bilinear. O passo da malha 10×10 é 44.4 °C e 0.89 atm, uma grade
grossa perto de transições das pertinências.

| Modelo | MAE (m³/s) | Máx. | Rel. médio (%) | Dif. base (m³/s) |
|---|---:|---:|---:|---:|
| Mamdani | 0.0684 | 0.1446 | 5.44 | 0.0395 |
| Sugeno | 0.0757 | 0.1714 | 6.02 | 0.0365 |

Os valores são próximos quando a superfície varia suavemente; as maiores
discrepâncias aparecem onde regras/pertinências mudam rapidamente. A comparação
linha a linha, incluindo o teste-base associado, está em `nearby_interpolation.csv`.

## (f) Sensibilidade ao operador E

O mínimo é comparado com produto e Łukasiewicz em toda a matriz para os dois
controladores. Para Mamdani, produto tem média absoluta
0.0082, máximo
0.1137 e RMS
0.0223 m³/s; Łukasiewicz tem, nas
96 células com saída definida,
média 0.0363, máximo
0.3927 e RMS
0.0876 m³/s. Para Sugeno, produto tem média
0.0074, máximo
0.1079 e RMS
0.0204; Łukasiewicz tem média
0.0373, máximo
0.4602 e RMS
0.0943 m³/s nas
96 células definidas.

Nos dez casos da Tabela 1, Łukasiewicz ficou a no máximo 0,01 m³/s do mínimo em
7 casos
Mamdani e 7
Sugeno. Em média, somente
2.3 das nove regras
tiveram força positiva. Isso explica a proximidade em boa parte dos casos:
Łukasiewicz zera antecedentes cuja soma não passa de 1, restando poucas regras que
definem a saída. Na superfície inteira, porém, a diferença média absoluta é maior e
há 4 células sem saída
definida (Mamdani) e 4
(Sugeno); portanto, a semelhança não vale em todo o universo. Células não definidas
são excluídas das métricas e explicitamente contadas. CSVs com valores por
célula/caso e mapas: `operator_comparison_grid.csv`, `operator_base_tests.csv` e
`operator_differences_*.png`. O produto reduz continuamente ativações
intermediárias.

## (g) Defuzzificação

MOM (média dos máximos), SOM (menor máximo) e LOM (maior máximo) foram comparados
ao centróide nas 100 células. As diferenças médias absolutas e máximas estão em
`summary.json`; os valores de cada célula estão em `defuzzification_grid.csv`. SOM
e LOM escolhem extremos do conjunto de máximos, portanto podem produzir mudanças
mais bruscas que o centróide; o perfil fixando pressão é
`defuzzification_profile.png`.

## (h) Monotonicidade

Na malha densa, Mamdani registrou 111 passos de
queda ao variar T e 0 ao variar P; Sugeno
registrou 111 e
0. A maior queda foi
0.01599 m³/s para Mamdani e
0.02028 m³/s para Sugeno, pequenas frente à faixa
total de 3 m³/s. Na região 900–1000 °C, o termo Média da temperatura entra em
transição/decresce enquanto a regra Alta ganha força; o mínimo altera os pesos
relativos e pode deslocar a saída para baixo. A contagem conjunta de vizinhos com T
e P crescentes e vazão decrescente é 0
(Mamdani) e 0 (Sugeno). Essas quedas não
inviabilizam por si só o uso, mas a base deve ser ajustada caso monotonicidade seja
requisito operacional. Curvas: `nonmonotonic_profiles.png`.

## (i) Estabilidade e sensibilidade

Perturbações de ±1% separadas em temperatura e pressão foram aplicadas aos dez
testes. O limite qualitativo adotado é 0,05 m³/s: até esse valor, “suave”; acima,
“sensível”. Em Mamdani, 5 pontos foram sensíveis e
5 suaves; em Sugeno,
5 sensíveis e 5
suaves. O maior salto em temperatura foi
0.436 m³/s em Mamdani
(T≈844.4 °C,
P≈5.8 atm) e
0.444 m³/s em Sugeno
(T≈977.8 °C,
P≈10.2 atm). Diferenças
entre células adjacentes e localizações constam em
`matrix_adjacent_differences.csv` e `summary.json`; mapas em
`stability_adjacent_heatmaps.png`. Os saltos acompanham as transições das
pertinências e a grade de 44,4 °C pode esconder detalhes mais locais. Ruído de
sensor pode causar mudanças perceptíveis, então filtragem e validação na resolução
do controle são necessárias antes do uso industrial.

## (j) Robustez fora do universo

`extrapolation.csv` compara casos extrapolados sem tratamento e com clipping.
Temperatura fora de [800, 1200] °C pode deixar todas as pertinências nulas e
resultar em NaN. As gaussianas de pressão têm suporte infinito, então pressão fora
de [4, 12] atm ainda pode ativar regras e produzir número. Não houve travamento:
clipping às faixas definidas evita NaN, mas deve refletir os limites
físicos/sensores da aplicação.

## Conclusão

O mapeamento fuzzy fornece uma estimativa útil para relacionar as entradas à
abertura de válvula, mas vazão estimada não é, por si só, comando de abertura. A
aplicação exige calibração com dados confiáveis, validação de monotonicidade e
segurança, clipping/ tratamento de falhas, consideração de ruído e conversão
calibrada entre vazão desejada e posição da válvula. O teste 2 evidencia que os
alvos e a base de regras podem não ser compatíveis em todos os pontos.

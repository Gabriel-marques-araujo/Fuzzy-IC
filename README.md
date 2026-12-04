# Avaliação de Sistemas Fuzzy

Implementação e análise de controladores Mamdani e Sugeno de ordem zero para estimar a vazão de saída de uma caldeira a partir de temperatura e pressão, conforme os itens (a)–(j) da avaliação.

**Autores:** Gabriel Marques e Pedro Otávio.

## Requisitos

- Python 3.10 ou superior.
- [uv](https://docs.astral.sh/uv/) para criar o ambiente com as dependências fixadas em `uv.lock`.

## Execução

Na raiz do repositório, instale as versões travadas:

```bash
uv sync --locked
```

Execute os experimentos. O comando calcula as previsões, grava as tabelas e gera os gráficos em `artifacts/`, além de atualizar `ANALISE.md`:

```bash
uv run --locked python fuzzy_control.py
```

O programa usa os dez pares de entrada e valores esperados da Tabela 1 do enunciado. `summary.json` concentra as métricas usadas pela análise.

## Modelos

As entradas são temperatura [800, 1200] °C e pressão [4, 12] atm; a saída é vazão [0, 3] m³/s. A arquitetura tem fuzzificação, inferência, agregação e defuzzificação, usando os conjuntos e nove regras apresentados no enunciado.

### Descrição formal

Universos de discurso: \(T \in [800, 1200]\) °C, \(P \in [4, 12]\) atm e \(V \in [0, 3]\) m³/s. As funções de pertinência adotadas são:

| Variável | Termo | Tipo | Parâmetros |
|---|---|---|---|
| Temperatura | Baixa | Trapezoidal | (800, 800, 850, 900) |
| Temperatura | Média | Triangular | (850, 950, 1050) |
| Temperatura | Alta | Trapezoidal | (1000, 1050, 1200, 1200) |
| Pressão | Baixa | Gaussiana | c = 4, σ = 1 |
| Pressão | Média | Gaussiana | c = 8, σ = 1,5 |
| Pressão | Alta | Gaussiana | c = 12, σ = 1 |
| Vazão | Baixa | Trapezoidal | (0, 0, 0,5, 0,8) |
| Vazão | Média baixa | Triangular | (0,5, 0,9, 1,3) |
| Vazão | Média | Triangular | (1,0, 1,5, 2,0) |
| Vazão | Média alta | Triangular | (1,7, 2,2, 2,6) |
| Vazão | Alta | Trapezoidal | (2,3, 2,6, 3,0, 3,0) |

A base de regras é:

| T \ P | Pressão baixa | Pressão média | Pressão alta |
|---|---|---|---|
| Temperatura baixa | Vazão baixa | Vazão média baixa | Vazão média |
| Temperatura média | Vazão média baixa | Vazão média | Vazão média alta |
| Temperatura alta | Vazão média | Vazão média alta | Vazão alta |

### Mamdani

- E pelo mínimo; implicação pelo mínimo; agregação pelo máximo.
- Defuzzificação pelo centróide numérico em 1.201 pontos no intervalo de vazão.
- Nos experimentos de sensibilidade também compara produto algébrico, Łukasiewicz e a t-norma paramétrica de Yager (p = 2 e p = 4), além de MOM, SOM e LOM. Os métodos alternativos de defuzzificação são aplicados apenas ao Mamdani, pois o Sugeno de ordem zero não possui etapa de defuzzificação.

### Sugeno de ordem zero

- Usa os mesmos antecedentes e a mesma base de regras.
- Consequentes constantes: 0,4; 0,9; 1,5; 2,2 e 2,8 m³/s, escolhidos próximos dos centros/centróides dos conjuntos de vazão correspondentes.
- Saída calculada pela média ponderada das constantes pelas ativações: \(y = \sum \alpha_{ij} c_{ij} / \sum \alpha_{ij}\).

### Convenção da matriz

A malha 10×10 usa 10 pontos igualmente espaçados, incluindo os extremos dos universos (800/1200 °C e 4/12 atm). Isso corresponde a 9 subintervalos e preserva as bordas do domínio na avaliação experimental.

## Resultados principais

Nos dez testes da Tabela 1, o MRE é **29,11% para Mamdani** e **28,70% para Sugeno**, diferença de 0,41 ponto percentual; cada modelo tem menor erro em cinco casos. A análise dos itens (a)–(j), os erros por caso, as medidas de sensibilidade e a localização dos saltos estão em [ANALISE.md](ANALISE.md) e `artifacts/summary.json`. Cada modelo apresenta 111 quedas pequenas de vazão na variação de temperatura entre 900–1000 °C e nenhuma queda ao variar pressão na malha avaliada. A comparação também cobre a t-norma de Yager (p=2 e p=4) e uma checagem conjunta de monotonicidade em malha 41×41. As previsões dos dez casos estão em `artifacts/base_tests.csv`.

## Artefatos

| Caminho | Conteúdo |
| --- | --- |
| `ANALISE.md` | Discussão dos itens a–j e conclusão |
| `artifacts/base_tests.csv` | Saída de cada sistema, erros absolutos e relativos dos dez casos |
| `artifacts/matrix_*.csv` | Matrizes 10×10, linhas de temperatura e colunas de pressão |
| `artifacts/nearby_interpolation.csv` | Cinco novos casos, teste-base relacionado, avaliação direta, bilinear e erros |
| `artifacts/operator_base_tests.csv` | Operadores E nos dez testes e número de regras com força positiva |
| `artifacts/operator_comparison_grid.csv` | Saídas por célula da malha para mínimo, produto e Łukasiewicz |
| `artifacts/operator_differences_*.png` | Mapas produto−mínimo e Łukasiewicz−mínimo por modelo |
| `artifacts/operator_parametric_grid.csv` | Saídas por célula para a t-norma de Yager com p=2 e p=4 |
| `artifacts/operator_parametric_base_tests.csv` | T-norma de Yager nos dez testes, com diferenças para o mínimo |
| `artifacts/operator_parametric_differences_*.png` | Mapas Yager−mínimo por modelo |
| `artifacts/defuzzification_grid.csv` | Centróide, MOM, SOM e LOM nas 100 células |
| `artifacts/defuzzification_profile.png` | Perfil de vazão por temperatura para pressão fixa |
| `artifacts/nonmonotonic_regions.csv` | Passos não monotônicos na malha densa |
| `artifacts/joint_monotonicity.csv` | Passos não monotônicos por eixo e na diagonal T+P em malha 41×41 |
| `artifacts/joint_monotonicity_heatmaps.png` | Mapas da diferença diagonal T+P por modelo |
| `artifacts/monotonicity_profiles.csv` e `nonmonotonic_profiles.png` | Curvas na região de transição e quedas por pressão |
| `artifacts/stability.csv` | Perturbações de ±1% nos dez testes e classificação suave/sensível |
| `artifacts/matrix_adjacent_differences.csv` | Diferenças finitas entre células vizinhas em T e P |
| `artifacts/stability_adjacent_heatmaps.png` | Mapas de calor de diferenças entre vizinhos |
| `artifacts/extrapolation.csv` | Casos fora dos universos, saídas brutas e após clipping |
| `artifacts/surface3d_*.png`, `contour_*.png` | Superfícies 3D e curvas de nível |
| `artifacts/membership_functions.png` | Funções de pertinência das entradas e da saída |
| `artifacts/summary.json` | Resumo numérico usado pela análise |

## Estrutura

```text
Fuzzy-IC/
├── ANALISE.md
├── README.md
├── fuzzy_control.py
├── pyproject.toml
├── uv.lock
└── artifacts/
    ├── base_tests.csv
    ├── contour_mamdani.png
    ├── contour_sugeno.png
    ├── defuzzification_grid.csv
    ├── defuzzification_profile.png
    ├── extrapolation.csv
    ├── joint_monotonicity.csv
    ├── joint_monotonicity_heatmaps.png
    ├── matrix_adjacent_differences.csv
    ├── matrix_mamdani.csv
    ├── matrix_sugeno.csv
    ├── membership_functions.png
    ├── monotonicity_profiles.csv
    ├── nearby_interpolation.csv
    ├── nonmonotonic_profiles.png
    ├── nonmonotonic_regions.csv
    ├── operator_base_tests.csv
    ├── operator_comparison_grid.csv
    ├── operator_differences_mamdani.png
    ├── operator_differences_sugeno.png
    ├── operator_parametric_base_tests.csv
    ├── operator_parametric_differences_mamdani.png
    ├── operator_parametric_differences_sugeno.png
    ├── operator_parametric_grid.csv
    ├── stability.csv
    ├── stability_adjacent_heatmaps.png
    ├── summary.json
    ├── surface3d_mamdani.png
    └── surface3d_sugeno.png
```

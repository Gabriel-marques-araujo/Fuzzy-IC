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

### Mamdani

- E pelo mínimo; implicação pelo mínimo; agregação pelo máximo.
- Defuzzificação pelo centróide numérico em 1.201 pontos no intervalo de vazão.
- Nos experimentos de sensibilidade também compara produto algébrico e Łukasiewicz, além de MOM, SOM e LOM.

### Sugeno de ordem zero

- Usa os mesmos antecedentes e a mesma base de regras.
- Consequentes constantes: 0,4; 0,9; 1,5; 2,2 e 2,8 m³/s.
- Saída calculada pela média ponderada das constantes pelas ativações.

## Resultados principais

Nos dez testes da Tabela 1, o MRE é **29,11% para Mamdani** e **28,70% para Sugeno**, diferença de 0,41 ponto percentual; cada modelo tem menor erro em cinco casos. A análise dos itens (a)–(j), os erros por caso, as medidas de sensibilidade e a localização dos saltos estão em [ANALISE.md](ANALISE.md) e `artifacts/summary.json`. Cada modelo apresenta 111 quedas pequenas de vazão na variação de temperatura entre 900–1000 °C e nenhuma queda ao variar pressão na malha avaliada. As previsões dos dez casos estão em `artifacts/base_tests.csv`.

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
| `artifacts/defuzzification_grid.csv` | Centróide, MOM, SOM e LOM nas 100 células |
| `artifacts/defuzzification_profile.png` | Perfil de vazão por temperatura para pressão fixa |
| `artifacts/nonmonotonic_regions.csv` | Passos não monotônicos na malha densa |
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
FuzzyIC/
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
    ├── stability.csv
    ├── stability_adjacent_heatmaps.png
    ├── summary.json
    ├── surface3d_mamdani.png
    └── surface3d_sugeno.png
```

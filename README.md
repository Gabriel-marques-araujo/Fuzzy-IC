# Avaliação de Sistemas Fuzzy

Implementação e avaliação de dois controladores fuzzy para estimar a vazão de saída de uma caldeira a partir da temperatura e da pressão. O projeto compara os modelos **Mamdani** e **Sugeno de ordem zero**, conforme o enunciado da disciplina.

**Autores:** Gabriel Marques e Pedro Otávio.

## Objetivo

Mapear as entradas Temperatura (800–1200 °C) e Pressão (4–12 atm) para a saída Vazão (0–3 m³/s), usando as funções de pertinência e a base de nove regras fornecidas na avaliação. Os experimentos observam a precisão, a superfície de saída, a aproximação pela malha 10×10, a sensibilidade e o comportamento nas bordas do universo.

## Arquivos do projeto

| Arquivo | Conteúdo |
| --- | --- |
| `fuzzy_control.py` | Implementação dos dois controladores e geração dos resultados |
| `artifacts/` | Tabelas CSV, resumo JSON e imagens geradas pelo código |

## Requisitos

- Python 3.10 ou superior.
- [uv](https://docs.astral.sh/uv/) para gerenciar o ambiente e instalar as dependências travadas em `uv.lock`.

### Instalar o uv

**Windows (PowerShell)**

```powershell
powershell -ExecutionPolicy ByPass -c "irm https://astral.sh/uv/install.ps1 | iex"
```

**Linux ou macOS**

```bash
curl -LsSf https://astral.sh/uv/install.sh | sh
```

## Como executar

Na pasta do projeto, sincronize o ambiente usando as versões do `uv.lock`:

```bash
uv sync --locked
```

Gere as tabelas e os gráficos:

```bash
uv run --locked python fuzzy_control.py
```

O `uv run` usa o ambiente do projeto e instala as dependências declaradas, sem precisar ativar o ambiente virtual manualmente. Os resultados serão gravados em `artifacts/`.

Para atualizar as versões travadas depois de alterar as dependências em `pyproject.toml`:

```bash
uv lock
uv sync --locked
```

## Modelos implementados

### Mamdani

- Conectivo lógico **E**: mínimo.
- Implicação: mínimo.
- Agregação das saídas das regras: máximo.
- Defuzzificação principal: centróide numérico, calculado em 1.201 pontos no intervalo [0, 3] m³/s.

### Sugeno de ordem zero

- Usa os mesmos antecedentes e a mesma base de regras de Mamdani.
- Cada consequente é uma constante: 0,4; 0,9; 1,5; 2,2 ou 2,8 m³/s, conforme o termo de vazão.
- A saída é a média ponderada das constantes pelas forças de ativação das regras.
- As constantes são valores representativos, arredondados a uma casa decimal, dos termos de saída do enunciado.

### Formulação

Para cada combinação de termos de temperatura e pressão, a força de ativação da regra é:

$$\alpha_{ij}=\min\left(\mu_{T_i}(T),\mu_{P_j}(P)\right).$$

No sistema Mamdani, as saídas das regras são truncadas e agregadas por máximo. A vazão crisp é o centróide da função agregada:

$$V^*=\frac{\int_0^3 v\,\mu_{agg}(v)\,dv}{\int_0^3\mu_{agg}(v)\,dv}.$$

No Sugeno de ordem zero, cada regra produz uma constante $c_{ij}$ e a saída é:

$$V^*=\frac{\sum_{i,j}\alpha_{ij}c_{ij}}{\sum_{i,j}\alpha_{ij}}.$$

### Variáveis e funções de pertinência

| Variável | Termo | Função e parâmetros |
| --- | --- | --- |
| Temperatura | Baixa | Trapezoidal (800, 800, 850, 900) |
| Temperatura | Média | Triangular (850, 950, 1050) |
| Temperatura | Alta | Trapezoidal (1000, 1050, 1200, 1200) |
| Pressão | Baixa | Gaussiana, centro 4, σ = 1 |
| Pressão | Média | Gaussiana, centro 8, σ = 1,5 |
| Pressão | Alta | Gaussiana, centro 12, σ = 1 |
| Vazão | Baixa | Trapezoidal (0, 0, 0,5, 0,8) |
| Vazão | Média baixa | Triangular (0,5, 0,9, 1,3) |
| Vazão | Média | Triangular (1,0, 1,5, 2,0) |
| Vazão | Média alta | Triangular (1,7, 2,2, 2,6) |
| Vazão | Alta | Trapezoidal (2,3, 2,6, 3,0, 3,0) |

## Base de regras

As linhas representam a Temperatura e as colunas representam a Pressão. Os números indicam o consequente: 0 = Baixa, 1 = Média baixa, 2 = Média, 3 = Média alta e 4 = Alta.

| Temperatura / Pressão | Baixa | Média | Alta |
| --- | ---: | ---: | ---: |
| Baixa | Baixa | Média baixa | Média |
| Média | Média baixa | Média | Média alta |
| Alta | Média | Média alta | Alta |

## Experimentos e resultados gerados

| Item do roteiro | Resultado |
| --- | --- |
| Saídas para casos de teste | `artifacts/base_tests.csv` |
| Erro relativo médio | Calculado com os valores esperados da Tabela 1 |
| Superfícies 3D e curvas de nível | `artifacts/surface3d_mamdani.png`, `artifacts/surface3d_sugeno.png`, `artifacts/contour_mamdani.png` e `artifacts/contour_sugeno.png` |
| Matrizes 10×10 | `artifacts/matrix_mamdani.csv` e `artifacts/matrix_sugeno.csv` |
| Cinco entradas próximas e interpolação bilinear | `artifacts/nearby_interpolation.csv` |
| Operadores E e defuzzificação | `artifacts/sensitivity.csv` |
| Monotonicidade | `artifacts/nonmonotonic_regions.csv` |
| Perturbações de ±1% | `artifacts/stability.csv` |
| Entradas fora dos limites e clipping | `artifacts/extrapolation.csv` |
| Resumo numérico | `artifacts/summary.json` |

A tabela de testes contém os dez pares de entrada e as vazões esperadas da Tabela 1 do enunciado. O erro relativo de cada caso é `|vazão prevista − vazão esperada| / |vazão esperada| × 100`; o MRE é a média desses dez erros.

A malha 10×10 inclui os extremos dos universos. Seguindo o esquema da avaliação, as linhas das matrizes correspondem à temperatura e as colunas à pressão. A interpolação bilinear estima a vazão entre os pontos da malha e é comparada à avaliação direta do controlador.

### Superfícies de saída

**Mamdani**

![Superfície 3D do controlador Mamdani](artifacts/surface3d_mamdani.png)
![Curvas de nível do controlador Mamdani](artifacts/contour_mamdani.png)

**Sugeno**

![Superfície 3D do controlador Sugeno](artifacts/surface3d_sugeno.png)
![Curvas de nível do controlador Sugeno](artifacts/contour_sugeno.png)

### Sensibilidade

Além do mínimo usado no sistema Mamdani principal, o código compara o produto algébrico e a t-norma de Łukasiewicz para o conectivo E. Também compara o centróide com MOM (média dos máximos), SOM (menor dos máximos) e LOM (maior dos máximos).

## Resultados principais

- Nos dez testes da Tabela 1, o MRE de Mamdani é **29,11%** e o de Sugeno é **28,70%**. Sugeno apresenta o menor MRE por aproximadamente 0,41 ponto percentual.
- A malha densa encontrou 111 passos com queda de vazão em cada modelo ao variar a temperatura entre 900 °C e 1000 °C. Na malha usada, não foram observadas quedas ao variar a pressão.
- Foram aplicadas variações de ±1% separadamente em temperatura e pressão nos pontos de teste. No ponto (1000 °C, 9 atm), a maior variação foi 0,205 m³/s para Mamdani e 0,245 m³/s para Sugeno; a sensibilidade muda conforme a região de operação.
- Temperaturas extrapoladas abaixo de 800 °C ou acima de 1200 °C podem não ativar nenhuma regra. Com clipping aos limites especificados, os controladores voltam a produzir saída.

## Estrutura do projeto

```text
FuzzyIC/
├── .gitignore
├── README.md
├── fuzzy_control.py
├── pyproject.toml
├── uv.lock
└── artifacts/
    ├── base_tests.csv
    ├── contour_mamdani.png
    ├── contour_sugeno.png
    ├── extrapolation.csv
    ├── matrix_mamdani.csv
    ├── matrix_sugeno.csv
    ├── nearby_interpolation.csv
    ├── nonmonotonic_regions.csv
    ├── sensitivity.csv
    ├── stability.csv
    ├── summary.json
    ├── surface3d_mamdani.png
    ├── surface3d_sugeno.png
    ├── surface_mamdani.png
    └── surface_sugeno.png
```


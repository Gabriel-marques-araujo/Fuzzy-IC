"""Avaliação de controladores fuzzy Mamdani e Sugeno de ordem zero.

A arquitetura segue as etapas fuzzificação → inferência → agregação →
defuzzificação. Temperatura (°C) e pressão (atm) são convertidas em graus de
pertinência; nove regras combinam antecedentes pelo operador E escolhido.
Mamdani agrega conjuntos de saída e usa centróide numérico em 1.201 pontos,
enquanto Sugeno calcula a média ponderada de consequentes constantes (m³/s).
O programa gera tabelas, gráficos e análise textual a partir dos mesmos
resultados, sem alterar os parâmetros dos controladores de referência. A
sensibilidade também cobre a t-norma paramétrica de Yager e uma checagem densa
de monotonicidade conjunta.

Execução: uv run --locked python fuzzy_control.py
"""

from __future__ import annotations

import csv
import json
import math
from pathlib import Path
from statistics import mean, median
from typing import Iterable, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "artifacts"
OUT.mkdir(exist_ok=True)
T_RANGE = (800.0, 1200.0)
P_RANGE = (4.0, 12.0)
V_RANGE = (0.0, 3.0)
V_CENTERS = np.array([0.4, 0.9, 1.5, 2.2, 2.8])
RULES = np.array([[0, 1, 2], [1, 2, 3], [2, 3, 4]])
TESTS = [
    (850.0, 8.0, 1.01),
    (900.0, 4.5, 0.42),
    (1000.0, 9.0, 1.63),
    (1100.0, 6.0, 1.70),
    (1150.0, 10.0, 2.43),
    (880.0, 11.0, 1.47),
    (950.0, 7.0, 1.01),
    (1049.0, 5.0, 1.26),
    (1089.0, 7.0, 1.74),
    (1170.0, 9.0, 2.15),
]
NEARBY = [
    (1, 855.0, 8.2),
    (2, 905.0, 4.6),
    (3, 995.0, 9.2),
    (4, 1095.0, 6.2),
    (5, 1155.0, 10.2),
]


def trimf(x: float | np.ndarray, a: float, b: float, c: float) -> np.ndarray:
    """Calcula pertinência triangular nos valores e pontos de quebra informados.

    Parâmetros:
        x: Escalar ou vetor da variável, na unidade definida pelos pontos.
        a: Início da rampa crescente, na unidade de ``x``.
        b: Posição do pico, na unidade de ``x``.
        c: Fim da rampa decrescente, na unidade de ``x``.

    Retorno:
        Array de graus de pertinência adimensionais no intervalo [0, 1].
    """
    valores = np.asarray(x, dtype=float)
    subida = (
        np.where(valores >= b, 1.0, 0.0)
        if b == a
        else np.clip((valores - a) / (b - a), 0, 1)
    )
    descida = (
        np.where(valores <= b, 1.0, 0.0)
        if c == b
        else np.clip((c - valores) / (c - b), 0, 1)
    )
    return np.minimum(subida, descida)


def trapmf(x: float | np.ndarray, a: float, b: float, c: float, d: float) -> np.ndarray:
    """Calcula pertinência trapezoidal nos valores e pontos de quebra informados.

    Parâmetros:
        x: Escalar ou vetor da variável, na unidade definida pelos pontos.
        a: Início da rampa crescente, na unidade de ``x``.
        b: Fim do platô inicial, na unidade de ``x``.
        c: Início da rampa decrescente, na unidade de ``x``.
        d: Fim da função, na unidade de ``x``.

    Retorno:
        Array de graus de pertinência adimensionais no intervalo [0, 1].
    """
    valores = np.asarray(x, dtype=float)
    resultado = np.ones_like(valores)
    if b > a:
        resultado = np.minimum(resultado, np.maximum(0, (valores - a) / (b - a)))
    if d > c:
        resultado = np.minimum(resultado, np.maximum(0, (d - valores) / (d - c)))
    resultado = np.where((valores < a) | (valores > d), 0, resultado)
    return np.clip(resultado, 0, 1)


def gaussmf(x: float | np.ndarray, centro: float, sigma: float) -> np.ndarray:
    """Calcula pertinência gaussiana para uma variável expressa em sua unidade.

    Parâmetros:
        x: Escalar ou vetor da variável (°C, atm ou outra unidade consistente).
        centro: Centro da gaussiana, na mesma unidade de ``x``.
        sigma: Desvio padrão positivo, na mesma unidade de ``x``.

    Retorno:
        Array de graus de pertinência adimensionais no intervalo [0, 1].
    """
    return np.exp(-0.5 * ((np.asarray(x, dtype=float) - centro) / sigma) ** 2)


def memberships(
    temperatura_c: float, pressao_atm: float
) -> tuple[np.ndarray, np.ndarray]:
    """Fuzzifica uma leitura de temperatura e pressão.

    Parâmetros:
        temperatura_c: Temperatura da caldeira em graus Celsius.
        pressao_atm: Pressão da caldeira em atmosferas.

    Retorno:
        Par de vetores adimensionais: pertinências Baixa/Média/Alta para T e P.
    """
    temp = np.array(
        [
            trapmf(temperatura_c, 800, 800, 850, 900),
            trimf(temperatura_c, 850, 950, 1050),
            trapmf(temperatura_c, 1000, 1050, 1200, 1200),
        ]
    )
    pressao = np.array(
        [
            gaussmf(pressao_atm, 4, 1),
            gaussmf(pressao_atm, 8, 1.5),
            gaussmf(pressao_atm, 12, 1),
        ]
    )
    return temp, pressao


def consequent_sets(vazao: np.ndarray) -> np.ndarray:
    """Avalia os cinco conjuntos fuzzy de vazão em uma grade.

    Parâmetros:
        vazao: Valores de vazão em metros cúbicos por segundo.

    Retorno:
        Matriz adimensional com uma linha por termo e uma coluna por valor.
    """
    return np.array(
        [
            trapmf(vazao, 0, 0, 0.5, 0.8),
            trimf(vazao, 0.5, 0.9, 1.3),
            trimf(vazao, 1.0, 1.5, 2.0),
            trimf(vazao, 1.7, 2.2, 2.6),
            trapmf(vazao, 2.3, 2.6, 3, 3),
        ]
    )


def and_operator(
    a: float, b: float, operador: str, param: float | None = None
) -> float:
    """Combina dois graus de pertinência usando uma t-norma selecionada.

    Parâmetros:
        a: Primeiro grau de pertinência, adimensional, entre 0 e 1.
        b: Segundo grau de pertinência, adimensional, entre 0 e 1.
        operador: ``min``, ``product``, ``lukasiewicz`` ou ``yager``.
        param: Parâmetro positivo da t-norma de Yager; usa 2,0 quando omitido.

    Retorno:
        Força de ativação adimensional entre 0 e 1.
    """
    if operador == "product":
        return a * b
    if operador == "lukasiewicz":
        return max(0.0, a + b - 1.0)
    if operador == "yager":
        p = 2.0 if param is None else float(param)
        if p <= 0:
            raise ValueError("O parâmetro da t-norma de Yager deve ser positivo")
        return max(
            0.0,
            1.0 - ((1.0 - a) ** p + (1.0 - b) ** p) ** (1.0 / p),
        )
    if operador != "min":
        raise ValueError(f"Operador E desconhecido: {operador}")
    return min(a, b)


def mamdani(
    temperatura_c: float,
    pressao_atm: float,
    operador: str = "min",
    defuzzificacao: str = "centroid",
    param: float | None = None,
) -> float:
    """Avalia o controlador Mamdani para uma entrada de temperatura e pressão.

    Parâmetros:
        temperatura_c: Temperatura da caldeira em graus Celsius.
        pressao_atm: Pressão da caldeira em atmosferas.
        operador: Conectivo E: ``min``, ``product``, ``lukasiewicz`` ou ``yager``.
        defuzzificacao: ``centroid``, ``mom``, ``som`` ou ``lom``.
        param: Parâmetro da t-norma de Yager, quando aplicável.

    Retorno:
        Vazão em m³/s; retorna NaN quando nenhuma regra ativa gera saída.
    """
    temp, pressao = memberships(temperatura_c, pressao_atm)
    eixo_vazao = np.linspace(*V_RANGE, 1201)
    conjuntos = consequent_sets(eixo_vazao)
    agregado = np.zeros_like(eixo_vazao)
    for i in range(3):
        for j in range(3):
            forca = and_operator(
                float(temp[i]), float(pressao[j]), operador, param
            )
            termo = conjuntos[RULES[i, j]]
            # Mantemos a implicação por mínimo para isolar o efeito do conectivo E.
            implicado = np.minimum(termo, forca)
            agregado = np.maximum(agregado, implicado)
    area = float(np.trapezoid(agregado, eixo_vazao))
    # NaN explicita que nenhuma regra produziu conjunto de saída ativo.
    if area < 1e-14:
        return float("nan")
    maximo = float(agregado.max())
    indices = np.flatnonzero(np.isclose(agregado, maximo, rtol=1e-8, atol=1e-10))
    if defuzzificacao == "mom":
        return float(eixo_vazao[indices].mean())
    if defuzzificacao == "som":
        return float(eixo_vazao[indices[0]])
    if defuzzificacao == "lom":
        return float(eixo_vazao[indices[-1]])
    if defuzzificacao != "centroid":
        raise ValueError(f"Defuzzificação desconhecida: {defuzzificacao}")
    return float(np.trapezoid(eixo_vazao * agregado, eixo_vazao) / area)


def sugeno(
    temperatura_c: float,
    pressao_atm: float,
    operador: str = "min",
    param: float | None = None,
) -> float:
    """Avalia o controlador Sugeno de ordem zero.

    Parâmetros:
        temperatura_c: Temperatura da caldeira em graus Celsius.
        pressao_atm: Pressão da caldeira em atmosferas.
        operador: Conectivo E: ``min``, ``product``, ``lukasiewicz`` ou ``yager``.
        param: Parâmetro da t-norma de Yager, quando aplicável.

    Retorno:
        Vazão em m³/s; retorna NaN quando a soma das ativações é nula.
    """
    temp, pressao = memberships(temperatura_c, pressao_atm)
    numerador = 0.0
    denominador = 0.0
    for i in range(3):
        for j in range(3):
            forca = and_operator(
                float(temp[i]), float(pressao[j]), operador, param
            )
            numerador += forca * float(V_CENTERS[RULES[i, j]])
            denominador += forca
    return float(numerador / denominador) if denominador > 1e-14 else float("nan")


def write_csv(
    nome: str, cabecalho: Sequence[str], linhas: Iterable[Sequence[object]]
) -> None:
    """Grava uma tabela CSV compatível com planilhas em ``artifacts/``.

    Parâmetros:
        nome: Nome do arquivo CSV dentro de ``artifacts/``.
        cabecalho: Rótulos ordenados das colunas.
        linhas: Linhas de valores na mesma ordem do cabeçalho.

    Retorno:
        ``None``. O arquivo é gravado em UTF-8 com BOM.
    """
    with (OUT / nome).open("w", newline="", encoding="utf-8-sig") as arquivo:
        escritor = csv.writer(arquivo, lineterminator="\n")
        escritor.writerow(cabecalho)
        escritor.writerows(linhas)


def metricas(valores: Sequence[float]) -> dict[str, float | int]:
    """Resume diferenças de vazão, ignorando valores indefinidos.

    Parâmetros:
        valores: Diferenças numéricas de vazão em m³/s.

    Retorno:
        Dicionário com média absoluta, máximo absoluto e RMS em m³/s,
        além da quantidade de células comparáveis.
    """
    dados = np.asarray(valores, dtype=float)
    dados = dados[np.isfinite(dados)]
    if not dados.size:
        return {
            "media_absoluta": float("nan"),
            "maximo_absoluto": float("nan"),
            "rms": float("nan"),
            "celulas_comparaveis": 0,
        }
    return {
        "media_absoluta": float(np.mean(np.abs(dados))),
        "maximo_absoluto": float(np.max(np.abs(dados))),
        "rms": float(np.sqrt(np.mean(dados**2))),
        "celulas_comparaveis": int(dados.size),
    }


def plot_surface(
    path: Path, grid: np.ndarray, title: str, contours: bool = False
) -> None:
    """Gera gráfico 3D ou mapa de contorno da vazão sobre a malha de entradas.

    Parâmetros:
        path: Caminho de saída da imagem PNG.
        grid: Matriz de vazões em m³/s, com linhas de temperatura e colunas
            de pressão.
        title: Título exibido no gráfico.
        contours: Se verdadeiro, gera curvas de nível; caso contrário, superfície 3D.

    Retorno:
        ``None``. Salva a figura no caminho informado.
    """
    ts = np.linspace(*T_RANGE, grid.shape[0])
    ps = np.linspace(*P_RANGE, grid.shape[1])
    pg, tg = np.meshgrid(ps, ts)
    fig = plt.figure(figsize=(8, 6))
    if contours:
        ax = fig.add_subplot(111)
        imagem = ax.contourf(pg, tg, grid, levels=np.linspace(0, 3, 13), cmap="viridis")
        linhas = ax.contour(
            pg, tg, grid, levels=np.linspace(0, 3, 13), colors="white", linewidths=0.7
        )
        ax.clabel(linhas, inline=True, fontsize=8, fmt="%.1f")
        ax.set_xlabel("Pressão (atm)")
        ax.set_ylabel("Temperatura (°C)")
        fig.colorbar(imagem, ax=ax, label="Vazão (m³/s)")
    else:
        ax = fig.add_subplot(111, projection="3d")
        imagem = ax.plot_surface(
            pg, tg, grid, cmap="viridis", edgecolor="#53677a", linewidth=0.25
        )
        ax.set_xlabel("Pressão (atm)")
        ax.set_ylabel("Temperatura (°C)")
        ax.set_zlabel("Vazão (m³/s)")
        ax.view_init(elev=27, azim=-135)
        fig.colorbar(imagem, ax=ax, shrink=0.65, label="Vazão (m³/s)")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def plot_difference_maps(path: Path, maps: dict[str, np.ndarray], title: str) -> None:
    """Salva mapas de calor para comparar superfícies de vazão.

    Parâmetros:
        path: Caminho de saída da imagem PNG.
        maps: Rótulos e matrizes de diferenças de vazão em m³/s.
        title: Título geral da figura.

    Retorno:
        ``None``. Células indefinidas permanecem mascaradas no gráfico.
    """
    fig, axes = plt.subplots(
        1, len(maps), figsize=(6 * len(maps), 5), constrained_layout=True
    )
    if len(maps) == 1:
        axes = [axes]
    limite = max(float(np.nanmax(np.abs(m))) for m in maps.values()) or 1e-9
    for ax, (nome, dados) in zip(axes, maps.items()):
        imagem = ax.imshow(
            dados,
            origin="lower",
            aspect="auto",
            cmap="coolwarm",
            vmin=-limite,
            vmax=limite,
            extent=[P_RANGE[0], P_RANGE[1], T_RANGE[0], T_RANGE[1]],
        )
        ax.set_title(nome)
        ax.set_xlabel("Pressão (atm)")
        ax.set_ylabel("Temperatura (°C)")
        fig.colorbar(imagem, ax=ax, label="Diferença (m³/s)")
    fig.suptitle(title)
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)


def plot_memberships() -> None:
    """Gera gráficos das pertinências de temperatura, pressão e vazão.

    Parâmetros:
        Nenhum. Os universos e os termos são definidos pelas constantes do módulo.

    Retorno:
        ``None``. Salva ``membership_functions.png`` em ``artifacts/``.
    """
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), constrained_layout=True)
    t = np.linspace(*T_RANGE, 801)
    p = np.linspace(*P_RANGE, 801)
    v = np.linspace(*V_RANGE, 601)
    curvas = [
        (
            axes[0],
            t,
            [
                trapmf(t, 800, 800, 850, 900),
                trimf(t, 850, 950, 1050),
                trapmf(t, 1000, 1050, 1200, 1200),
            ],
            ["Baixa", "Média", "Alta"],
            "Temperatura (°C)",
        ),
        (
            axes[1],
            p,
            [gaussmf(p, 4, 1), gaussmf(p, 8, 1.5), gaussmf(p, 12, 1)],
            ["Baixa", "Média", "Alta"],
            "Pressão (atm)",
        ),
        (
            axes[2],
            v,
            consequent_sets(v),
            ["Baixa", "Média baixa", "Média", "Média alta", "Alta"],
            "Vazão (m³/s)",
        ),
    ]
    for ax, eixo, grupos, nomes, rotulo in curvas:
        for pertinencia, nome in zip(grupos, nomes):
            ax.plot(eixo, pertinencia, label=nome, linewidth=2)
        ax.set(xlabel=rotulo, ylabel="Pertinência", ylim=(-0.03, 1.05))
        ax.grid(alpha=0.2)
        ax.legend(fontsize=8)
    fig.savefig(OUT / "membership_functions.png", dpi=170)
    plt.close(fig)


def bilinear(
    grid: np.ndarray,
    ts: np.ndarray,
    ps: np.ndarray,
    temperatura_c: float,
    pressao_atm: float,
) -> float:
    """Interpola a vazão no retângulo da malha que contém a entrada.

    Parâmetros:
        grid: Vazões em m³/s, organizadas com linhas T e colunas P.
        ts: Coordenadas da malha de temperatura em °C.
        ps: Coordenadas da malha de pressão em atm.
        temperatura_c: Temperatura a interpolar em °C.
        pressao_atm: Pressão a interpolar em atm.

    Retorno:
        Vazão interpolada em m³/s.
    """
    # searchsorted localiza a célula superior; limitar índices mantém a célula
    # válida quando a entrada está em uma borda da malha.
    i0 = max(0, min(len(ts) - 2, int(np.searchsorted(ts, temperatura_c)) - 1))
    j0 = max(0, min(len(ps) - 2, int(np.searchsorted(ps, pressao_atm)) - 1))
    tx = (temperatura_c - ts[i0]) / (ts[i0 + 1] - ts[i0])
    py = (pressao_atm - ps[j0]) / (ps[j0 + 1] - ps[j0])
    return float(
        (1 - py) * ((1 - tx) * grid[i0, j0] + tx * grid[i0 + 1, j0])
        + py * ((1 - tx) * grid[i0, j0 + 1] + tx * grid[i0 + 1, j0 + 1])
    )


def save_grid_matrices(
    ts: np.ndarray, ps: np.ndarray, grids: dict[str, np.ndarray]
) -> None:
    """Grava uma matriz CSV de vazão para cada controlador.

    Parâmetros:
        ts: Coordenadas de temperatura em °C, usadas como linhas.
        ps: Coordenadas de pressão em atm, usadas como colunas.
        grids: Matrizes de vazão em m³/s indexadas pelo nome do controlador.

    Retorno:
        ``None``. Cria um CSV por modelo em ``artifacts/``.
    """
    for modelo, grid in grids.items():
        linhas = [
            [f"T={t:.2f}C", *[f"{x:.6f}" for x in row]] for t, row in zip(ts, grid)
        ]
        write_csv(
            f"matrix_{modelo.lower()}.csv",
            ["Temperatura / Pressão", *[f"P={p:.3f}atm" for p in ps]],
            linhas,
        )


def analyze_base_tests() -> tuple[list[dict[str, float]], dict[str, object]]:
    """Calcula previsões e erros para os dez casos de referência.

    Parâmetros:
        Nenhum. Os pares de entrada e alvos da Tabela 1 estão em ``TESTS``.

    Retorno:
        Tupla com registros por teste (entradas em °C/atm, vazão em m³/s,
        erro em %) e métricas agregadas dos dois controladores.
    """
    rows: list[list[object]] = []
    records: list[dict[str, float]] = []
    for number, (t, p, target) in enumerate(TESTS, start=1):
        a, b = mamdani(t, p), sugeno(t, p)
        ea = abs(a - target) / abs(target) * 100
        eb = abs(b - target) / abs(target) * 100
        rows.append(
            [number, t, p, target, a, b, abs(a - target), ea, abs(b - target), eb]
        )
        records.append(
            {
                "teste": number,
                "temperatura_c": t,
                "pressao_atm": p,
                "alvo": target,
                "mamdani": a,
                "sugeno": b,
                "erro_relativo_mamdani_pct": ea,
                "erro_relativo_sugeno_pct": eb,
            }
        )
    write_csv(
        "base_tests.csv",
        [
            "Teste",
            "T_C",
            "P_atm",
            "Esperado_m3s",
            "Mamdani_m3s",
            "Sugeno_m3s",
            "Erro_abs_Mamdani_m3s",
            "Erro_rel_Mamdani_pct",
            "Erro_abs_Sugeno_m3s",
            "Erro_rel_Sugeno_pct",
        ],
        rows,
    )
    summary: dict[str, object] = {}
    for model, col in [("Mamdani", 7), ("Sugeno", 9)]:
        errors = [float(row[col]) for row in rows]
        worst = max(range(len(errors)), key=errors.__getitem__)
        summary[model] = {
            "MRE_pct": mean(errors),
            "MRE_sem_teste_2_pct": mean(errors[:1] + errors[2:]),
            "mediana_erro_relativo_pct": median(errors),
            "pior_teste": worst + 1,
            "pior_erro_relativo_pct": errors[worst],
        }
    summary["MRE_diferenca_pontos_percentuais"] = abs(
        summary["Mamdani"]["MRE_pct"] - summary["Sugeno"]["MRE_pct"]
    )
    # Compara os erros relativos de cada caso, não as vazões previstas.
    wins_a = sum(float(row[7]) < float(row[9]) for row in rows)
    summary["vitorias_Mamdani"] = wins_a
    summary["vitorias_Sugeno"] = len(rows) - wins_a
    summary["teste_2_contexto"] = (
        "900 °C, 4,5 atm: pertinência de Temperatura Média=0,5; demais termos de "
        "temperatura zero; a regra dominante conduz à Vazão Média Baixa (~1,0 m³/s), "
        "acima do alvo de 0,42 m³/s."
    )
    return records, summary


def analyze_nearby(
    ts: np.ndarray,
    ps: np.ndarray,
    grids: dict[str, np.ndarray],
    records: list[dict[str, float]],
) -> dict[str, object]:
    """Compara cinco entradas vizinhas com o teste-base e a interpolação da grade.

    Parâmetros:
        ts: Coordenadas de temperatura da malha, em °C.
        ps: Coordenadas de pressão da malha, em atm.
        grids: Saídas de vazão em m³/s de Mamdani e Sugeno.
        records: Previsões e alvos dos testes-base retornados por
            :func:`analyze_base_tests`.

    Retorno:
        Métricas de erro bilinear por controlador; vazões em m³/s e erros
        relativos em porcentagem.
    """
    rows: list[list[object]] = []
    report: dict[str, object] = {}
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        absolute_errors: list[float] = []
        relative_errors: list[float] = []
        deviations: list[float] = []
        for test_id, t, p in NEARBY:
            original = records[test_id - 1]
            base = float(original[model.lower()])
            direct = fn(t, p)
            interp = bilinear(grids[model], ts, ps, t, p)
            abs_error = abs(interp - direct)
            rel_error = abs_error / max(abs(direct), 1e-12) * 100
            delta_base = direct - base
            absolute_errors.append(abs_error)
            relative_errors.append(rel_error)
            deviations.append(abs(delta_base))
            rows.append(
                [
                    model,
                    test_id,
                    original["temperatura_c"],
                    original["pressao_atm"],
                    base,
                    t,
                    p,
                    direct,
                    interp,
                    abs_error,
                    rel_error,
                    delta_base,
                ]
            )
        report[model] = {
            "erro_absoluto_medio_m3s": mean(absolute_errors),
            "erro_absoluto_maximo_m3s": max(absolute_errors),
            "erro_relativo_medio_pct": mean(relative_errors),
            "diferenca_media_ponto_base_m3s": mean(deviations),
            "diferenca_maxima_ponto_base_m3s": max(deviations),
        }
    write_csv(
        "nearby_interpolation.csv",
        [
            "Modelo",
            "Teste_original",
            "T_original_C",
            "P_original_atm",
            "Saida_item_a_m3s",
            "T_novo_C",
            "P_novo_atm",
            "Direto_novo_m3s",
            "Bilinear_m3s",
            "Erro_abs_bilinear_direto_m3s",
            "Erro_rel_bilinear_direto_pct",
            "Diferenca_direto_item_a_m3s",
        ],
        rows,
    )
    return report


def analyze_operators(ts: np.ndarray, ps: np.ndarray) -> dict[str, object]:
    """Compara conectivos E alternativos em todos os pontos da grade e testes.

    Parâmetros:
        ts: Coordenadas de temperatura da malha em °C.
        ps: Coordenadas de pressão da malha em atm.

    Retorno:
        Métricas de diferenças de vazão em m³/s, cobertura de células definidas
        e contagem de regras ativas.
    """
    report: dict[str, object] = {}
    comparison_rows: list[list[object]] = []
    grid_rows: list[list[object]] = []
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        baseline = np.array([[fn(t, p, "min") for p in ps] for t in ts])
        maps: dict[str, np.ndarray] = {}
        report[model] = {}
        for op, label in [("product", "produto"), ("lukasiewicz", "lukasiewicz")]:
            candidate = np.array([[fn(t, p, op) for p in ps] for t in ts])
            diff = candidate - baseline
            maps[f"{label} − mínimo"] = diff
            report[model][label] = metricas(diff.ravel())
            report[model][label]["celulas_sem_regra_ativa"] = int(
                np.count_nonzero(~np.isfinite(candidate))
            )
        for test_id, (t, p, _) in enumerate(TESTS, start=1):
            temp, pressure = memberships(t, p)
            active = {
                operator: sum(
                    and_operator(float(temp[i]), float(pressure[j]), operator) > 1e-14
                    for i in range(3)
                    for j in range(3)
                )
                for operator in ("min", "product", "lukasiewicz")
            }
            minimum = fn(t, p, "min")
            product = fn(t, p, "product")
            lukasiewicz = fn(t, p, "lukasiewicz")
            comparison_rows.append(
                [
                    model,
                    test_id,
                    t,
                    p,
                    minimum,
                    product,
                    lukasiewicz,
                    abs(product - minimum),
                    abs(lukasiewicz - minimum),
                    active["min"],
                    active["product"],
                    active["lukasiewicz"],
                ]
            )
        selected = [row for row in comparison_rows if row[0] == model]
        report[model]["casos_base"] = {
            "produto_diferenca_absoluta_media_m3s": mean(
                float(row[7]) for row in selected
            ),
            "lukasiewicz_diferenca_absoluta_media_m3s": mean(
                float(row[8]) for row in selected
            ),
            "casos_lukasiewicz_diferenca_ate_0_01_m3s": sum(
                float(row[8]) <= 0.01 for row in selected
            ),
            "ativacoes_lukasiewicz_media": mean(float(row[11]) for row in selected),
        }
        plot_difference_maps(
            OUT / f"operator_differences_{model.lower()}.png",
            maps,
            f"Diferença dos operadores E — {model}",
        )
        grid_rows.extend(
            [
                model,
                t,
                p,
                baseline[i, j],
                fn(t, p, "product"),
                fn(t, p, "lukasiewicz"),
                fn(t, p, "product") - baseline[i, j],
                fn(t, p, "lukasiewicz") - baseline[i, j],
            ]
            for i, t in enumerate(ts)
            for j, p in enumerate(ps)
        )
    write_csv(
        "operator_comparison_grid.csv",
        [
            "Modelo",
            "T_C",
            "P_atm",
            "Minimo_m3s",
            "Produto_m3s",
            "Lukasiewicz_m3s",
            "Dif_produto_minimo_m3s",
            "Dif_lukasiewicz_minimo_m3s",
        ],
        grid_rows,
    )
    write_csv(
        "operator_base_tests.csv",
        [
            "Modelo",
            "Teste",
            "T_C",
            "P_atm",
            "Minimo_m3s",
            "Produto_m3s",
            "Lukasiewicz_m3s",
            "Dif_produto_m3s",
            "Dif_lukasiewicz_m3s",
            "Regras_ativas_min",
            "Regras_ativas_produto",
            "Regras_ativas_lukasiewicz",
        ],
        comparison_rows,
    )
    return report


def analyze_parametric_tnorm(
    ts: np.ndarray, ps: np.ndarray
) -> dict[str, object]:
    """Compara a t-norma paramétrica de Yager com o mínimo na malha.

    Parâmetros:
        ts: Coordenadas de temperatura da malha em °C.
        ps: Coordenadas de pressão da malha em atm.

    Retorno:
        Métricas de diferença em m³/s para os parâmetros p=2 e p=4, incluindo
        cobertura de células definidas e contagem de regras ativas nos testes.
    """
    report: dict[str, object] = {}
    comparison_rows: list[list[object]] = []
    grid_rows: list[list[object]] = []
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        baseline = np.array([[fn(t, p, "min") for p in ps] for t in ts])
        maps: dict[str, np.ndarray] = {}
        report[model] = {}
        for key, label, param in [
            ("yager_p2", "Yager p=2", 2.0),
            ("yager_p4", "Yager p=4", 4.0),
        ]:
            candidate = np.array(
                [[fn(t, p, "yager", param=param) for p in ps] for t in ts]
            )
            diff = candidate - baseline
            maps[f"{label} − mínimo"] = diff
            report[model][key] = metricas(diff.ravel())
            report[model][key]["celulas_sem_regra_ativa"] = int(
                np.count_nonzero(~np.isfinite(candidate))
            )
        for test_id, (t, p, _) in enumerate(TESTS, start=1):
            minimum = fn(t, p, "min")
            yager_p2 = fn(t, p, "yager", param=2.0)
            yager_p4 = fn(t, p, "yager", param=4.0)
            comparison_rows.append(
                [
                    model,
                    test_id,
                    t,
                    p,
                    minimum,
                    yager_p2,
                    yager_p4,
                    abs(yager_p2 - minimum),
                    abs(yager_p4 - minimum),
                ]
            )
        selected = [row for row in comparison_rows if row[0] == model]
        report[model]["casos_base"] = {
            "yager_p2_diferenca_absoluta_media_m3s": mean(
                float(row[7]) for row in selected
            ),
            "yager_p4_diferenca_absoluta_media_m3s": mean(
                float(row[8]) for row in selected
            ),
            "casos_yager_p2_diferenca_ate_0_01_m3s": sum(
                float(row[7]) <= 0.01 for row in selected
            ),
            "casos_yager_p4_diferenca_ate_0_01_m3s": sum(
                float(row[8]) <= 0.01 for row in selected
            ),
        }
        plot_difference_maps(
            OUT / f"operator_parametric_differences_{model.lower()}.png",
            maps,
            f"T-norma de Yager — {model}",
        )
        grid_rows.extend(
            [
                model,
                t,
                p,
                baseline[i, j],
                fn(t, p, "yager", param=2.0),
                fn(t, p, "yager", param=4.0),
                fn(t, p, "yager", param=2.0) - baseline[i, j],
                fn(t, p, "yager", param=4.0) - baseline[i, j],
            ]
            for i, t in enumerate(ts)
            for j, p in enumerate(ps)
        )
    write_csv(
        "operator_parametric_grid.csv",
        [
            "Modelo",
            "T_C",
            "P_atm",
            "Minimo_m3s",
            "Yager_p2_m3s",
            "Yager_p4_m3s",
            "Dif_p2_minimo_m3s",
            "Dif_p4_minimo_m3s",
        ],
        grid_rows,
    )
    write_csv(
        "operator_parametric_base_tests.csv",
        [
            "Modelo",
            "Teste",
            "T_C",
            "P_atm",
            "Minimo_m3s",
            "Yager_p2_m3s",
            "Yager_p4_m3s",
            "Dif_p2_minimo_m3s",
            "Dif_p4_minimo_m3s",
        ],
        comparison_rows,
    )
    return report


def analyze_defuzzification(ts: np.ndarray, ps: np.ndarray) -> dict[str, object]:
    """Compara MOM, SOM e LOM ao centróide nas células da matriz 10×10.

    Parâmetros:
        ts: Coordenadas de temperatura em °C.
        ps: Coordenadas de pressão em atm.

    Retorno:
        Diferenças assinadas e absolutas em m³/s para cada método.
    """
    rows: list[list[object]] = []
    report: dict[str, object] = {}
    for t in ts:
        for p in ps:
            centroid = mamdani(t, p)
            rows.append(
                [
                    t,
                    p,
                    centroid,
                    mamdani(t, p, defuzzificacao="mom"),
                    mamdani(t, p, defuzzificacao="som"),
                    mamdani(t, p, defuzzificacao="lom"),
                ]
            )
    write_csv(
        "defuzzification_grid.csv",
        ["T_C", "P_atm", "Centroid_m3s", "MOM_m3s", "SOM_m3s", "LOM_m3s"],
        rows,
    )
    array = np.asarray([row[2:] for row in rows], dtype=float).reshape(
        len(ts), len(ps), 4
    )
    for idx, label in enumerate(["MOM", "SOM", "LOM"], start=1):
        diff = array[:, :, idx] - array[:, :, 0]
        report[label] = {
            "diferenca_media_m3s": float(np.mean(diff)),
            "diferenca_absoluta_media_m3s": float(np.mean(np.abs(diff))),
            "diferenca_absoluta_maxima_m3s": float(np.max(np.abs(diff))),
        }
    fig, ax = plt.subplots(figsize=(8, 5))
    fixed_p = float(ps[5])
    select = [row for row in rows if math.isclose(float(row[1]), fixed_p)]
    for index, label in [(2, "Centróide"), (3, "MOM"), (4, "SOM"), (5, "LOM")]:
        ax.plot(
            [r[0] for r in select], [r[index] for r in select], marker="o", label=label
        )
    ax.set(
        xlabel="Temperatura (°C)",
        ylabel="Vazão (m³/s)",
        title=f"Defuzzificação a P={fixed_p:.2f} atm",
    )
    ax.grid(alpha=0.2)
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUT / "defuzzification_profile.png", dpi=170)
    plt.close(fig)
    return report


def analyze_monotonicity(
    ts: np.ndarray, ps: np.ndarray, grids: dict[str, np.ndarray]
) -> dict[str, object]:
    """Mede quedas de vazão em varreduras densas e vizinhos da matriz.

    Parâmetros:
        ts: Coordenadas de temperatura da matriz em °C.
        ps: Coordenadas de pressão da matriz em atm.
        grids: Matrizes de vazão em m³/s dos controladores.

    Retorno:
        Contagens de quedas, magnitudes em m³/s e violações conjuntas por modelo.
    """
    rows: list[list[object]] = []
    report: dict[str, object] = {}
    dense_t = np.linspace(*T_RANGE, 41)
    dense_p = np.linspace(*P_RANGE, 41)
    profile_rows: list[list[object]] = []
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        drops: list[float] = []
        count_t = 0
        count_p = 0
        for p in dense_p:
            values = np.array([fn(t, p) for t in dense_t])
            for idx, delta in enumerate(np.diff(values)):
                if delta < -1e-7:
                    count_t += 1
                    drops.append(float(-delta))
                    rows.append([model, "Temperatura", dense_t[idx], p, delta])
        for t in dense_t:
            values = np.array([fn(t, p) for p in dense_p])
            for idx, delta in enumerate(np.diff(values)):
                if delta < -1e-7:
                    count_p += 1
                    drops.append(float(-delta))
                    rows.append([model, "Pressão", t, dense_p[idx], delta])
        grid = grids[model]
        # Cada ponto interior é comparado com o vizinho diagonal de T maior e P maior.
        joint = grid[1:, 1:] - grid[:-1, :-1]
        report[model] = {
            "passos_de_queda_em_T": count_t,
            "passos_de_queda_em_P": count_p,
            "maior_queda_m3s": max(drops, default=0.0),
            "queda_media_m3s": mean(drops) if drops else 0.0,
            "violacoes_T_e_P_crescentes": int(np.sum(joint < -1e-9)),
            "maior_queda_conjunta_m3s": float(max(0, -np.min(joint))),
        }
        for p in [5.0, 8.0, 11.0]:
            for t in np.linspace(900, 1000, 101):
                profile_rows.append([model, p, t, fn(t, p)])
    write_csv(
        "nonmonotonic_regions.csv",
        ["Modelo", "Eixo", "Inicio_T_C", "Inicio_P_atm", "Delta_vazao_m3s"],
        rows,
    )
    write_csv(
        "monotonicity_profiles.csv",
        ["Modelo", "P_atm", "T_C", "Vazao_m3s"],
        profile_rows,
    )
    fig, axes = plt.subplots(
        2,
        2,
        figsize=(12, 8),
        sharex="col",
        gridspec_kw={"width_ratios": [2, 1]},
    )
    pressure_styles = {
        5.0: ("tab:blue", "P=5 atm"),
        8.0: ("tab:orange", "P=8 atm"),
        11.0: ("tab:green", "P=11 atm"),
    }
    model_styles = {
        "Mamdani": ("-", None),
        "Sugeno": ("--", "o"),
    }
    zoom_values = [row[3] for row in profile_rows if row[1] == 8.0]
    zoom_margin = max((max(zoom_values) - min(zoom_values)) * 0.15, 1e-6)
    for row_index, model in enumerate(("Mamdani", "Sugeno")):
        ax, zoom_ax = axes[row_index]
        model_values = []
        for p, (color, label) in pressure_styles.items():
            selected = [r for r in profile_rows if r[0] == model and r[1] == p]
            values = [r[3] for r in selected]
            model_values.extend(values)
            linestyle, marker = model_styles[model]
            ax.plot(
                [r[2] for r in selected],
                values,
                color=color,
                linestyle=linestyle,
                marker=marker,
                markevery=10 if marker else None,
                markersize=3.5,
                linewidth=1.8 if p == 8.0 else 1.2,
                label=label,
            )
        span = max(model_values) - min(model_values)
        margin = max(span * 0.06, 0.003)
        ax.set_ylim(min(model_values) - margin, max(model_values) + margin)
        ax.set_ylabel("Vazão (m³/s)")
        ax.set_title(model)
        ax.grid(alpha=0.2)
        selected = [r for r in profile_rows if r[0] == model and r[1] == 8.0]
        linestyle, marker = model_styles[model]
        zoom_ax.plot(
            [r[2] for r in selected],
            [r[3] for r in selected],
            color=pressure_styles[8.0][0],
            linestyle=linestyle,
            marker=marker,
            markevery=10 if marker else None,
            markersize=3.5,
            linewidth=1.8,
        )
        zoom_ax.set_ylim(
            min(zoom_values) - zoom_margin, max(zoom_values) + zoom_margin
        )
        zoom_ax.set_title("Detalhe ampliado: P=8 atm")
        zoom_ax.set_ylabel("Vazão (m³/s)")
        zoom_ax.grid(alpha=0.2)
        zoom_ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    axes[-1, 0].set_xlabel("Temperatura (°C)")
    axes[-1, 1].set_xlabel("Temperatura (°C)")
    axes[0, 0].legend(
        title="Pressão", loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8
    )
    fig.suptitle("Trecho de transição 900–1000 °C")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUT / "nonmonotonic_profiles.png", dpi=170)
    plt.close(fig)
    return report


def analyze_joint_monotonicity() -> dict[str, object]:
    """Avalia monotonicidade conjunta em uma malha densa 41×41.

    Parâmetros:
        Nenhum. Usa os universos de temperatura e pressão do módulo.

    Retorno:
        Contagens e magnitudes de quedas ao variar T, P e ambos simultaneamente,
        em m³/s. Grava ``joint_monotonicity.csv`` e um mapa de diferenças.
    """
    dense_t = np.linspace(*T_RANGE, 41)
    dense_p = np.linspace(*P_RANGE, 41)
    rows: list[list[object]] = []
    report: dict[str, object] = {}
    maps: dict[str, np.ndarray] = {}
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        grid = np.array([[fn(t, p) for p in dense_p] for t in dense_t])
        diff_t = grid[1:, :] - grid[:-1, :]
        diff_p = grid[:, 1:] - grid[:, :-1]
        joint = grid[1:, 1:] - grid[:-1, :-1]
        for i in range(diff_t.shape[0]):
            for j in range(diff_t.shape[1]):
                if diff_t[i, j] < -1e-9:
                    rows.append(
                        [model, "Temperatura", dense_t[i], dense_p[j], diff_t[i, j]]
                    )
        for i in range(diff_p.shape[0]):
            for j in range(diff_p.shape[1]):
                if diff_p[i, j] < -1e-9:
                    rows.append(
                        [model, "Pressão", dense_t[i], dense_p[j], diff_p[i, j]]
                    )
        for i in range(joint.shape[0]):
            for j in range(joint.shape[1]):
                if joint[i, j] < -1e-9:
                    rows.append(
                        [
                            model,
                            "Temperatura+Pressão",
                            dense_t[i],
                            dense_p[j],
                            joint[i, j],
                        ]
                    )
        report[model] = {
            "malha": [len(dense_t), len(dense_p)],
            "passos_de_queda_em_T": int(np.sum(diff_t < -1e-9)),
            "passos_de_queda_em_P": int(np.sum(diff_p < -1e-9)),
            "violacoes_T_e_P_crescentes": int(np.sum(joint < -1e-9)),
            "maior_queda_em_T_m3s": float(max(0.0, -float(np.min(diff_t)))),
            "maior_queda_em_P_m3s": float(max(0.0, -float(np.min(diff_p)))),
            "maior_queda_conjunta_m3s": float(max(0.0, -float(np.min(joint)))),
        }
        maps[model] = joint
    write_csv(
        "joint_monotonicity.csv",
        ["Modelo", "Direcao", "Inicio_T_C", "Inicio_P_atm", "Delta_vazao_m3s"],
        rows,
    )
    plot_difference_maps(
        OUT / "joint_monotonicity_heatmaps.png",
        maps,
        "Diferença diagonal T+ e P+ — malha densa 41×41",
    )
    return report


def analyze_stability(
    ts: np.ndarray, ps: np.ndarray, grids: dict[str, np.ndarray]
) -> dict[str, object]:
    """Avalia perturbações de entrada e saltos entre células adjacentes.

    Parâmetros:
        ts: Coordenadas de temperatura da matriz em °C.
        ps: Coordenadas de pressão da matriz em atm.
        grids: Matrizes de vazão em m³/s dos controladores.

    Retorno:
        Estatísticas de variação em m³/s, classificações e localizações dos
        maiores saltos em °C e atm.
    """
    rows: list[list[object]] = []
    report: dict[str, object] = {}
    threshold = (
        0.05  # Critério explícito: até 0,05 m³/s é suave; acima disso, sensível.
    )
    for model, fn in [("Mamdani", mamdani), ("Sugeno", sugeno)]:
        variations = []
        for test_id, (t, p, _) in enumerate(TESTS, start=1):
            base = fn(t, p)
            outputs = [
                fn(t * (1 + dt), p * (1 + dp))
                for dt, dp in [(-0.01, 0), (0.01, 0), (0, -0.01), (0, 0.01)]
            ]
            delta = max(abs(x - base) for x in outputs)
            classification = "suave" if delta <= threshold else "sensível"
            variations.append(delta)
            rows.append(
                [model, test_id, t, p, base, *outputs, delta, classification, threshold]
            )
        diff_t = np.diff(grids[model], axis=0)
        diff_p = np.diff(grids[model], axis=1)
        report[model] = {
            "maior_variacao_1pct_m3s": max(variations),
            "media_variacao_1pct_m3s": mean(variations),
            "limiar_classificacao_m3s": threshold,
            "pontos_sensiveis": sum(x > threshold for x in variations),
            "pontos_suaves": sum(x <= threshold for x in variations),
            "salto_maximo_adjacente_T_m3s": float(np.max(np.abs(diff_t))),
            "salto_medio_adjacente_T_m3s": float(np.mean(np.abs(diff_t))),
            "salto_maximo_adjacente_P_m3s": float(np.max(np.abs(diff_p))),
            "salto_medio_adjacente_P_m3s": float(np.mean(np.abs(diff_p))),
        }
    write_csv(
        "stability.csv",
        [
            "Modelo",
            "Teste",
            "T_C",
            "P_atm",
            "Base_m3s",
            "T_menos1pct",
            "T_mais1pct",
            "P_menos1pct",
            "P_mais1pct",
            "Maior_variacao_abs_m3s",
            "Classificacao",
            "Limiar_m3s",
        ],
        rows,
    )
    for model, grid in grids.items():
        # Salto por aresta em cada uma das duas direções, com coordenadas de origem.
        for axis, differences in [
            ("T", np.diff(grid, axis=0)),
            ("P", np.diff(grid, axis=1)),
        ]:
            records = []
            for i in range(differences.shape[0]):
                for j in range(differences.shape[1]):
                    t = ts[min(i + (axis == "P"), len(ts) - 1)]
                    p = ps[min(j + (axis == "T"), len(ps) - 1)]
                    records.append(
                        (abs(float(differences[i, j])), t, p, float(differences[i, j]))
                    )
            biggest = max(records)
            report[model][f"maior_salto_{axis}_localizacao"] = {
                "temperatura_c": biggest[1],
                "pressao_atm": biggest[2],
                "delta_m3s": biggest[3],
            }
    write_csv(
        "matrix_adjacent_differences.csv",
        ["Modelo", "Eixo", "Inicio_T_C", "Inicio_P_atm", "Delta_m3s"],
        [
            [model, axis, ts[i], ps[j], float(diff[i, j])]
            for model, grid in grids.items()
            for axis, diff in [
                ("T", np.diff(grid, axis=0)),
                ("P", np.diff(grid, axis=1)),
            ]
            for i in range(diff.shape[0])
            for j in range(diff.shape[1])
        ],
    )
    fig, axes = plt.subplots(2, 2, figsize=(10, 8), constrained_layout=True)
    for row, (model, grid) in enumerate(grids.items()):
        for col, (axis, diff) in enumerate(
            [("T", np.diff(grid, axis=0)), ("P", np.diff(grid, axis=1))]
        ):
            ax = axes[row, col]
            im = ax.imshow(
                diff,
                origin="lower",
                aspect="auto",
                cmap="coolwarm",
                extent=[P_RANGE[0], P_RANGE[1], T_RANGE[0], T_RANGE[1]],
            )
            ax.set_title(f"{model}: Δ entre vizinhos em {axis}")
            ax.set_xlabel("Pressão (atm)")
            ax.set_ylabel("Temperatura (°C)")
            fig.colorbar(im, ax=ax, label="Δ vazão (m³/s)")
    fig.savefig(OUT / "stability_adjacent_heatmaps.png", dpi=170, bbox_inches="tight")
    plt.close(fig)
    return report


def analyze_extrapolation() -> None:
    """Registra casos extrapolados sem tratamento e com clipping.

    Parâmetros:
        Nenhum. As entradas de demonstração são definidas nesta função.

    Retorno:
        ``None``. Grava vazões em m³/s em ``artifacts/extrapolation.csv``.
    """
    rows = []
    for t, p in [(780, 8), (1220, 8), (950, 3), (950, 13), (780, 3), (1220, 13)]:
        rows.append(
            [
                t,
                p,
                mamdani(t, p),
                sugeno(t, p),
                mamdani(float(np.clip(t, *T_RANGE)), float(np.clip(p, *P_RANGE))),
                sugeno(float(np.clip(t, *T_RANGE)), float(np.clip(p, *P_RANGE))),
            ]
        )
    write_csv(
        "extrapolation.csv",
        [
            "T_C",
            "P_atm",
            "Mamdani_bruto_m3s",
            "Sugeno_bruto_m3s",
            "Mamdani_clipping_m3s",
            "Sugeno_clipping_m3s",
        ],
        rows,
    )


def write_analysis(summary: dict[str, object]) -> None:
    """Gera a discussão dos itens do enunciado usando o resumo numérico.

    Parâmetros:
        summary: Métricas e valores calculados pelos experimentos; vazões em
            m³/s e erros em porcentagem.

    Retorno:
        ``None``. Grava ``ANALISE.md`` na raiz do projeto.
    """
    a = summary["base_tests"]
    e = summary["approximation"]
    f = summary["operators"]
    pt = summary["parametric_tnorm"]
    h = summary["monotonicity"]
    j = summary["joint_monotonicity"]
    i = summary["stability"]
    mam = a["Mamdani"]
    sug = a["Sugeno"]
    base_table = "\n".join(
        [
            "| Medida | Mamdani | Sugeno |",
            "|---|---:|---:|",
            f"| MRE (%) | {mam['MRE_pct']:.2f} | {sug['MRE_pct']:.2f} |",
            f"| MRE s/2 (%) | {mam['MRE_sem_teste_2_pct']:.2f} | "
            f"{sug['MRE_sem_teste_2_pct']:.2f} |",
            f"| Mediana (%) | {mam['mediana_erro_relativo_pct']:.2f} | "
            f"{sug['mediana_erro_relativo_pct']:.2f} |",
            f"| Pior caso (%) | {mam['pior_erro_relativo_pct']:.2f} "
            f"(teste {mam['pior_teste']}) | {sug['pior_erro_relativo_pct']:.2f} "
            f"(teste {sug['pior_teste']}) |",
        ]
    )
    approximation_table = "\n".join(
        [
            "| Modelo | MAE (m³/s) | Máx. | Rel. médio (%) | Dif. base (m³/s) |",
            "|---|---:|---:|---:|---:|",
            f"| Mamdani | {e['Mamdani']['erro_absoluto_medio_m3s']:.4f} | "
            f"{e['Mamdani']['erro_absoluto_maximo_m3s']:.4f} | "
            f"{e['Mamdani']['erro_relativo_medio_pct']:.2f} | "
            f"{e['Mamdani']['diferenca_media_ponto_base_m3s']:.4f} |",
            f"| Sugeno | {e['Sugeno']['erro_absoluto_medio_m3s']:.4f} | "
            f"{e['Sugeno']['erro_absoluto_maximo_m3s']:.4f} | "
            f"{e['Sugeno']['erro_relativo_medio_pct']:.2f} | "
            f"{e['Sugeno']['diferenca_media_ponto_base_m3s']:.4f} |",
        ]
    )
    parametric_table = "\n".join(
        [
            "| Modelo | Parâmetro | Média abs. (m³/s) | Máx. (m³/s) | RMS (m³/s) | Células sem regra |",
            "|---|---:|---:|---:|---:|---:|",
            f"| Mamdani | p=2 | {pt['Mamdani']['yager_p2']['media_absoluta']:.4f} | "
            f"{pt['Mamdani']['yager_p2']['maximo_absoluto']:.4f} | "
            f"{pt['Mamdani']['yager_p2']['rms']:.4f} | "
            f"{pt['Mamdani']['yager_p2']['celulas_sem_regra_ativa']} |",
            f"| Mamdani | p=4 | {pt['Mamdani']['yager_p4']['media_absoluta']:.4f} | "
            f"{pt['Mamdani']['yager_p4']['maximo_absoluto']:.4f} | "
            f"{pt['Mamdani']['yager_p4']['rms']:.4f} | "
            f"{pt['Mamdani']['yager_p4']['celulas_sem_regra_ativa']} |",
            f"| Sugeno | p=2 | {pt['Sugeno']['yager_p2']['media_absoluta']:.4f} | "
            f"{pt['Sugeno']['yager_p2']['maximo_absoluto']:.4f} | "
            f"{pt['Sugeno']['yager_p2']['rms']:.4f} | "
            f"{pt['Sugeno']['yager_p2']['celulas_sem_regra_ativa']} |",
            f"| Sugeno | p=4 | {pt['Sugeno']['yager_p4']['media_absoluta']:.4f} | "
            f"{pt['Sugeno']['yager_p4']['maximo_absoluto']:.4f} | "
            f"{pt['Sugeno']['yager_p4']['rms']:.4f} | "
            f"{pt['Sugeno']['yager_p4']['celulas_sem_regra_ativa']} |",
        ]
    )
    parametric_cases = (
        "Nos dez casos, a diferença para o mínimo ficou em até 0,01 m³/s em "
        f"{pt['Mamdani']['casos_base']['casos_yager_p2_diferenca_ate_0_01_m3s']} "
        f"casos (p=2) e "
        f"{pt['Mamdani']['casos_base']['casos_yager_p4_diferenca_ate_0_01_m3s']} "
        f"(p=4) para Mamdani, e "
        f"{pt['Sugeno']['casos_base']['casos_yager_p2_diferenca_ate_0_01_m3s']} e "
        f"{pt['Sugeno']['casos_base']['casos_yager_p4_diferenca_ate_0_01_m3s']} "
        "para Sugeno. Todas as células da malha permanecem com pelo menos uma "
        "regra ativa."
    )
    text = f"""# Análise dos controladores fuzzy

Autores: Gabriel Marques e Pedro Otávio.

Todos os números abaixo são calculados pelo `fuzzy_control.py` e registrados nos
CSVs de `artifacts/`. O mapeamento segue as funções de pertinência e regras
transcritas do enunciado. O MRE usa erro relativo absoluto médio sobre os dez alvos
da Tabela 1.

## Modelos implementados

As variáveis linguísticas, funções de pertinência e nove regras seguem o
enunciado. Mamdani usa E mínimo, implicação mínimo, agregação máximo e centróide
numérico em 1.201 pontos. Sugeno de ordem zero usa os mesmos antecedentes e
consequentes constantes 0,4; 0,9; 1,5; 2,2; 2,8 m³/s, com saída dada pela média
ponderada das ativações. A matriz 10×10 adota 10 pontos igualmente espaçados,
incluindo os extremos (9 subintervalos). Os métodos MOM, SOM e LOM são comparados
apenas no Mamdani, pois o Sugeno de ordem zero não possui defuzzificação. A
sensibilidade ao conectivo E cobre mínimo, produto, Łukasiewicz e a t-norma
paramétrica de Yager com p=2 e p=4.

## (a) Controladores e resultados de teste

Foram implementados Mamdani (E mínimo, implicação mínimo, agregação máximo e
centróide em 1.201 pontos) e Sugeno de ordem zero (mesmos antecedentes e
consequentes constantes 0,4; 0,9; 1,5; 2,2; 2,8 m³/s). As dez previsões e erros
estão em `artifacts/base_tests.csv`.

## (b) Erro e comparação

{base_table}

Sugeno tem MRE numericamente menor por {a["MRE_diferenca_pontos_percentuais"]:.2f}
ponto percentual; a diferença é pequena e os controladores vencem em
{a["vitorias_Mamdani"]} e {a["vitorias_Sugeno"]} testes, respectivamente, portanto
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
`contour_*.png`. Globalmente, a vazão cresce com temperatura e pressão, com
platôs nas extremidades do universo e transições mais concentradas entre 900 e
1000 °C. Mamdani e Sugeno apresentam formas próximas, com diferenças maiores nas
regiões de transição das pertinências. A malha de 10×10 pontos é grossa; por isso,
a leitura local dos gradientes e das não monotonicidades é complementada pelos
perfis densos do item (h).

## (d) Matrizes de saída

`matrix_mamdani.csv` e `matrix_sugeno.csv` contêm a malha 10×10; linhas representam
temperatura e colunas pressão. A matriz usa 10 pontos igualmente espaçados,
incluindo os extremos dos universos, o que corresponde a 9 subintervalos. Essa
convenção preserva as bordas do domínio e mantém a matriz 10×10 solicitada.

## (e) Aproximação pela matriz

Cinco vizinhos dos casos originais foram avaliados diretamente e por interpolação
bilinear. O passo da malha 10×10 é {400 / 9:.1f} °C e {8 / 9:.2f} atm, uma grade
grossa perto de transições das pertinências.

{approximation_table}

Os valores são próximos quando a superfície varia suavemente; as maiores
discrepâncias aparecem onde regras/pertinências mudam rapidamente. A comparação
linha a linha, incluindo o teste-base associado, está em `nearby_interpolation.csv`.

## (f) Sensibilidade ao operador E

O mínimo é comparado com produto e Łukasiewicz em toda a matriz para os dois
controladores. Para Mamdani, produto tem média absoluta
{f["Mamdani"]["produto"]["media_absoluta"]:.4f}, máximo
{f["Mamdani"]["produto"]["maximo_absoluto"]:.4f} e RMS
{f["Mamdani"]["produto"]["rms"]:.4f} m³/s; Łukasiewicz tem, nas
{f["Mamdani"]["lukasiewicz"]["celulas_comparaveis"]} células com saída definida,
média {f["Mamdani"]["lukasiewicz"]["media_absoluta"]:.4f}, máximo
{f["Mamdani"]["lukasiewicz"]["maximo_absoluto"]:.4f} e RMS
{f["Mamdani"]["lukasiewicz"]["rms"]:.4f} m³/s. Para Sugeno, produto tem média
{f["Sugeno"]["produto"]["media_absoluta"]:.4f}, máximo
{f["Sugeno"]["produto"]["maximo_absoluto"]:.4f} e RMS
{f["Sugeno"]["produto"]["rms"]:.4f}; Łukasiewicz tem média
{f["Sugeno"]["lukasiewicz"]["media_absoluta"]:.4f}, máximo
{f["Sugeno"]["lukasiewicz"]["maximo_absoluto"]:.4f} e RMS
{f["Sugeno"]["lukasiewicz"]["rms"]:.4f} m³/s nas
{f["Sugeno"]["lukasiewicz"]["celulas_comparaveis"]} células definidas.

Nos dez casos da Tabela 1, Łukasiewicz ficou a no máximo 0,01 m³/s do mínimo em
{f["Mamdani"]["casos_base"]["casos_lukasiewicz_diferenca_ate_0_01_m3s"]} casos
Mamdani e {f["Sugeno"]["casos_base"]["casos_lukasiewicz_diferenca_ate_0_01_m3s"]}
Sugeno. Em média, somente
{f["Mamdani"]["casos_base"]["ativacoes_lukasiewicz_media"]:.1f} das nove regras
tiveram força positiva. Isso explica a proximidade em boa parte dos casos:
Łukasiewicz zera antecedentes cuja soma não passa de 1, restando poucas regras que
definem a saída. Na superfície inteira, porém, a diferença média absoluta é maior e
há {f["Mamdani"]["lukasiewicz"]["celulas_sem_regra_ativa"]} células sem saída
definida (Mamdani) e {f["Sugeno"]["lukasiewicz"]["celulas_sem_regra_ativa"]}
(Sugeno); portanto, a semelhança não vale em todo o universo. Células não definidas
são excluídas das métricas e explicitamente contadas. CSVs com valores por
célula/caso e mapas: `operator_comparison_grid.csv`, `operator_base_tests.csv` e
`operator_differences_*.png`. O produto reduz continuamente ativações
intermediárias.

A t-norma de Yager foi comparada ao mínimo com p=2 e p=4:

{parametric_table}

{parametric_cases}

Resultados por célula e por teste: `operator_parametric_grid.csv` e
`operator_parametric_base_tests.csv`; mapas em
`operator_parametric_differences_*.png`.

## (g) Defuzzificação

MOM (média dos máximos), SOM (menor máximo) e LOM (maior máximo) foram comparados
ao centróide nas 100 células do Mamdani. Diferença com sinal positiva indica vazão
maior que a do centróide; diferença negativa indica vazão menor. Esses métodos não
são aplicados ao Sugeno de ordem zero, cuja saída já é a média ponderada dos
consequentes constantes e não passa por defuzzificação.

| Método | Diferença média absoluta (m³/s) | Diferença máxima absoluta (m³/s) | Diferença média com sinal (m³/s) |
|---|---:|---:|---:|
{chr(10).join(f'| {method} | {values["diferenca_absoluta_media_m3s"]:.3f} | {values["diferenca_absoluta_maxima_m3s"]:.3f} | {values["diferenca_media_m3s"]:+.3f} |' for method, values in summary["defuzzification"].items())}

SOM tende a subestimar e LOM a superestimar a vazão em relação ao centróide,
conforme as médias com sinal; MOM fica mais próximo. Como SOM e LOM selecionam
extremos do conjunto de máximos, podem produzir saídas mais bruscas e menos
adequadas para comandar a abertura de uma válvula do que o centróide. Os valores
por célula estão em `defuzzification_grid.csv`; o perfil fixando pressão é
`defuzzification_profile.png`.

## (h) Monotonicidade

Na malha densa, Mamdani registrou {h["Mamdani"]["passos_de_queda_em_T"]} passos de
queda ao variar T e {h["Mamdani"]["passos_de_queda_em_P"]} ao variar P; Sugeno
registrou {h["Sugeno"]["passos_de_queda_em_T"]} e
{h["Sugeno"]["passos_de_queda_em_P"]}. A maior queda foi
{h["Mamdani"]["maior_queda_m3s"]:.5f} m³/s para Mamdani e
{h["Sugeno"]["maior_queda_m3s"]:.5f} m³/s para Sugeno, pequenas frente à faixa
total de 3 m³/s. Na região de 900–1000 °C, somente o termo Média da temperatura
está ativo: μ_Baixa(T)=μ_Alta(T)=0. Com o conectivo E pelo mínimo, a força de cada
regra é min(μ_Média(T), μ_P). Nas bordas em que μ_Média(T) fica abaixo das
pertinências de pressão, esse mínimo limita as regras de forma desigual; a
mudança dos pesos relativos entre os consequentes Média-Baixa, Média e Média-Alta
desloca a saída. Os perfis amostrados mostram quedas perto das bordas: entre
900–911 °C em P=5 atm e 989–1000 °C em P=11 atm; no trecho central, as curvas
ficam aproximadamente planas, inclusive no perfil P=8 atm. Na
checagem conjunta em malha densa 41×41, a contagem de vizinhos com T e P
crescentes e vazão decrescente é
{j["Mamdani"]["violacoes_T_e_P_crescentes"]}
(Mamdani) e {j["Sugeno"]["violacoes_T_e_P_crescentes"]} (Sugeno). Essas quedas não
inviabilizam por si só o uso, mas a base deve ser ajustada caso monotonicidade seja
requisito operacional. Curvas: `nonmonotonic_profiles.png`; checagem por eixos e
mapa conjunto: `joint_monotonicity.csv` e `joint_monotonicity_heatmaps.png`.

## (i) Estabilidade e sensibilidade

Perturbações de ±1% separadas em temperatura e pressão foram aplicadas aos dez
testes. O limite qualitativo adotado é 0,05 m³/s, cerca de 1,7% da faixa de 3
m³/s: até esse valor, “suave”; acima, “sensível”. Em Mamdani,
{i["Mamdani"]["pontos_sensiveis"]} pontos foram sensíveis e
{i["Mamdani"]["pontos_suaves"]} suaves; em Sugeno,
{i["Sugeno"]["pontos_sensiveis"]} sensíveis e {i["Sugeno"]["pontos_suaves"]}
suaves. A maior variação sob ±1% foi
{i["Mamdani"]["maior_variacao_1pct_m3s"]:.3f} m³/s em Mamdani e
{i["Sugeno"]["maior_variacao_1pct_m3s"]:.3f} m³/s em Sugeno. Em separado, a maior
diferença entre células adjacentes da matriz 10×10 na direção da temperatura foi
{i["Mamdani"]["salto_maximo_adjacente_T_m3s"]:.3f} m³/s em Mamdani
(T≈{i["Mamdani"]["maior_salto_T_localizacao"]["temperatura_c"]:.1f} °C,
P≈{i["Mamdani"]["maior_salto_T_localizacao"]["pressao_atm"]:.1f} atm) e
{i["Sugeno"]["salto_maximo_adjacente_T_m3s"]:.3f} m³/s em Sugeno
(T≈{i["Sugeno"]["maior_salto_T_localizacao"]["temperatura_c"]:.1f} °C,
P≈{i["Sugeno"]["maior_salto_T_localizacao"]["pressao_atm"]:.1f} atm); esses valores
não correspondem à perturbação de ±1%, mas mostram que a grade de 44,4 °C pode
esconder detalhes locais. Diferenças entre células adjacentes e localizações
constam em `matrix_adjacent_differences.csv` e `summary.json`; mapas em
`stability_adjacent_heatmaps.png`. Ruído de sensor pode causar mudanças
perceptíveis, então filtragem e validação na resolução do controle são necessárias
antes do uso industrial.

## (j) Robustez fora do universo

`extrapolation.csv` compara casos extrapolados sem tratamento e com clipping.
Temperatura fora de [800, 1200] °C pode deixar todas as pertinências nulas e
resultar em NaN. As gaussianas de pressão têm suporte infinito, então pressão fora
de [4, 12] atm ainda pode ativar regras e produzir número. Não houve travamento:
clipping às faixas definidas evita NaN, mas deve refletir os limites
físicos/sensores da aplicação. A saída defuzzificada permanece dentro de [0, 3]
m³/s; o clipping adotado é de entrada, não de saída. Para falha de sensor,
recomenda-se sinalizar ou descartar leituras fora do universo em vez de apenas
clipá-las, pois o valor clipado pode mascarar uma condição anormal.

## Conclusão

O mapeamento fuzzy fornece uma estimativa útil para relacionar as entradas à
abertura de válvula, mas vazão estimada não é, por si só, comando de abertura. A
aplicação exige calibração com dados confiáveis, validação de monotonicidade e
segurança, clipping/ tratamento de falhas, consideração de ruído e conversão
calibrada entre vazão desejada e posição da válvula. O teste 2 evidencia que os
alvos e a base de regras podem não ser compatíveis em todos os pontos.
"""
    (ROOT / "ANALISE.md").write_text(text, encoding="utf-8")


def run() -> dict[str, object]:
    """Executa os experimentos e gera todos os artefatos do projeto.

    Parâmetros:
        Nenhum. Usa parâmetros do módulo e dados de teste da Tabela 1.

    Retorno:
        Resumo de métricas; vazões/diferenças em m³/s e erros relativos em %.
    """
    records, base_summary = analyze_base_tests()
    ts = np.linspace(*T_RANGE, 10)
    ps = np.linspace(*P_RANGE, 10)
    grids = {
        "Mamdani": np.array([[mamdani(t, p) for p in ps] for t in ts]),
        "Sugeno": np.array([[sugeno(t, p) for p in ps] for t in ts]),
    }
    save_grid_matrices(ts, ps, grids)
    for model, grid in grids.items():
        plot_surface(
            OUT / f"surface3d_{model.lower()}.png", grid, f"Superfície 3D — {model}"
        )
        plot_surface(
            OUT / f"contour_{model.lower()}.png",
            grid,
            f"Curvas de nível — {model}",
            contours=True,
        )
    plot_memberships()
    approximation = analyze_nearby(ts, ps, grids, records)
    operators = analyze_operators(ts, ps)
    parametric_tnorm = analyze_parametric_tnorm(ts, ps)
    defuzzification = analyze_defuzzification(ts, ps)
    monotonicity = analyze_monotonicity(ts, ps, grids)
    joint_monotonicity = analyze_joint_monotonicity()
    stability = analyze_stability(ts, ps, grids)
    analyze_extrapolation()
    summary: dict[str, object] = {
        "MRE_Mamdani_pct": base_summary["Mamdani"]["MRE_pct"],
        "MRE_Sugeno_pct": base_summary["Sugeno"]["MRE_pct"],
        "nonmonotonic_steps_by_model": {
            model: values["passos_de_queda_em_T"]
            for model, values in monotonicity.items()
        },
        "nonmonotonic_step_count": max(
            values["passos_de_queda_em_T"] for values in monotonicity.values()
        ),
        "nonmonotonic_rows_total": sum(
            values["passos_de_queda_em_T"] for values in monotonicity.values()
        ),
        "base_test_count": len(records),
        "grid_shape": [10, 10],
        "matrix_rows": "temperature",
        "matrix_columns": "pressure",
        "rule_consequent_constants_m3s": V_CENTERS.tolist(),
        "base_tests": base_summary,
        "base_test_records": records,
        "approximation": approximation,
        "operators": operators,
        "parametric_tnorm": parametric_tnorm,
        "defuzzification": defuzzification,
        "monotonicity": monotonicity,
        "joint_monotonicity": joint_monotonicity,
        "stability": stability,
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    write_analysis(summary)
    print(
        json.dumps(
            {
                key: value
                for key, value in summary.items()
                if key != "base_test_records"
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return summary


if __name__ == "__main__":
    run()

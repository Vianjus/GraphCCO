import argparse
import csv
from collections import defaultdict

import numpy as np

try:
    import pyvista as pv
except ModuleNotFoundError:
    pv = None


CORES_TIPO = {
    "entrada": "#ff0000",      # vermelho
    "bifurcacao": "#0066ff",   # azul
    "terminal": "#00aa00",     # verde
}

MAPA_CORES_RAIO = "viridis"    # cores dos segmentos em funcao do raio
COR_SEM_RAIO = "#808080"       # usado somente quando o CSV nao possui raio valido
COR_DOMINIO = "#808080"        # cinza
COR_ROTULO = "#000000"
JANELA_PADRAO = (1500, 1200)


def _float_linha(linha, chave, padrao=0.0):
    valor = linha.get(chave)
    if valor in (None, ""):
        return padrao
    return float(valor)


def carregar_segmentos(caminho):
    pontos_por_id = {}
    pai_por_id = {}
    filhos_por_id = defaultdict(list)
    segmentos = []

    with open(caminho, newline="", encoding="utf-8") as arquivo:
        leitor = csv.DictReader(arquivo)

        for linha in leitor:
            if "id" in linha and "pai" in linha:
                id_filho = int(linha["id"])
                id_pai = int(linha["pai"])
                ponto_pai = (
                    float(linha["x0"]),
                    float(linha["y0"]),
                    0.0,
                )
                ponto_filho = (
                    float(linha["x1"]),
                    float(linha["y1"]),
                    0.0,
                )
                raio = _float_linha(linha, "raio")
                comprimento = _float_linha(linha, "comprimento")
                fluxo = _float_linha(linha, "fluxo")
                resistencia = _float_linha(linha, "resistencia")
                volume = _float_linha(linha, "volume")
            else:
                id_pai = int(linha["parent_id"])
                id_filho = int(linha["child_id"])
                ponto_pai = (
                    float(linha["x1"]),
                    float(linha["y1"]),
                    0.0,
                )
                ponto_filho = (
                    float(linha["x2"]),
                    float(linha["y2"]),
                    0.0,
                )
                raio = 0.0
                comprimento = float(
                    np.linalg.norm(np.array(ponto_filho) - np.array(ponto_pai))
                )
                fluxo = 0.0
                resistencia = 0.0
                volume = 0.0

            pontos_por_id[id_pai] = ponto_pai
            pontos_por_id[id_filho] = ponto_filho
            pai_por_id[id_filho] = id_pai
            filhos_por_id[id_pai].append(id_filho)
            segmentos.append(
                {
                    "pai": id_pai,
                    "id": id_filho,
                    "p0": ponto_pai,
                    "p1": ponto_filho,
                    "raio": raio,
                    "comprimento": comprimento,
                    "fluxo": fluxo,
                    "resistencia": resistencia,
                    "volume": volume,
                }
            )

    ids_ordenados = sorted(pontos_por_id)
    filhos_ids = set(pai_por_id)
    raizes = sorted(set(ids_ordenados) - filhos_ids)
    raiz_id = raizes[0] if raizes else ids_ordenados[0]

    tipos_por_id = {}
    for id_no in ids_ordenados:
        if id_no == raiz_id:
            tipos_por_id[id_no] = "entrada"
        elif id_no not in filhos_por_id:
            tipos_por_id[id_no] = "terminal"
        else:
            tipos_por_id[id_no] = "bifurcacao"

    indice_por_id = {id_no: indice for indice, id_no in enumerate(ids_ordenados)}
    pontos = np.array([pontos_por_id[id_no] for id_no in ids_ordenados])
    linhas = []

    for segmento in segmentos:
        linhas.extend(
            [
                2,
                indice_por_id[segmento["pai"]],
                indice_por_id[segmento["id"]],
            ]
        )

    return {
        "pontos": pontos,
        "linhas": np.array(linhas),
        "ids": ids_ordenados,
        "indice_por_id": indice_por_id,
        "pontos_por_id": pontos_por_id,
        "tipos_por_id": tipos_por_id,
        "pai_por_id": pai_por_id,
        "filhos_por_id": filhos_por_id,
        "segmentos": segmentos,
        "raiz_id": raiz_id,
    }


def criar_malha_circulo(raio, amostras=240):
    angulos = np.linspace(0.0, 2.0 * np.pi, amostras + 1)
    pontos = np.column_stack(
        (
            raio * np.cos(angulos),
            raio * np.sin(angulos),
            np.zeros_like(angulos),
        )
    )
    linhas = np.hstack(([len(pontos)], np.arange(len(pontos))))

    malha = pv.PolyData()
    malha.points = pontos
    malha.lines = linhas
    return malha


def rotulo_no(id_no, tipo, pai_por_id, filhos_por_id):
    if tipo == "entrada":
        prefixo = "E"
        papel = "entrada"
    elif tipo == "bifurcacao":
        prefixo = "B"
        papel = "bifurcacao"
    else:
        prefixo = "T"
        papel = "terminal"

    partes = [f"{prefixo}{id_no}", papel]

    if id_no in pai_por_id:
        partes.append(f"pai:{pai_por_id[id_no]}")

    filhos = filhos_por_id.get(id_no, [])
    if filhos:
        partes.append("filhos:" + ",".join(str(filho) for filho in filhos))

    return "\n".join(partes)


def adicionar_pontos_por_tipo(plotter, dados):
    pontos_por_id = dados["pontos_por_id"]
    tipos_por_id = dados["tipos_por_id"]

    for tipo, cor in CORES_TIPO.items():
        pontos = [
            pontos_por_id[id_no]
            for id_no, tipo_no in tipos_por_id.items()
            if tipo_no == tipo
        ]
        if not pontos:
            continue

        tamanho = 10 if tipo == "entrada" else 5 if tipo == "bifurcacao" else 6
        plotter.add_points(
            np.array(pontos),
            color=cor,
            point_size=tamanho,
            render_points_as_spheres=False,
            label=tipo,
        )


def limites_escala_raios(dados):
    raios = np.array(
        [segmento["raio"] for segmento in dados["segmentos"] if segmento["raio"] > 0.0],
        dtype=float,
    )

    if len(raios) == 0:
        return raios, None

    menor = float(np.min(raios))
    maior = float(np.max(raios))

    # O PyVista precisa de um intervalo nao degenerado para construir a barra.
    if np.isclose(menor, maior):
        margem = max(abs(menor) * 0.01, 1e-12)
        return raios, (menor - margem, maior + margem)

    return raios, (menor, maior)


def adicionar_malha_colorida_por_raio(
    plotter, malha, raio, limites, mostrar_barra, largura=None
):
    if raio <= 0.0 or limites is None:
        argumentos = {"color": COR_SEM_RAIO}
        if largura is not None:
            argumentos["line_width"] = largura
        plotter.add_mesh(malha, **argumentos)
        return False

    # O mesmo valor e associado a todos os pontos da malha do segmento.
    # Com clim global, segmentos de mesmo raio recebem exatamente a mesma cor.
    malha.point_data["raio"] = np.full(malha.n_points, raio, dtype=float)
    argumentos = {
        "scalars": "raio",
        "cmap": MAPA_CORES_RAIO,
        "clim": limites,
        "show_scalar_bar": mostrar_barra,
        "scalar_bar_args": {
            "title": "Raio do segmento",
            "vertical": True,
            "fmt": "%.2e",
            # A barra fica em uma faixa lateral reservada, fora do domínio.
            "position_x": 0.925,
            "position_y": 0.18,
            "width": 0.018,
            "height": 0.46,
            "title_font_size": 9,
            "label_font_size": 8,
            "n_labels": 4,
        },
    }
    if largura is not None:
        argumentos["line_width"] = largura

    plotter.add_mesh(malha, **argumentos)
    return mostrar_barra


def adicionar_tubos(plotter, dados, raio_dominio, fator_raio):
    menor_raio_visual = max(raio_dominio * 0.0005, 1e-8)
    _, limites = limites_escala_raios(dados)
    barra_adicionada = False

    for segmento in sorted(dados["segmentos"], key=lambda item: item["raio"]):
        p0 = np.array(segmento["p0"])
        p1 = np.array(segmento["p1"])
        linha = pv.Line(p0, p1)
        raio = segmento["raio"]

        if raio > 0.0:
            raio_visual = max(raio * fator_raio, menor_raio_visual)
            malha = linha.tube(radius=raio_visual, n_sides=12, capping=True)
        else:
            malha = linha

        exibiu = adicionar_malha_colorida_por_raio(
            plotter, malha, raio, limites, not barra_adicionada
        )
        barra_adicionada = barra_adicionada or exibiu


def largura_segmento(raio, raios_validos):
    if raio <= 0.0 or len(raios_validos) == 0:
        return 2.0

    menor = float(np.min(raios_validos))
    maior = float(np.max(raios_validos))

    if np.isclose(maior, menor):
        return 3.0

    escala = (np.sqrt(raio) - np.sqrt(menor)) / (np.sqrt(maior) - np.sqrt(menor))
    return 4 + 8 * float(np.clip(escala, 0.0, 1.0))


def adicionar_linhas(plotter, dados):
    raios_validos, limites = limites_escala_raios(dados)
    barra_adicionada = False

    for segmento in sorted(dados["segmentos"], key=lambda item: item["raio"]):
        p0 = np.array(segmento["p0"])
        p1 = np.array(segmento["p1"])
        linha = pv.Line(p0, p1)
        raio = segmento["raio"]
        largura = largura_segmento(raio, raios_validos)

        exibiu = adicionar_malha_colorida_por_raio(
            plotter, linha, raio, limites, not barra_adicionada, largura=largura
        )
        barra_adicionada = barra_adicionada or exibiu


def adicionar_rotulos(plotter, dados):
    pontos = []
    rotulos = []

    for id_no in dados["ids"]:
        pontos.append(dados["pontos_por_id"][id_no])
        rotulos.append(
            rotulo_no(
                id_no,
                dados["tipos_por_id"][id_no],
                dados["pai_por_id"],
                dados["filhos_por_id"],
            )
        )

    plotter.add_point_labels(
        np.array(pontos),
        rotulos,
        point_size=0,
        font_size=9,
        text_color=COR_ROTULO,
        shape=None,
        always_visible=True,
    )


def configurar_camera(plotter, raio):
    """
    Posiciona a árvore à esquerda da imagem e reserva uma faixa lateral
    exclusivamente para a barra de cores.

    A janela é mais larga que alta e o ponto focal da câmera é deslocado
    para a direita. Como consequência, o domínio circular aparece mais à
    esquerda, sem redução excessiva e sem sobreposição com a escala.
    """
    margem_vertical = 1.08
    deslocamento_horizontal = 0.30 * raio

    plotter.view_xy()
    plotter.camera.parallel_projection = True
    plotter.camera_position = [
        (deslocamento_horizontal, 0.0, 1.0),
        (deslocamento_horizontal, 0.0, 0.0),
        (0.0, 1.0, 0.0),
    ]
    plotter.camera.parallel_scale = raio * margem_vertical

    try:
        plotter.enable_anti_aliasing("ssaa")
    except TypeError:
        plotter.enable_anti_aliasing()


def visualizar_arvore(
    caminho,
    raio_informado=None,
    mostrar_rotulos=False,
    modo_limpo=False,
    caminho_exportacao=None,
    fator_raio=0.04,
    usar_tubos=False,
    mostrar_legenda=False,
):
    if pv is None:
        raise SystemExit(
            "PyVista nao esta instalado. Instale com: python -m pip install pyvista"
        )

    dados = carregar_segmentos(caminho)
    pontos = dados["pontos"]
    raio = raio_informado or float(np.max(np.linalg.norm(pontos[:, :2], axis=1)))

    off_screen = caminho_exportacao is not None
    plotter = pv.Plotter(off_screen=off_screen, window_size=JANELA_PADRAO)
    plotter.set_background("white")
    plotter.add_mesh(criar_malha_circulo(raio), color=COR_DOMINIO, line_width=1.5)

    if usar_tubos:
        adicionar_tubos(plotter, dados, raio, fator_raio)
    else:
        adicionar_linhas(plotter, dados)

    if not modo_limpo:
        adicionar_pontos_por_tipo(plotter, dados)

        if mostrar_rotulos:
            adicionar_rotulos(plotter, dados)

        if mostrar_legenda:
            plotter.add_legend(face="rectangle", bcolor="white")

    configurar_camera(plotter, raio)

    if caminho_exportacao:
        plotter.screenshot(caminho_exportacao)
    else:
        plotter.show()


def main():
    parser = argparse.ArgumentParser(
        description="Visualiza a arvore arterial gerada pelo MiniCCO-1."
    )
    parser.add_argument(
        "arquivo",
        nargs="?",
        default="segments.csv",
        help="Arquivo CSV exportado pelo programa em C.",
    )
    parser.add_argument(
        "--raio",
        type=float,
        default=None,
        help="Raio do dominio circular. Por padrao, e inferido pelos pontos.",
    )
    parser.add_argument(
        "--fator-raio",
        type=float,
        default=0.04,
        help="Fator visual aplicado aos raios quando --tubos for usado.",
    )
    parser.add_argument(
        "--tubos",
        action="store_true",
        help="Usa tubos 3D discretos em vez do modo academico 2D.",
    )
    parser.add_argument(
        "--sem-tubos",
        action="store_true",
        help="Mantem a visualizacao em linhas 2D. Este ja e o padrao.",
    )
    parser.add_argument(
        "--rotulos",
        action="store_true",
        help="Exibe rotulos dos nos.",
    )
    parser.add_argument(
        "--sem-rotulos",
        action="store_true",
        help="Oculta rotulos dos nos. Este ja e o padrao.",
    )
    parser.add_argument(
        "--legenda",
        action="store_true",
        help="Exibe legenda dos tipos de nos.",
    )
    parser.add_argument(
        "--limpo",
        action="store_true",
        help="Exibe apenas a arvore e o contorno do dominio.",
    )
    parser.add_argument(
        "--exportar",
        type=str,
        default=None,
        metavar="CAMINHO",
        help="Exporta a visualizacao como imagem no caminho informado.",
    )
    args = parser.parse_args()

    visualizar_arvore(
        args.arquivo,
        args.raio,
        args.rotulos and not args.sem_rotulos,
        args.limpo,
        args.exportar,
        args.fator_raio,
        args.tubos and not args.sem_tubos,
        args.legenda,
    )


if __name__ == "__main__":
    main()
"""
Visualização da árvore gerada pelo MiniCCO-0 usando Python + PyVista.

Disciplina: Algoritmos e Programação Avançada
Professor: Prof. Dr. Rafael Alves Bonfim de Queiroz
Integrantes: Jéssica Machado, Nicolas Mendes, Vinícius Anjos, Lucas Chagas Moreira

Uso:
    python3 visualizar.py segmentos.csv
"""

import csv
import sys

import numpy as np
import pyvista as pv


def carregar_segmentos_csv(caminho):
    """Carrega os segmentos exportados pelo programa C++ em formato CSV."""
    pontos = []
    linhas = []
    indice_ponto = {}

    def obter_indice(x, y):
        """Evita duplicar pontos iguais na malha do PyVista."""
        chave = (round(float(x), 8), round(float(y), 8), 0.0)
        if chave not in indice_ponto:
            indice_ponto[chave] = len(pontos)
            pontos.append(chave)
        return indice_ponto[chave]

    with open(caminho, newline="", encoding="utf-8") as arquivo:
        leitor = csv.DictReader(arquivo)
        for linha in leitor:
            i = obter_indice(linha["x1"], linha["y1"])
            j = obter_indice(linha["x2"], linha["y2"])
            linhas.append([2, i, j])

    return np.array(pontos, dtype=float), np.array(linhas, dtype=np.int_).ravel()


def visualizar(caminho):
    """Monta uma PolyData e exibe os segmentos da árvore em uma janela interativa."""
    pontos, linhas = carregar_segmentos_csv(caminho)

    malha = pv.PolyData()
    malha.points = pontos
    malha.lines = linhas

    plotter = pv.Plotter()
    plotter.add_mesh(malha, line_width=3)
    plotter.add_points(pontos, point_size=8, render_points_as_spheres=True)
    plotter.add_axes()
    plotter.show_grid()
    plotter.show()


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("Uso: python3 visualizar.py segmentos.csv")
        sys.exit(1)

    visualizar(sys.argv[1])

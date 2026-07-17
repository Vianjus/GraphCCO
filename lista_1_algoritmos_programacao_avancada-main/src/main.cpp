/*
 * Lista 1 - MiniCCO-0 - Núcleo Geométrico e Estrutural para Crescimento Arterial Simplificado
 * Disciplina: Algoritmos e Programação Avançada
 * Professor: Prof. Dr. Rafael Alves Bonfim de Queiroz
 * Integrantes: Jéssica Machado, Nicolas Mendes, Vinícius Anjos, Lucas Chagas Moreira
 *
 * Este programa constrói uma árvore arterial simplificada em 2D dentro de um domínio
 * circular, usando conexão por menor custo geométrico e restrições de interseção/distância.
 */

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <vector>

constexpr double EPS_GEOM = 1e-9;
constexpr double DIST_MIN_SEG = 0.05;

struct Point {
    double x, y;
};

struct Segment {
    Point a, b;
    int idA, idB;
};

struct No {
    No* esq;
    No* dir;
    No* pai;
    Point p;
    int id;

    No(Point ponto, int identificador, No* paiNo = nullptr)
        : esq(nullptr), dir(nullptr), pai(paiNo), p(ponto), id(identificador) {}
};

using ptrNo = No*;

struct Candidate {
    ptrNo conexao;
    double custo;
};

// Calcula a distância euclidiana entre dois pontos
double distancia(Point p, Point q) {
    double dx = q.x - p.x;
    double dy = q.y - p.y;
    return std::sqrt(dx * dx + dy * dy);
}

// Calcula a orientação do trio (a, b, c). O sinal indica o sentido do giro
double orientacao(Point a, Point b, Point c) {
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

// Verifica se o ponto c pertence ao segmento ab, considerando tolerância numérica
bool pontoNoSegmento(Point a, Point b, Point c) {
    return std::min(a.x, b.x) - EPS_GEOM <= c.x && c.x <= std::max(a.x, b.x) + EPS_GEOM &&
           std::min(a.y, b.y) - EPS_GEOM <= c.y && c.y <= std::max(a.y, b.y) + EPS_GEOM &&
           std::abs(orientacao(a, b, c)) <= EPS_GEOM;
}

// Testa se dois segmentos se intersectam, incluindo casos colineares
bool segmentosIntersectam(const Segment& s1, const Segment& s2) {
    Point a = s1.a, b = s1.b, c = s2.a, d = s2.b;

    double o1 = orientacao(a, b, c);
    double o2 = orientacao(a, b, d);
    double o3 = orientacao(c, d, a);
    double o4 = orientacao(c, d, b);

    if ((o1 * o2 < -EPS_GEOM) && (o3 * o4 < -EPS_GEOM)) {
        return true;
    }

    if (std::abs(o1) <= EPS_GEOM && pontoNoSegmento(a, b, c)) return true;
    if (std::abs(o2) <= EPS_GEOM && pontoNoSegmento(a, b, d)) return true;
    if (std::abs(o3) <= EPS_GEOM && pontoNoSegmento(c, d, a)) return true;
    if (std::abs(o4) <= EPS_GEOM && pontoNoSegmento(c, d, b)) return true;

    return false;
}

// Calcula a distância mínima entre um ponto e um segmento
double distanciaPontoSegmento(Point p, const Segment& s) {
    double vx = s.b.x - s.a.x;
    double vy = s.b.y - s.a.y;
    double wx = p.x - s.a.x;
    double wy = p.y - s.a.y;
    double len2 = vx * vx + vy * vy;

    if (len2 <= EPS_GEOM) return distancia(p, s.a);

    double t = (wx * vx + wy * vy) / len2;
    t = std::max(0.0, std::min(1.0, t));

    Point proj{s.a.x + t * vx, s.a.y + t * vy};
    return distancia(p, proj);
}

// Calcula uma aproximação da distância entre dois segmentos
double distanciaSegmentoSegmento(const Segment& s1, const Segment& s2) {
    if (segmentosIntersectam(s1, s2)) return 0.0;
    return std::min({distanciaPontoSegmento(s1.a, s2), distanciaPontoSegmento(s1.b, s2),
                     distanciaPontoSegmento(s2.a, s1), distanciaPontoSegmento(s2.b, s1)});
}

// Verifica se um ponto está dentro do domínio circular de raio R
bool dentroDominio(Point p, double R) {
    return p.x * p.x + p.y * p.y <= R * R + EPS_GEOM;
}

// Informa se um nó ainda pode receber filhos na árvore binária.
bool possuiEspacoParaFilho(ptrNo no) {
    return no != nullptr && (no->esq == nullptr || no->dir == nullptr);
}

// Percorre a árvore recursivamente e armazena os ponteiros dos nós encontrados
void coletarNos(ptrNo atual, std::vector<ptrNo>& nos) {
    if (atual == nullptr) return;
    nos.push_back(atual);
    coletarNos(atual->esq, nos);
    coletarNos(atual->dir, nos);
}

// Conta recursivamente as folhas da árvore.
int contarFolhas(ptrNo atual) {
    if (atual == nullptr) return 0;
    if (atual->esq == nullptr && atual->dir == nullptr) return 1;
    return contarFolhas(atual->esq) + contarFolhas(atual->dir);
}

// Calcula recursivamente o comprimento total da árvore
double comprimentoTotal(ptrNo atual) {
    if (atual == nullptr) return 0.0;

    double total = 0.0;
    if (atual->esq != nullptr) {
        total += distancia(atual->p, atual->esq->p) + comprimentoTotal(atual->esq);
    }
    if (atual->dir != nullptr) {
        total += distancia(atual->p, atual->dir->p) + comprimentoTotal(atual->dir);
    }
    return total;
}

// Coleta todos os segmentos existentes na árvore por percurso recursivo
void coletarSegmentos(ptrNo atual, std::vector<Segment>& segmentos) {
    if (atual == nullptr) return;
    if (atual->esq != nullptr) {
        segmentos.push_back({atual->p, atual->esq->p, atual->id, atual->esq->id});
        coletarSegmentos(atual->esq, segmentos);
    }
    if (atual->dir != nullptr) {
        segmentos.push_back({atual->p, atual->dir->p, atual->id, atual->dir->id});
        coletarSegmentos(atual->dir, segmentos);
    }
}

// Gera um ponto aleatório uniformemente distribuído dentro do círculo de raio R
Point gerarPontoAleatorio(double R, std::mt19937& rng) {
    std::uniform_real_distribution<double> angDist(0.0, 2.0 * M_PI);
    std::uniform_real_distribution<double> rDist(0.0, 1.0);

    double theta = angDist(rng);
    double raio = R * std::sqrt(rDist(rng));
    return {raio * std::cos(theta), raio * std::sin(theta)};
}

// Gera candidatos de conexão com todos os nós que ainda possuem espaço para filho
std::vector<Candidate> gerarCandidatos(const std::vector<ptrNo>& nos, Point novoPonto) {
    std::vector<Candidate> candidatos;
    for (ptrNo no : nos) {
        if (possuiEspacoParaFilho(no)) {
            candidatos.push_back({no, distancia(novoPonto, no->p)});
        }
    }

    std::sort(candidatos.begin(), candidatos.end(), [](const Candidate& a, const Candidate& b) {
        return a.custo < b.custo;
    });

    return candidatos;
}

// Valida as restrições geométricas de uma conexão candidata
bool validarConexao(Point novoPonto, ptrNo conexao, double R, const std::vector<Segment>& segmentos) {
    if (!dentroDominio(novoPonto, R)) return false;
    if (!possuiEspacoParaFilho(conexao)) return false;

    Segment novoSegmento{conexao->p, novoPonto, conexao->id, -1};

    for (const Segment& s : segmentos) {
        bool incidenteAoNoConexao = (s.idA == conexao->id || s.idB == conexao->id);

        if (!incidenteAoNoConexao && segmentosIntersectam(novoSegmento, s)) {
            return false;
        }

        if (!incidenteAoNoConexao && distanciaSegmentoSegmento(novoSegmento, s) < DIST_MIN_SEG) {
            return false;
        }
    }

    return true;
}

// Insere um novo nó como filho esquerdo ou direito do nó de conexão selecionado
ptrNo inserirNo(std::vector<std::unique_ptr<No>>& memoriaNos, ptrNo pai, Point p, int id) {
    memoriaNos.push_back(std::make_unique<No>(p, id, pai));
    ptrNo novo = memoriaNos.back().get();

    if (pai->esq == nullptr) {
        pai->esq = novo;
    } else if (pai->dir == nullptr) {
        pai->dir = novo;
    } else {
        return nullptr;
    }

    return novo;
}

// Exporta os segmentos da árvore em CSV, facilitando visualização posterior em Python/PyVista
void exportarCSV(const std::string& nomeArquivo, const std::vector<Segment>& segmentos) {
    std::ofstream out(nomeArquivo);
    if (!out) {
        throw std::runtime_error("Nao foi possivel criar o arquivo de saida: " + nomeArquivo);
    }

    out << "id_origem,id_destino,x1,y1,x2,y2,comprimento\n";
    out << std::fixed << std::setprecision(8);
    for (const Segment& s : segmentos) {
        out << s.idA << ',' << s.idB << ',' << s.a.x << ',' << s.a.y << ','
            << s.b.x << ',' << s.b.y << ',' << distancia(s.a, s.b) << '\n';
    }
}

int main(int argc, char* argv[]) {
    if (argc < 3 || argc > 5) {
        std::cerr << "Uso: " << argv[0] << " Nterm R [semente] [arquivo_saida.csv]\n";
        return 1;
    }

    int Nterm = 0;
    double R = 0.0;

    try {
        Nterm = std::stoi(argv[1]);
        R = std::stod(argv[2]);
    } catch (...) {
        std::cerr << "Erro: Nterm deve ser inteiro e R deve ser numerico.\n";
        return 1;
    }

    if (Nterm <= 0 || R <= 0.0) {
        std::cerr << "Erro: Nterm e R devem ser positivos.\n";
        return 1;
    }

    unsigned int semente = 42;
    if (argc >= 4) {
        try {
            semente = static_cast<unsigned int>(std::stoul(argv[3]));
        } catch (...) {
            std::cerr << "Erro: a semente deve ser um inteiro nao negativo.\n";
            return 1;
        }
    }

    std::string arquivoSaida = "segmentos.csv";
    if (argc == 5) {
        arquivoSaida = argv[4];
    }

    std::mt19937 rng(semente);
    std::vector<std::unique_ptr<No>> memoriaNos;
    memoriaNos.push_back(std::make_unique<No>(Point{0.0, 0.0}, 0, nullptr));
    ptrNo raiz = memoriaNos.front().get();

    int proximoId = 1;
    int inseridos = 0;
    long long conexoesRejeitadas = 0;
    const int maxTentativasPorTerminal = 1000;

    while (inseridos < Nterm) {
        bool inseriu = false;

        for (int tentativa = 0; tentativa < maxTentativasPorTerminal && !inseriu; ++tentativa) {
            Point novoPonto = gerarPontoAleatorio(R, rng);

            std::vector<ptrNo> nos;
            coletarNos(raiz, nos);

            std::vector<Segment> segmentos;
            coletarSegmentos(raiz, segmentos);

            std::vector<Candidate> candidatos = gerarCandidatos(nos, novoPonto);

            for (const Candidate& cand : candidatos) {
                if (validarConexao(novoPonto, cand.conexao, R, segmentos)) {
                    inserirNo(memoriaNos, cand.conexao, novoPonto, proximoId++);
                    inseridos++;
                    inseriu = true;
                    break;
                }
                conexoesRejeitadas++;
            }

            if (!inseriu && candidatos.empty()) {
                conexoesRejeitadas++;
            }
        }

        if (!inseriu) {
            std::cerr << "Aviso: nao foi possivel inserir o terminal " << (inseridos + 1)
                      << " apos muitas tentativas. A construcao sera encerrada.\n";
            break;
        }
    }

    std::vector<Segment> segmentosFinais;
    coletarSegmentos(raiz, segmentosFinais);

    try {
        exportarCSV(arquivoSaida, segmentosFinais);
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }

    std::cout << std::fixed << std::setprecision(4);
    std::cout << "MiniCCO-0 concluido\n";
    std::cout << "Nterm solicitado: " << Nterm << '\n';
    std::cout << "Terminais inseridos: " << inseridos << '\n';
    std::cout << "Raio do dominio: " << R << '\n';
    std::cout << "Numero total de nos: " << memoriaNos.size() << '\n';
    std::cout << "Numero de folhas: " << contarFolhas(raiz) << '\n';
    std::cout << "Comprimento total da arvore: " << comprimentoTotal(raiz) << '\n';
    std::cout << "Numero de conexoes rejeitadas: " << conexoesRejeitadas << '\n';
    std::cout << "Arquivo exportado: " << arquivoSaida << '\n';

    return 0;
}

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#define EPS 1e-9
#define PI 3.14159265358979323846

/* Parâmetros físicos */
#define QPERF 8.33e-6
#define PPERF 1.33e4
#define PTERM 7.98e3
#define MU_DEFAULT 3.6e-3

/* Arquivo de saída */
#define OUTPUT_FILE "segmentos.csv"

typedef struct Point {
  double x, y;
} Point;

typedef struct {
  Point a, b;
} Segment;

typedef struct No {
  struct No *esq;
  struct No *dir;
  struct No *pai;

  int id;
  Point p;

  double raio;
  double comprimento;
  double fluxo;
  double resistencia;
  double volume;

  int qtd_term_distal;
} No;

typedef No *ptrNo;

/* Variáveis globais para compartilhamento de contexto com as assinaturas exigidas */
static double g_qterm = 0.0;
static double g_gamma = 0.0;
static double g_mu = MU_DEFAULT;
static double g_raioDominio = 0.0;
static double g_distancia_minima = 0.0;
static long long g_conexoesTestadas = 0;
static long long g_conexoesRejeitadas = 0;

/* Protótipos das funções exigidas pelo PDF */
double distancia(Point a, Point b);
double calculaComprimento(ptrNo seg);
double calculaResistencia(double mu, double comprimento, double raio);
double calculaVolume(double comprimento, double raio);
double calculaVolumeTotal(ptrNo raiz);
int atualizaQtdTerminaisDistais(ptrNo no);
void atualizaFluxos(ptrNo no, double Qterm);
void atualizaRaiosPorFluxo(ptrNo no, double gamma);
void atualizaGeometriaFisica(ptrNo raiz, double Qterm, double gamma, double mu);
double funcaoCustoVolume(ptrNo raiz);
Point pontoBaricentrico(Point A, Point B, Point C, double alpha, double beta, double lambda);
int pontoDentroTriangulo(Point A, Point B, Point C, Point P);
Point otimizaBifurcacaoPorGrade(ptrNo raiz, Point A, Point B, Point C, int M, double melhorCusto);

/* Protótipos das funções auxiliares internas */
static double distancia_pontos(Point a, Point b);
static Point ponto_medio(Point a, Point b);
static double orientacao(Point a, Point b, Point c);
static int sinal(double valor);
static bool ponto_em_segmento(Point a, Point b, Point p);
static bool segmentos_intersectam(Segment s1, Segment s2);
static double distancia_ponto_segmento(Point p, Segment s);
static double distancia_segmentos(Segment s1, Segment s2);
static bool ponto_no_dominio(Point p, double raio);
static double calcular_distancia_minima_terminal(double raio, int nterm);
static double numero_aleatorio(double minimo, double maximo);
static Point gerar_ponto_no_dominio(double raio);
static ptrNo criar_no(int id, Point p);
static void inicializar_no_temporario(ptrNo no, int id, Point p);
static bool conectar_filho(ptrNo pai, ptrNo filho, char lado);
static char lado_do_filho(ptrNo pai, ptrNo filho);
static bool substituir_filho(ptrNo pai, ptrNo antigo, ptrNo novo);
static int ehFolha(ptrNo no);
static int contar_nos(ptrNo raiz);
static int contar_segmentos(ptrNo raiz);
static int contar_terminais(ptrNo raiz);
static int contar_bifurcacoes(ptrNo raiz);
static double comprimento_total(ptrNo raiz);
static void acumular_raios_segmentos(ptrNo raiz, double *soma, int *quantidade);
static double raio_medio_segmentos(ptrNo raiz);
static double menor_distancia_terminais(ptrNo raiz, Point p, bool *encontrou_terminal);
static double menor_distancia_segmentos(ptrNo raiz, Point p, bool *encontrou_segmento);
static bool gerar_ponto_terminal(ptrNo raiz, double raio, double distancia_minima_terminal, bool longe_da_origem, Point *ponto);
static void preencher_candidatos_segmentos(ptrNo raiz, Point novo_ponto, ptrNo *pais, ptrNo *filhos, double *custos_geometricos, int *quantidade);
static void ordenar_candidatos_por_custo(ptrNo *pais, ptrNo *filhos, double *custos_geometricos, int quantidade);
static bool segmento_ignorado(ptrNo pai, ptrNo child, ptrNo ignorar_pai, ptrNo ignorar_filho);
static bool segmentos_compartilham_no(ptrNo a1, ptrNo b1, ptrNo a2, ptrNo b2);
static ptrNo no_compartilhado(ptrNo a1, ptrNo b1, ptrNo a2, ptrNo b2);
static Point outro_ponto_do_segmento(ptrNo comum, ptrNo n1, ptrNo n2);
static bool intersecao_adjacente_valida(Segment novo, ptrNo novo_a, ptrNo novo_b, Segment existente, ptrNo existente_a, ptrNo existente_b);
static bool validar_novo_segmento_contra_arvore(ptrNo raiz, ptrNo novo_a, ptrNo novo_b, Segment novo_segmento, ptrNo ignorar_pai, ptrNo ignorar_filho, double distancia_minima);
static bool configuracao_geometrica_valida(ptrNo raiz, ptrNo pai, ptrNo filho, ptrNo bifurcacao, ptrNo terminal, double raioDominio, double distancia_minima);
static bool comprimentos_maiores_que_diametros(ptrNo bifurcacao, ptrNo filho, ptrNo terminal);
static void aplicar_bifurcacao_temporaria(ptrNo pai, ptrNo filho, ptrNo bifurcacao, ptrNo terminal, char lado_original);
static void desfazer_bifurcacao_temporaria(ptrNo pai, ptrNo filho, char lado_original);
static ptrNo encontrar_no_por_segmento(ptrNo raiz, Point A, Point B);
static void atualizaComprimentosTemporarios(ptrNo no);
static double calcular_soma_escala_raios(ptrNo no, double gamma);
static void aplicar_constante_escala_raios(ptrNo no, double C_escala, double mu);
static bool inserir_primeiro_terminal(ptrNo raiz, double raio, int *proximoID, double qterm, double gamma, double mu);
static bool inserir_por_bifurcacao(ptrNo pai_candidato, ptrNo filho_candidato, Point ponto_bifurcacao, Point novo_ponto, int *proximoID);
static bool inserir_terminal_por_segmento(ptrNo raiz, Point novo_ponto, double raio, int M, int *proximoID, double qterm, double gamma, double mu);
static bool construir_arvore(ptrNo raiz, int nterm, double raio, double gamma, int M, int *proximoID, double qterm, double mu);
static void exportar_segmento(FILE *arquivo, ptrNo no);
static void exportar_segmentos_rec(FILE *arquivo, ptrNo raiz);
static bool abrir_arquivo_escrita(const char *caminho, FILE **arquivo);
static bool exportar_segmentos_csv(const char *caminho, ptrNo raiz);
static void liberar_arvore(ptrNo raiz);
static bool ler_inteiro_positivo(const char *texto, int *valor);
static bool ler_double_positivo(const char *texto, double *valor);
static bool ler_semente(const char *texto, unsigned int *valor);
static void imprimir_uso(const char *programa);

/* Implementações das funções exigidas pelo PDF */

double distancia(Point a, Point b) {
  double dx = b.x - a.x;
  double dy = b.y - a.y;
  return sqrt(dx * dx + dy * dy);
}

double calculaComprimento(ptrNo seg) {
  if (seg == NULL || seg->pai == NULL) {
    return 0.0;
  }
  return distancia(seg->pai->p, seg->p);
}

double calculaResistencia(double mu, double comprimento, double raio) {
  if (comprimento <= EPS) {
    return 0.0;
  }
  if (raio <= EPS) {
    return INFINITY;
  }
  return 8.0 * mu * comprimento / (PI * pow(raio, 4.0));
}

double calculaVolume(double comprimento, double raio) {
  if (comprimento <= EPS || raio <= EPS) {
    return 0.0;
  }
  return PI * raio * raio * comprimento;
}

double calculaVolumeTotal(ptrNo raiz) {
  if (raiz == NULL) {
    return 0.0;
  }
  return raiz->volume + calculaVolumeTotal(raiz->esq) + calculaVolumeTotal(raiz->dir);
}

int atualizaQtdTerminaisDistais(ptrNo no) {
  if (no == NULL) {
    return 0;
  }
  if (ehFolha(no)) {
    no->qtd_term_distal = (no->pai != NULL) ? 1 : 0;
    return no->qtd_term_distal;
  }
  int qtd_esq = atualizaQtdTerminaisDistais(no->esq);
  int qtd_dir = atualizaQtdTerminaisDistais(no->dir);
  no->qtd_term_distal = qtd_esq + qtd_dir;
  return no->qtd_term_distal;
}

void atualizaFluxos(ptrNo no, double Qterm) {
  if (no == NULL) {
    return;
  }
  no->fluxo = no->qtd_term_distal * Qterm;
  atualizaFluxos(no->esq, Qterm);
  atualizaFluxos(no->dir, Qterm);
}

void atualizaRaiosPorFluxo(ptrNo no, double gamma) {
  if (no == NULL) {
    return;
  }
  if (no->pai != NULL && no->fluxo > 0.0 && gamma > 0.0) {
    no->raio = pow(no->fluxo, 1.0 / gamma);
  } else {
    no->raio = 0.0;
  }
  atualizaRaiosPorFluxo(no->esq, gamma);
  atualizaRaiosPorFluxo(no->dir, gamma);
}

void atualizaGeometriaFisica(ptrNo raiz, double Qterm, double gamma, double mu) {
  atualizaQtdTerminaisDistais(raiz);
  atualizaFluxos(raiz, Qterm);
  atualizaComprimentosTemporarios(raiz);
  atualizaRaiosPorFluxo(raiz, gamma);

  /* Normalização e determinação de C a partir de Delta p = p_perf - p_term */
  double delta_p = PPERF - PTERM;
  double soma_l_q = calcular_soma_escala_raios(raiz, gamma);
  double C_escala = 1.0;
  if (soma_l_q > 0.0 && delta_p > 0.0) {
    C_escala = pow((8.0 * mu * soma_l_q) / (PI * delta_p * QPERF), 0.25);
  }

  aplicar_constante_escala_raios(raiz, C_escala, mu);
}

double funcaoCustoVolume(ptrNo raiz) {
  return calculaVolumeTotal(raiz);
}

Point pontoBaricentrico(Point A, Point B, Point C, double alpha, double beta, double lambda) {
  Point X;
  X.x = alpha * A.x + beta * B.x + lambda * C.x;
  X.y = alpha * A.y + beta * B.y + lambda * C.y;
  return X;
}

int pontoDentroTriangulo(Point A, Point B, Point C, Point P) {
  double area = orientacao(A, B, C);
  if (fabs(area) <= EPS) {
    return 0;
  }
  double alpha = orientacao(P, B, C) / area;
  double beta = orientacao(A, P, C) / area;
  double lambda = orientacao(A, B, P) / area;

  return alpha >= -EPS && beta >= -EPS && lambda >= -EPS && 
         alpha <= 1.0 + EPS && beta <= 1.0 + EPS && lambda <= 1.0 + EPS;
}

Point otimizaBifurcacaoPorGrade(ptrNo raiz, Point A, Point B, Point C, int M, double melhorCusto) {
  Point melhor_ponto = ponto_medio(A, B);
  double custo_minimo = melhorCusto;

  ptrNo filho = encontrar_no_por_segmento(raiz, A, B);
  if (filho == NULL || filho->pai == NULL) {
    return melhor_ponto;
  }
  ptrNo pai = filho->pai;
  char lado_original = lado_do_filho(pai, filho);
  if (lado_original == '\0') {
    return melhor_ponto;
  }

  for (int i = 0; i <= M; i++) {
    for (int j = 0; j <= M - i; j++) {
      double alpha = (double)i / (double)M;
      double beta = (double)j / (double)M;
      double lambda = 1.0 - alpha - beta;
      Point X = pontoBaricentrico(A, B, C, alpha, beta, lambda);
      double custo = INFINITY;

      g_conexoesTestadas++;

      No bifurcacao;
      No terminal;
      inicializar_no_temporario(&bifurcacao, -1, X);
      inicializar_no_temporario(&terminal, -2, C);

      if (!configuracao_geometrica_valida(raiz, pai, filho, &bifurcacao, &terminal, g_raioDominio, g_distancia_minima)) {
        g_conexoesRejeitadas++;
        continue;
      }

      aplicar_bifurcacao_temporaria(pai, filho, &bifurcacao, &terminal, lado_original);
      atualizaGeometriaFisica(raiz, g_qterm, g_gamma, g_mu);

      /* cada um dos tres segmentos da nova
         bifurcacao deve ser estritamente maior que seu diametro. */
      if (comprimentos_maiores_que_diametros(&bifurcacao, filho, &terminal)) {
        custo = funcaoCustoVolume(raiz);
      } else {
        g_conexoesRejeitadas++;
      }

      desfazer_bifurcacao_temporaria(pai, filho, lado_original);

      if (isfinite(custo) && custo < custo_minimo) {
        custo_minimo = custo;
        melhor_ponto = X;
      }
    }
  }

  atualizaGeometriaFisica(raiz, g_qterm, g_gamma, g_mu);
  return melhor_ponto;
}

/* Funções Auxiliares Internas */

static double distancia_pontos(Point a, Point b) { return distancia(a, b); }

static Point ponto_medio(Point a, Point b) {
  Point meio = {(a.x + b.x) / 2.0, (a.y + b.y) / 2.0};
  return meio;
}

static double orientacao(Point a, Point b, Point c) {
  return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

static int sinal(double valor) {
  if (valor > EPS) return 1;
  if (valor < -EPS) return -1;
  return 0;
}

static bool ponto_em_segmento(Point a, Point b, Point p) {
  return p.x >= fmin(a.x, b.x) - EPS && p.x <= fmax(a.x, b.x) + EPS &&
         p.y >= fmin(a.y, b.y) - EPS && p.y <= fmax(a.y, b.y) + EPS &&
         sinal(orientacao(a, b, p)) == 0;
}

static bool segmentos_intersectam(Segment s1, Segment s2) {
  double o1 = orientacao(s1.a, s1.b, s2.a);
  double o2 = orientacao(s1.a, s1.b, s2.b);
  double o3 = orientacao(s2.a, s2.b, s1.a);
  double o4 = orientacao(s2.a, s2.b, s1.b);

  int so1 = sinal(o1);
  int so2 = sinal(o2);
  int so3 = sinal(o3);
  int so4 = sinal(o4);

  if (so1 * so2 < 0 && so3 * so4 < 0) return true;
  if (so1 == 0 && ponto_em_segmento(s1.a, s1.b, s2.a)) return true;
  if (so2 == 0 && ponto_em_segmento(s1.a, s1.b, s2.b)) return true;
  if (so3 == 0 && ponto_em_segmento(s2.a, s2.b, s1.a)) return true;
  if (so4 == 0 && ponto_em_segmento(s2.a, s2.b, s1.b)) return true;
  return false;
}

static double distancia_ponto_segmento(Point p, Segment s) {
  double dx = s.b.x - s.a.x;
  double dy = s.b.y - s.a.y;
  double comprimento_quadrado = dx * dx + dy * dy;

  if (comprimento_quadrado <= EPS) {
    return distancia_pontos(p, s.a);
  }

  double t = ((p.x - s.a.x) * dx + (p.y - s.a.y) * dy) / comprimento_quadrado;
  if (t < 0.0) t = 0.0;
  else if (t > 1.0) t = 1.0;

  Point projecao = {s.a.x + t * dx, s.a.y + t * dy};
  return distancia_pontos(p, projecao);
}

static double distancia_segmentos(Segment s1, Segment s2) {
  if (segmentos_intersectam(s1, s2)) return 0.0;
  double d1 = distancia_ponto_segmento(s1.a, s2);
  double d2 = distancia_ponto_segmento(s1.b, s2);
  double d3 = distancia_ponto_segmento(s2.a, s1);
  double d4 = distancia_ponto_segmento(s2.b, s1);
  return fmin(fmin(d1, d2), fmin(d3, d4));
}

static bool ponto_no_dominio(Point p, double raio) {
  return p.x * p.x + p.y * p.y <= raio * raio + EPS;
}

static double calcular_distancia_minima_terminal(double raio, int nterm) {
  double distancia_por_area = 0.45 * raio * sqrt(PI / (double)nterm);
  double distancia_minima = 0.02 * raio;
  double distancia_maxima = 0.3 * raio;

  if (distancia_por_area < distancia_minima) return distancia_minima;
  if (distancia_por_area > distancia_maxima) return distancia_maxima;
  return distancia_por_area;
}

static double numero_aleatorio(double minimo, double maximo) {
  double t = (double)rand() / (double)RAND_MAX;
  return minimo + t * (maximo - minimo);
}

static Point gerar_ponto_no_dominio(double raio) {
  Point p;
  do {
    p.x = numero_aleatorio(-raio, raio);
    p.y = numero_aleatorio(-raio, raio);
  } while (!ponto_no_dominio(p, raio));
  return p;
}

static ptrNo criar_no(int id, Point p) {
  ptrNo no = malloc(sizeof(No));
  if (no == NULL) return NULL;
  inicializar_no_temporario(no, id, p);
  return no;
}

static void inicializar_no_temporario(ptrNo no, int id, Point p) {
  no->esq = NULL;
  no->dir = NULL;
  no->pai = NULL;
  no->id = id;
  no->p = p;
  no->raio = 0.0;
  no->comprimento = 0.0;
  no->fluxo = 0.0;
  no->resistencia = 0.0;
  no->volume = 0.0;
  no->qtd_term_distal = 0;
}

static bool conectar_filho(ptrNo pai, ptrNo filho, char lado) {
  if (pai == NULL || filho == NULL) return false;
  if (lado == 'E') pai->esq = filho;
  else if (lado == 'D') pai->dir = filho;
  else return false;
  filho->pai = pai;
  return true;
}

static char lado_do_filho(ptrNo pai, ptrNo filho) {
  if (pai == NULL || filho == NULL) return '\0'; // wait, variable typo check: child -> filho
  if (pai == NULL || filho == NULL) return '\0';
  if (pai->esq == filho) return 'E';
  if (pai->dir == filho) return 'D';
  return '\0';
}

static bool substituir_filho(ptrNo pai, ptrNo antigo, ptrNo novo) {
  char lado = lado_do_filho(pai, antigo);
  if (lado == '\0') return false;
  return conectar_filho(pai, novo, lado);
}

static int ehFolha(ptrNo no) {
  return no != NULL && no->esq == NULL && no->dir == NULL;
}

static int contar_nos(ptrNo raiz) {
  if (raiz == NULL) return 0;
  return 1 + contar_nos(raiz->esq) + contar_nos(raiz->dir);
}

static int contar_segmentos(ptrNo raiz) {
  if (raiz == NULL) return 0;
  return (raiz->pai != NULL ? 1 : 0) + contar_segmentos(raiz->esq) + contar_segmentos(raiz->dir);
}

static int contar_terminais(ptrNo raiz) {
  if (raiz == NULL) return 0;
  if (ehFolha(raiz)) return raiz->pai != NULL ? 1 : 0;
  return contar_terminais(raiz->esq) + contar_terminais(raiz->dir);
}

static int contar_bifurcacoes(ptrNo raiz) {
  if (raiz == NULL) return 0;
  return (raiz->pai != NULL && !ehFolha(raiz) ? 1 : 0) +
         contar_bifurcacoes(raiz->esq) + contar_bifurcacoes(raiz->dir);
}

static double comprimento_total(ptrNo raiz) {
  if (raiz == NULL) return 0.0;
  return raiz->comprimento + comprimento_total(raiz->esq) + comprimento_total(raiz->dir);
}

static void acumular_raios_segmentos(ptrNo raiz, double *soma, int *quantidade) {
  if (raiz == NULL) return;
  if (raiz->pai != NULL) {
    *soma += raiz->raio;
    (*quantidade)++;
  }
  acumular_raios_segmentos(raiz->esq, soma, quantidade);
  acumular_raios_segmentos(raiz->dir, soma, quantidade);
}

static double raio_medio_segmentos(ptrNo raiz) {
  double soma = 0.0;
  int quantidade = 0;
  acumular_raios_segmentos(raiz, &soma, &quantidade);
  return quantidade > 0 ? soma / (double)quantidade : 0.0;
}

static double menor_distancia_terminais(ptrNo raiz, Point p, bool *encontrou_terminal) {
  if (raiz == NULL) return INFINITY;
  double melhor = INFINITY;
  if (ehFolha(raiz) && raiz->pai != NULL) {
    *encontrou_terminal = true;
    melhor = distancia_pontos(raiz->p, p);
  }
  double melhor_esq = menor_distancia_terminais(raiz->esq, p, encontrou_terminal);
  double melhor_dir = menor_distancia_terminais(raiz->dir, p, encontrou_terminal);
  return fmin(melhor, fmin(melhor_esq, melhor_dir));
}

static double menor_distancia_segmentos(ptrNo raiz, Point p, bool *encontrou_segmento) {
  if (raiz == NULL) return INFINITY;
  double melhor = INFINITY;
  if (raiz->pai != NULL) {
    Segment segmento = {raiz->pai->p, raiz->p};
    *encontrou_segmento = true;
    melhor = distancia_ponto_segmento(p, segmento);
  }
  melhor = fmin(melhor, menor_distancia_segmentos(raiz->esq, p, encontrou_segmento));
  melhor = fmin(melhor, menor_distancia_segmentos(raiz->dir, p, encontrou_segmento));
  return melhor;
}

static bool gerar_ponto_terminal(ptrNo raiz, double raio, double distancia_minima_terminal, bool longe_da_origem, Point *ponto) {
  Point origem = {0.0, 0.0};
  double distancia_minima_origem = 0.35 * raio;
  double distancia_minima_entrada = 0.4 * raio;
  double distancia_minima_segmento = 0.01 * raio;
  Point melhor_ponto = {0.0, 0.0};
  double melhor_score = -1.0;
  int candidatos_validos = 0;

  for (int tentativa = 0; tentativa < 50000; tentativa++) {
    Point candidato = gerar_ponto_no_dominio(raio);
    bool encontrou_terminal = false;
    bool encontrou_segmento = false;

    if (longe_da_origem && distancia_pontos(candidato, origem) < distancia_minima_origem) continue;
    if (longe_da_origem && distancia_pontos(candidato, raiz->p) < distancia_minima_entrada) continue;

    double distancia_terminais = menor_distancia_terminais(raiz, candidato, &encontrou_terminal);
    if (!encontrou_terminal) distancia_terminais = distancia_pontos(candidato, raiz->p);
    if (distancia_terminais < distancia_minima_terminal) continue;

    double distancia_segmentos_arvore = menor_distancia_segmentos(raiz, candidato, &encontrou_segmento);
    if (encontrou_segmento && distancia_segmentos_arvore < distancia_minima_segmento) continue;
    if (!encontrou_segmento) distancia_segmentos_arvore = 0.0;

    double score = distancia_terminais + 0.35 * distancia_segmentos_arvore;
    if (score > melhor_score) {
      melhor_score = score;
      melhor_ponto = candidato;
    }

    candidatos_validos++;
    if (candidatos_validos >= 512) {
      *ponto = melhor_ponto;
      return true;
    }
  }

  if (candidatos_validos > 0) {
    *ponto = melhor_ponto;
    return true;
  }
  return false;
}

static void preencher_candidatos_segmentos(ptrNo raiz, Point novo_ponto, ptrNo *pais, ptrNo *filhos, double *custos_geometricos, int *quantidade) {
  if (raiz == NULL) return;
  if (raiz->pai != NULL) {
    Segment segmento = {raiz->pai->p, raiz->p};
    pais[*quantidade] = raiz->pai;
    filhos[*quantidade] = raiz;
    custos_geometricos[*quantidade] = distancia_ponto_segmento(novo_ponto, segmento);
    (*quantidade)++;
  }
  preencher_candidatos_segmentos(raiz->esq, novo_ponto, pais, filhos, custos_geometricos, quantidade);
  preencher_candidatos_segmentos(raiz->dir, novo_ponto, pais, filhos, custos_geometricos, quantidade);
}

static void ordenar_candidatos_por_custo(ptrNo *pais, ptrNo *filhos, double *custos_geometricos, int quantidade) {
  for (int i = 0; i < quantidade - 1; i++) {
    int menor = i;
    for (int j = i + 1; j < quantidade; j++) {
      if (custos_geometricos[j] < custos_geometricos[menor]) menor = j;
    }
    if (menor != i) {
      ptrNo pai_tmp = pais[i];
      ptrNo filho_tmp = filhos[i];
      double custo_tmp = custos_geometricos[i];
      pais[i] = pais[menor];
      filhos[i] = filhos[menor];
      custos_geometricos[i] = custos_geometricos[menor];
      pais[menor] = pai_tmp;
      filhos[menor] = filho_tmp;
      custos_geometricos[menor] = custo_tmp;
    }
  }
}

static bool segmento_ignorado(ptrNo pai, ptrNo child, ptrNo ignorar_pai, ptrNo ignorar_filho) {
  return pai == ignorar_pai && child == ignorar_filho;
}

static bool segmentos_compartilham_no(ptrNo a1, ptrNo b1, ptrNo a2, ptrNo b2) {
  return a1 == a2 || a1 == b2 || b1 == a2 || b1 == b2;
}

static ptrNo no_compartilhado(ptrNo a1, ptrNo b1, ptrNo a2, ptrNo b2) {
  if (a1 == a2 || a1 == b2) return a1;
  if (b1 == a2 || b1 == b2) return b1;
  return NULL;
}

static Point outro_ponto_do_segmento(ptrNo comum, ptrNo n1, ptrNo n2) {
  return comum == n1 ? n2->p : n1->p;
}

static bool intersecao_adjacente_valida(Segment novo, ptrNo novo_a, ptrNo novo_b, Segment existente, ptrNo existente_a, ptrNo existente_b) {
  ptrNo comum = no_compartilhado(novo_a, novo_b, existente_a, existente_b);
  if (comum == NULL) return false;
  Point comum_p = comum->p;
  Point outro_novo = outro_ponto_do_segmento(comum, novo_a, novo_b);
  Point outro_existente = outro_ponto_do_segmento(comum, existente_a, existente_b);

  if (ponto_em_segmento(existente.a, existente.b, outro_novo) && distancia_pontos(outro_novo, comum_p) > EPS) return false;
  if (ponto_em_segmento(novo.a, novo.b, outro_existente) && distancia_pontos(outro_existente, comum_p) > EPS) return false;
  return true;
}

static bool validar_novo_segmento_contra_arvore(ptrNo raiz, ptrNo novo_a, ptrNo novo_b, Segment novo_segmento, ptrNo ignorar_pai, ptrNo ignorar_filho, double distancia_minima) {
  if (raiz == NULL) return true;
  if (raiz->pai != NULL && !segmento_ignorado(raiz->pai, raiz, ignorar_pai, ignorar_filho)) {
    Segment existente = {raiz->pai->p, raiz->p};
    bool adjacente = segmentos_compartilham_no(novo_a, novo_b, raiz->pai, raiz);
    if (segmentos_intersectam(novo_segmento, existente)) {
      if (!adjacente || !intersecao_adjacente_valida(novo_segmento, novo_a, novo_b, existente, raiz->pai, raiz)) return false;
    }
    if (!adjacente && distancia_segmentos(novo_segmento, existente) <= distancia_minima) return false;
  }
  if (!validar_novo_segmento_contra_arvore(raiz->esq, novo_a, novo_b, novo_segmento, ignorar_pai, ignorar_filho, distancia_minima)) return false;
  return validar_novo_segmento_contra_arvore(raiz->dir, novo_a, novo_b, novo_segmento, ignorar_pai, ignorar_filho, distancia_minima);
}

static bool configuracao_geometrica_valida(ptrNo raiz, ptrNo pai, ptrNo filho, ptrNo bifurcacao, ptrNo terminal, double raioDominio, double distancia_minima) {
  Point A = pai->p;
  Point B = filho->p;
  Point X = bifurcacao->p;
  Point C = terminal->p;
  Segment ax = {A, X};
  Segment xb = {X, B};
  Segment xc = {X, C};

  if (!ponto_no_dominio(C, raioDominio) || !ponto_no_dominio(X, raioDominio)) return false;
  if (!pontoDentroTriangulo(A, B, C, X)) return false;

  if (distancia(A, X) <= distancia_minima ||
      distancia(X, B) <= distancia_minima ||
      distancia(X, C) <= distancia_minima) return false;

  if (!validar_novo_segmento_contra_arvore(raiz, pai, bifurcacao, ax, pai, filho, distancia_minima)) return false;
  if (!validar_novo_segmento_contra_arvore(raiz, bifurcacao, filho, xb, pai, filho, distancia_minima)) return false;
  return validar_novo_segmento_contra_arvore(raiz, bifurcacao, terminal, xc, pai, filho, distancia_minima);
}

static bool comprimentos_maiores_que_diametros(ptrNo bifurcacao, ptrNo filho, ptrNo terminal) {
  if (bifurcacao == NULL || bifurcacao->pai == NULL ||
      filho == NULL || terminal == NULL) {
    return false;
  }

  /* O raio de um segmento e armazenado no no distal do segmento. */
  double comprimento_entrada = distancia(bifurcacao->pai->p, bifurcacao->p);
  double comprimento_filho = distancia(bifurcacao->p, filho->p);
  double comprimento_terminal = distancia(bifurcacao->p, terminal->p);

  return comprimento_entrada > 2.0 * bifurcacao->raio + EPS &&
         comprimento_filho > 2.0 * filho->raio + EPS &&
         comprimento_terminal > 2.0 * terminal->raio + EPS;
}

static void aplicar_bifurcacao_temporaria(ptrNo pai, ptrNo filho, ptrNo bifurcacao, ptrNo terminal, char lado_original) {
  bifurcacao->pai = pai;
  bifurcacao->esq = filho;
  bifurcacao->dir = terminal;
  filho->pai = bifurcacao;
  terminal->pai = bifurcacao;
  if (lado_original == 'E') pai->esq = bifurcacao;
  else pai->dir = bifurcacao;
}

static void desfazer_bifurcacao_temporaria(ptrNo pai, ptrNo filho, char lado_original) {
  if (lado_original == 'E') pai->esq = filho;
  else pai->dir = filho;
  filho->pai = pai;
}

static ptrNo encontrar_no_por_segmento(ptrNo raiz, Point A, Point B) {
  if (raiz == NULL) return NULL;
  if (raiz->pai != NULL) {
    if (distancia(raiz->pai->p, A) < EPS && distancia(raiz->p, B) < EPS) return raiz;
  }
  ptrNo res = encontrar_no_por_segmento(raiz->esq, A, B);
  if (res != NULL) return res;
  return encontrar_no_por_segmento(raiz->dir, A, B);
}

static void atualizaComprimentosTemporarios(ptrNo no) {
  if (no == NULL) return;
  if (no->pai != NULL) no->comprimento = distancia(no->pai->p, no->p);
  else no->comprimento = 0.0;
  atualizaComprimentosTemporarios(no->esq);
  atualizaComprimentosTemporarios(no->dir);
}

static double calcular_soma_escala_raios(ptrNo no, double gamma) {
  if (no == NULL) return 0.0;
  double soma = 0.0;
  if (no->pai != NULL) {
    soma = no->comprimento * pow(no->fluxo, 2.0 - 4.0 / gamma);
  }
  return soma + calcular_soma_escala_raios(no->esq, gamma) + calcular_soma_escala_raios(no->dir, gamma);
}

static void aplicar_constante_escala_raios(ptrNo no, double C_escala, double mu) {
  if (no == NULL) return;
  if (no->pai != NULL) {
    no->raio *= C_escala;
    no->resistencia = calculaResistencia(mu, no->comprimento, no->raio);
    no->volume = calculaVolume(no->comprimento, no->raio);
  } else {
    no->raio = 0.0;
    no->resistencia = 0.0;
    no->volume = 0.0;
  }
  aplicar_constante_escala_raios(no->esq, C_escala, mu);
  aplicar_constante_escala_raios(no->dir, C_escala, mu);
}

static bool inserir_primeiro_terminal(ptrNo raiz, double raio, int *proximoID, double qterm, double gamma, double mu) {
  double distancia_minima_terminal = 0.02 * raio;
  Point primeiro_ponto;
  if (!gerar_ponto_terminal(raiz, raio, distancia_minima_terminal, true, &primeiro_ponto)) {
    return false;
  }
  ptrNo terminal = criar_no(*proximoID, primeiro_ponto);
  if (terminal == NULL) return false;
  if (!conectar_filho(raiz, terminal, 'E')) {
    free(terminal);
    return false;
  }
  (*proximoID)++;
  atualizaGeometriaFisica(raiz, qterm, gamma, mu);
  return true;
}

static bool inserir_por_bifurcacao(ptrNo pai_candidato, ptrNo filho_candidato, Point ponto_bifurcacao, Point novo_ponto, int *proximoID) {
  ptrNo bifurcacao = criar_no(*proximoID, ponto_bifurcacao);
  if (bifurcacao == NULL) return false;
  (*proximoID)++;
  ptrNo terminal = criar_no(*proximoID, novo_ponto);
  if (terminal == NULL) {
    free(bifurcacao);
    return false;
  }
  (*proximoID)++;
  if (!substituir_filho(pai_candidato, filho_candidato, bifurcacao)) {
    free(bifurcacao);
    free(terminal);
    return false;
  }
  conectar_filho(bifurcacao, filho_candidato, 'E');
  conectar_filho(bifurcacao, terminal, 'D');
  return true;
}

static bool inserir_terminal_por_segmento(ptrNo raiz, Point novo_ponto, double raio, int M, int *proximoID, double qterm, double gamma, double mu) {
  int total_segmentos = contar_segmentos(raiz);
  int total_candidatos = 0;
  if (total_segmentos <= 0) return false;

  ptrNo *pais = malloc((size_t)total_segmentos * sizeof(ptrNo));
  ptrNo *filhos = malloc((size_t)total_segmentos * sizeof(ptrNo));
  double *custos_geometricos = malloc((size_t)total_segmentos * sizeof(double));

  if (pais == NULL || filhos == NULL || custos_geometricos == NULL) {
    free(pais); free(filhos); free(custos_geometricos);
    return false;
  }

  preencher_candidatos_segmentos(raiz, novo_ponto, pais, filhos, custos_geometricos, &total_candidatos);
  ordenar_candidatos_por_custo(pais, filhos, custos_geometricos, total_candidatos);

  ptrNo melhor_pai = NULL;
  ptrNo melhor_filho = NULL;
  Point melhor_bifurcacao = {0.0, 0.0};
  bool encontrou_melhor = false;
  double melhor_custo = INFINITY;

  for (int i = 0; i < total_candidatos; i++) {
    Point X_candidato = otimizaBifurcacaoPorGrade(raiz, pais[i]->p, filhos[i]->p, novo_ponto, M, melhor_custo);

    No bifurcacao;
    No terminal;
    inicializar_no_temporario(&bifurcacao, -1, X_candidato);
    inicializar_no_temporario(&terminal, -2, novo_ponto);
    char lado_original = lado_do_filho(pais[i], filhos[i]);

    if (lado_original != '\0' && configuracao_geometrica_valida(raiz, pais[i], filhos[i], &bifurcacao, &terminal, raio, 0.01 * raio)) {
      aplicar_bifurcacao_temporaria(pais[i], filhos[i], &bifurcacao, &terminal, lado_original);
      atualizaGeometriaFisica(raiz, qterm, gamma, mu);

      double custo_teste = INFINITY;
      if (comprimentos_maiores_que_diametros(&bifurcacao, filhos[i], &terminal)) {
        custo_teste = funcaoCustoVolume(raiz);
      } else {
        g_conexoesRejeitadas++;
      }

      desfazer_bifurcacao_temporaria(pais[i], filhos[i], lado_original);

      if (isfinite(custo_teste) && custo_teste < melhor_custo) {
        melhor_custo = custo_teste;
        melhor_pai = pais[i];
        melhor_filho = filhos[i];
        melhor_bifurcacao = X_candidato;
        encontrou_melhor = true;
      }
    }
  }

  free(pais); free(filhos); free(custos_geometricos);

  if (!encontrou_melhor) return false;
  if (!inserir_por_bifurcacao(melhor_pai, melhor_filho, melhor_bifurcacao, novo_ponto, proximoID)) return false;

  atualizaGeometriaFisica(raiz, qterm, gamma, mu);
  return true;
}

static bool construir_arvore(ptrNo raiz, int nterm, double raio, double gamma, int M, int *proximoID, double qterm, double mu) {
  int terminais_inseridos = 0;
  double distancia_minima_terminal = calcular_distancia_minima_terminal(raio, nterm);

  if (!inserir_primeiro_terminal(raiz, raio, proximoID, qterm, gamma, mu)) return false;
  terminais_inseridos = 1;

  while (terminais_inseridos < nterm) {
    bool inseriu_ponto = false;
    for (int tentativa = 0; tentativa < 50000 && !inseriu_ponto; tentativa++) {
      Point novo_ponto;
      if (!gerar_ponto_terminal(raiz, raio, distancia_minima_terminal, false, &novo_ponto)) return false;
      if (inserir_terminal_por_segmento(raiz, novo_ponto, raio, M, proximoID, qterm, gamma, mu)) {
        terminais_inseridos++;
        inseriu_ponto = true;
      }
    }
    if (!inseriu_ponto) return false;
  }
  atualizaGeometriaFisica(raiz, qterm, gamma, mu);
  return true;
}

static void exportar_segmento(FILE *arquivo, ptrNo no) {
  if (no == NULL || no->pai == NULL) return;
  fprintf(arquivo, "%d,%d,%.10f,%.10f,%.10f,%.10f,%.10e,%.10e,%.10e,%.10e,%.10e\n",
          no->id, no->pai->id, no->pai->p.x, no->pai->p.y, no->p.x, no->p.y,
          no->raio, no->comprimento, no->fluxo, no->resistencia, no->volume);
}

static void exportar_segmentos_rec(FILE *arquivo, ptrNo raiz) {
  if (raiz == NULL) return;
  exportar_segmento(arquivo, raiz);
  exportar_segmentos_rec(arquivo, raiz->esq);
  exportar_segmentos_rec(arquivo, raiz->dir);
}

static bool abrir_arquivo_escrita(const char *caminho, FILE **arquivo) {
  *arquivo = fopen(caminho, "w");
  return *arquivo != NULL;
}

static bool exportar_segmentos_csv(const char *caminho, ptrNo raiz) {
  FILE *arquivo = NULL;
  if (!abrir_arquivo_escrita(caminho, &arquivo)) return false;
  fprintf(arquivo, "id,pai,x0,y0,x1,y1,raio,comprimento,fluxo,resistencia,volume\n");
  exportar_segmentos_rec(arquivo, raiz);
  fclose(arquivo);
  return true;
}

static void liberar_arvore(ptrNo raiz) {
  if (raiz == NULL) return;
  liberar_arvore(raiz->esq);
  liberar_arvore(raiz->dir);
  free(raiz);
}

static bool ler_inteiro_positivo(const char *texto, int *valor) {
  char *fim = NULL;
  long convertido = strtol(texto, &fim, 10);
  if (fim == texto || *fim != '\0' || convertido <= 0 || convertido > 1000000L) return false;
  *valor = (int)convertido;
  return true;
}

static bool ler_double_positivo(const char *texto, double *valor) {
  char *fim = NULL;
  double convertido = strtod(texto, &fim);
  if (fim == texto || *fim != '\0' || convertido <= 0.0) return false;
  *valor = convertido;
  return true;
}

static bool ler_semente(const char *texto, unsigned int *valor) {
  char *fim = NULL;
  if (texto[0] == '-') return false;
  errno = 0;
  unsigned long convertido = strtoul(texto, &fim, 10);
  if (fim == texto || *fim != '\0' || errno == ERANGE || convertido > UINT_MAX) return false;
  *valor = (unsigned int)convertido;
  return true;
}

static void imprimir_uso(const char *programa) {
  fprintf(stderr, "Uso: %s Nterm R gamma M [semente]\n", programa);
}

int main(int argc, char **argv) {
  int nterm, resolucaoGrade;
  int proximoID = 2;
  unsigned int semente = 28U;
  double raioDominio, gamma, qterm, volumeTotal, tempoExecucao;
  clock_t inicio;
  ptrNo raiz;

  if (argc != 5 && argc != 6) {
    imprimir_uso(argv[0]);
    return EXIT_FAILURE;
  }

  if (!ler_inteiro_positivo(argv[1], &nterm) ||
      !ler_double_positivo(argv[2], &raioDominio) ||
      !ler_double_positivo(argv[3], &gamma) ||
      !ler_inteiro_positivo(argv[4], &resolucaoGrade)) {
    imprimir_uso(argv[0]);
    return EXIT_FAILURE;
  }

  if (argc == 6 && !ler_semente(argv[5], &semente)) {
    imprimir_uso(argv[0]);
    return EXIT_FAILURE;
  }

  qterm = QPERF / (double)nterm;

  /* Inicialização do Contexto Global */
  g_qterm = qterm;
  g_gamma = gamma;
  g_mu = MU_DEFAULT;
  g_raioDominio = raioDominio;
  g_distancia_minima = 0.01 * raioDominio;
  g_conexoesTestadas = 0;
  g_conexoesRejeitadas = 0;

  srand(semente);
  inicio = clock();

  Point ponto_entrada = {0.0, raioDominio};
  raiz = criar_no(1, ponto_entrada);
  if (raiz == NULL) {
    fprintf(stderr, "Erro ao alocar o ponto de entrada da arvore.\n");
    return EXIT_FAILURE;
  }

  if (!construir_arvore(raiz, nterm, raioDominio, gamma, resolucaoGrade, &proximoID, qterm, MU_DEFAULT)) {
    liberar_arvore(raiz);
    return EXIT_FAILURE;
  }

  if (!exportar_segmentos_csv(OUTPUT_FILE, raiz)) {
    fprintf(stderr, "Erro ao exportar o arquivo %s.\n", OUTPUT_FILE);
    liberar_arvore(raiz);
    return EXIT_FAILURE;
  }

  tempoExecucao = (double)(clock() - inicio) / (double)CLOCKS_PER_SEC;
  volumeTotal = funcaoCustoVolume(raiz);

  printf("MiniCCO-1\n");
  printf("Nterm: %d\n", nterm);
  printf("R: %.6f\n", raioDominio);
  printf("gamma: %.6f\n", gamma);
  printf("M: %d\n", resolucaoGrade);
  printf("\n");
  printf("Parametros fisicos: Qperf=%.6e, pperf=%.6e, pterm=%.6e, mu=%.6e\n", QPERF, PPERF, PTERM, MU_DEFAULT);
  printf("Qterm: %.6e\n", qterm);
  printf("Ponto de entrada fixo: id %d em (%.6f, %.6f)\n", raiz->id, raiz->p.x, raiz->p.y);
  printf("Semente aleatoria: %u\n", semente);
  printf("Nos totais: %d\n", contar_nos(raiz));
  printf("Segmentos totais: %d\n", contar_segmentos(raiz));
  printf("Terminais: %d\n", contar_terminais(raiz));
  printf("Bifurcacoes: %d\n", contar_bifurcacoes(raiz));
  printf("Comprimento total: %.10e\n", comprimento_total(raiz));
  printf("Volume intravascular total: %.10e\n", volumeTotal);
  printf("Raio da raiz: %.10e\n", raiz->raio);
  printf("Raio medio: %.10e\n", raio_medio_segmentos(raiz));
  printf("Conexoes testadas: %lld\n", g_conexoesTestadas);
  printf("Conexoes rejeitadas: %lld\n", g_conexoesRejeitadas);
  printf("Tempo de execucao: %.3f s\n", tempoExecucao);
  printf("Arquivo exportado: %s\n", OUTPUT_FILE);

  liberar_arvore(raiz);
  return EXIT_SUCCESS;
}
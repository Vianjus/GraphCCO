# MiniCCO-0

Implementação em C++ de um núcleo geométrico e estrutural simplificado para crescimento arterial em domínio circular.

## Compilação

```bash
make
```

## Execução

```bash
./minicco Nterm R [semente] [arquivo_saida.csv]
```

Exemplo:

```bash
./minicco 100 10.0 42 segmentos.csv
```

## Testes sugeridos

```bash
make run-tests
```

## Visualização

Instale as dependências:

```bash
pip install pyvista numpy
```

Execute:

```bash
python3 visualizar.py segmentos.csv
```

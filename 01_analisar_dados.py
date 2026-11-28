# 01_analisar_dados.py

import csv
from io import StringIO
from pathlib import Path

import pandas as pd


def ler_ficheiro(caminho):
    separador = "\t" if caminho.suffix.lower() == ".tsv" else ","

    with caminho.open(encoding="utf-8-sig", newline="") as ficheiro:
        leitor = csv.reader(ficheiro, delimiter=separador, strict=True)
        colunas = next(leitor, [])
        if not colunas or len(colunas) != len(set(colunas)):
            raise ValueError(f"{caminho.name}: cabeçalho em falta ou com colunas repetidas.")

        linhas = []
        for linha in leitor:
            if not linha:
                continue
            if len(linha) != len(colunas):
                raise ValueError(
                    f"{caminho.name}, linha {leitor.line_num}: "
                    f"esperava {len(colunas)} campos, encontrei {len(linha)}."
                )
            linhas.append(linha)

    return pd.DataFrame(linhas, columns=colunas)


def descrever_colunas(dados, relatorio):
    for coluna in dados.columns:
        valores = dados[coluna]
        vazios = valores.eq("")
        so_espacos = valores.str.strip().eq("") & ~vazios
        preenchidos = valores[~(vazios | so_espacos)]
        frequencias = preenchidos.value_counts()
        numericos = pd.to_numeric(preenchidos, errors="coerce").notna().sum()

        print(f"\n{coluna}", file=relatorio)
        print(f"  Vazios: {vazios.sum()} | Só espaços: {so_espacos.sum()}", file=relatorio)
        print(f"  Preenchidos: {len(preenchidos)} | Distintos: {len(frequencias)}",
              file=relatorio)
        print(f"  Valores que podem ser lidos como números: {numericos}", file=relatorio)

        if frequencias.empty:
            print("  Sem valores preenchidos.", file=relatorio)
        else:
            if len(frequencias) <= 12:
                print("  Todos os valores e respetivas contagens:", file=relatorio)
                valores_a_mostrar = frequencias
            else:
                print("  Cinco valores mais frequentes:", file=relatorio)
                valores_a_mostrar = frequencias.head(5)

            for valor, contagem in valores_a_mostrar.items():
                print(f"    {valor!r}: {contagem}", file=relatorio)


raiz = Path(__file__).resolve().parent
ficheiros = sorted(
    ficheiro for ficheiro in (raiz / "data").rglob("*")
    if ficheiro.is_file() and ficheiro.suffix.lower() in {".csv", ".tsv"}
)

if not ficheiros:
    raise SystemExit("Não encontrei ficheiros CSV ou TSV em data/.")

relatorio = StringIO()
esquemas = {}

print("01 — Inventário dos dados originais", file=relatorio)
print(f"Ficheiros encontrados: {len(ficheiros)}", file=relatorio)
print("Linhas físicas em branco não contam como registos.", file=relatorio)

for ficheiro in ficheiros:
    dados = ler_ficheiro(ficheiro)
    pasta = ficheiro.parent.relative_to(raiz)
    colunas = tuple(dados.columns)
    esquemas.setdefault(pasta, {}).setdefault(colunas, []).append(ficheiro.name)

    print(f"\n{'=' * 70}", file=relatorio)
    print(f"Ficheiro: {ficheiro.relative_to(raiz)}", file=relatorio)
    print(f"Registos: {len(dados)} | Colunas: {len(colunas)}", file=relatorio)
    print(f"Colunas, pela ordem do ficheiro: {', '.join(colunas)}", file=relatorio)
    print(f"Linhas exatamente repetidas após a primeira ocorrência: {dados.duplicated().sum()}",
          file=relatorio)

    if not dados.empty:
        posicoes = sorted({0, len(dados) // 2, len(dados) - 1})
        amostra = dados.iloc[posicoes].copy()
        amostra.index = [f"Registo {posicao + 1}" for posicao in posicoes]
        print("\nExemplos do início, meio e fim do ficheiro:", file=relatorio)
        print(amostra.replace("", "(vazio)").T.to_string(), file=relatorio)

        print("\nPerfil de todas as colunas:", file=relatorio)
        descrever_colunas(dados, relatorio)

print(f"\n{'=' * 70}", file=relatorio)
print("Comparação das colunas entre ficheiros da mesma pasta:", file=relatorio)

for pasta, variantes in esquemas.items():
    print(f"\n{pasta}: {len(variantes)} estrutura(s) de colunas", file=relatorio)
    for colunas, nomes in variantes.items():
        print(f"  Ficheiros: {', '.join(nomes)}", file=relatorio)
        print(f"  Colunas: {', '.join(colunas)}", file=relatorio)

saida = raiz / "reports" / "01_analise_dados" / "relatorio.txt"
saida.parent.mkdir(parents=True, exist_ok=True)
saida.write_text(relatorio.getvalue(), encoding="utf-8")
print(f"Relatório criado: {saida}")
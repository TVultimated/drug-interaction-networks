# 05_comparar_alvos.py

from math import comb
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import FuncFormatter
from scipy.sparse import csr_matrix

RAIZ = Path(__file__).resolve().parent
DADOS = RAIZ / "data" / "processed"
SAIDA = RAIZ / "reports" / "05_comparacao_alvos"
PARES = ["DDInterID_A", "DDInterID_B"]
NIVEIS = ["Major", "Moderate", "Minor", "Unknown"]
N_PERMUTACOES = 1999
SEMENTE = 42


def sobreposicao(alvos, ids):
    i = pd.Categorical(alvos["DDInterID"], categories=ids).codes
    j, accessions = pd.factorize(alvos["ACCESSION"], sort=True)
    matriz = csr_matrix(
        (np.ones(len(alvos), dtype=np.int32), (i, j)), shape=(len(ids), len(accessions))
    )
    partilham = (matriz @ matriz.T).toarray() > 0
    np.fill_diagonal(partilham, False)
    return partilham


def permutar(perfis, totais, a, b, farmacos, n_faixas, semente):
    graus = farmacos["GrauDDInter"].to_numpy()
    cortes = np.unique(np.quantile(graus, np.arange(1, n_faixas) / n_faixas))
    faixas = np.searchsorted(cortes, graus, side="left") + 1
    grupos = list(
        farmacos.assign(Faixa=faixas).groupby(["Faixa", "NAlvosMOA"], sort=True).indices.values()
    )
    moveis = [grupo for grupo in grupos if len(grupo) > 1]
    if not moveis:
        raise ValueError("Nenhum estrato tem fármacos suficientes para permutar.")

    rng = np.random.default_rng(semente)
    ordem = np.arange(len(graus))
    contagens = np.empty(N_PERMUTACOES, dtype=np.int64)
    for i in range(N_PERMUTACOES):
        for grupo in moveis:
            ordem[grupo] = rng.permutation(grupo)
        contagens[i] = np.count_nonzero(perfis[ordem[a], ordem[b]])

    n_registados = len(a)
    n_sem_registo = comb(len(graus), 2) - n_registados
    n_obs = int(np.count_nonzero(perfis[a, b]))

    def diferenca_pp(n):
        return 100 * (n / n_registados - (totais - n) / n_sem_registo)

    nulos = diferenca_pp(contagens)
    observado = diferenca_pp(n_obs)
    p_menor = (1 + np.count_nonzero(contagens <= n_obs)) / (len(contagens) + 1)
    p_maior = (1 + np.count_nonzero(contagens >= n_obs)) / (len(contagens) + 1)
    resumo = {
        "FaixasPedidas": n_faixas,
        "FaixasObservadas": int(len(np.unique(faixas))),
        "CortesGrau": "|".join(f"{c:g}" for c in cortes),
        "Estratos": len(grupos),
        "EstratosPermutaveis": len(moveis),
        "FarmacosEmEstratosPermutaveis": sum(map(len, moveis)),
        "Permutacoes": len(contagens),
        "Semente": semente,
        "DiferencaObservadaPP": observado,
        "DiferencaNulaMediaPP": nulos.mean(),
        "NuloP025PP": np.quantile(nulos, 0.025),
        "NuloP975PP": np.quantile(nulos, 0.975),
        "DiferencaObservadaMenosNuloMedioPP": observado - nulos.mean(),
        "PBilateral": min(1.0, 2 * min(p_menor, p_maior)),
    }
    return resumo, nulos, faixas


def main():
    pares = pd.read_csv(DADOS / "interacoes_com_alvos.csv", dtype=str, keep_default_na=False)
    alvos = pd.read_csv(DADOS / "alvos_moa_por_farmaco.csv", dtype=str, keep_default_na=False)
    alvos = alvos[["DDInterID", "ACCESSION"]].drop_duplicates()
    if alvos.empty or alvos.eq("").any().any():
        raise ValueError("Existem entradas vazias na tabela de alvos MOA.")
    if alvos["ACCESSION"].str.contains("|", regex=False).any():
        raise ValueError("Os identificadores de alvos MOA têm de estar separados.")

    ids = pd.Index(sorted(alvos["DDInterID"].unique()))
    indice = pd.Series(np.arange(len(ids)), index=ids)
    a, b = (pares[coluna].map(indice) for coluna in PARES)
    elegiveis = a.notna() & b.notna()
    if not np.array_equal(elegiveis.to_numpy(), pares["CoberturaMOA"].eq("Ambos").to_numpy()):
        raise ValueError("As duas tabelas do 03 não têm a mesma cobertura MOA.")

    a, b = a[elegiveis].to_numpy(dtype=int), b[elegiveis].to_numpy(dtype=int)
    n_pares = comb(len(ids), 2)
    if len(a) == 0 or len(a) >= n_pares:
        raise ValueError("A comparação exige pares registados e pares sem registo.")
    chaves = np.sort(np.column_stack([a, b]), axis=1)
    if (a == b).any() or pd.DataFrame(chaves).duplicated().any():
        raise ValueError("Há pares elegíveis repetidos ou com dois fármacos iguais.")

    perfis = sobreposicao(alvos, ids)
    partilha = perfis[a, b]
    contagem_03 = pd.to_numeric(pares.loc[elegiveis, "NAlvosComuns"], errors="raise")
    if contagem_03.isna().any() or not np.array_equal(partilha, contagem_03.gt(0)):
        raise ValueError("A partilha calculada não coincide com a contagem do 03.")
    todos_comuns = int(np.triu(perfis, k=1).sum())
    registados_comuns = int(partilha.sum())
    observado = pd.DataFrame([
        ("Com registo na extração", len(a), registados_comuns),
        ("Sem registo na extração", n_pares - len(a), todos_comuns - registados_comuns),
    ], columns=["Grupo", "Pares", "ComPartilha"])
    observado["SemPartilha"] = observado["Pares"] - observado["ComPartilha"]
    observado["Proporcao"] = observado["ComPartilha"] / observado["Pares"]

    por_gravidade = pares.loc[elegiveis, ["Level"]].assign(ComPartilha=partilha).groupby("Level")
    por_gravidade = por_gravidade["ComPartilha"].agg(Pares="size", ComPartilha="sum").reindex(NIVEIS, fill_value=0)
    por_gravidade["Proporcao"] = por_gravidade["ComPartilha"].div(por_gravidade["Pares"].where(por_gravidade["Pares"].gt(0)))

    graus = pd.concat([pares[coluna] for coluna in PARES]).value_counts()
    farmacos = pd.DataFrame({
        "DDInterID": ids,
        "GrauDDInter": graus.reindex(ids, fill_value=0).to_numpy(),
        "NAlvosMOA": alvos.groupby("DDInterID")["ACCESSION"].size().reindex(ids).to_numpy(),
    })
    resumos = []
    nulos = {}
    for n_faixas in (4, 8):
        resumo, nulos[n_faixas], faixas = permutar(
            perfis, todos_comuns, a, b, farmacos, n_faixas, SEMENTE + n_faixas
        )
        resumos.append(resumo)
        farmacos[f"FaixaGrau{n_faixas}"] = faixas

    SAIDA.mkdir(parents=True, exist_ok=True)
    observado.to_csv(SAIDA / "partilha_observada.csv", index=False)
    por_gravidade.to_csv(SAIDA / "partilha_por_gravidade.csv")
    farmacos.to_csv(SAIDA / "estratos_farmacos.csv", index=False)
    pd.DataFrame(resumos).to_csv(SAIDA / "teste_permutacao.csv", index=False)
    pd.DataFrame({f"Faixas{k}": v for k, v in nulos.items()}).rename_axis("Permutacao").to_csv(
        SAIDA / "distribuicoes_nulas.csv"
    )

    fig, ax = plt.subplots(figsize=(7.3, 4.1))
    ax.hist(nulos[4], bins=24, color="#176B87", edgecolor="white")
    ax.axvline(resumos[0]["DiferencaObservadaPP"], color="#953600", lw=2, label="Diferença observada")
    ax.legend(frameon=False)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}".replace(".", ",")))
    ax.set(xlabel="Diferença na partilha de alvos (pontos percentuais)", ylabel="Número de permutações")
    ax.set_title("Teste de permutação da partilha de alvos")
    fig.tight_layout()
    fig.savefig(SAIDA / "permutacao_partilha.png", dpi=220, bbox_inches="tight")

    print(observado.to_string(index=False))
    print(pd.DataFrame(resumos).to_string(index=False))


if __name__ == "__main__":
    main()

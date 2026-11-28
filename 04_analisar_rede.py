from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib.colors import to_hex, to_rgb
from matplotlib.lines import Line2D
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import LinearOperator, eigsh

RAIZ = Path(__file__).resolve().parent
DADOS = RAIZ / "data" / "processed"
SAIDA = RAIZ / "reports" / "04_analise_rede"
PARES = ["DDInterID_A", "DDInterID_B"]
NIVEIS = ["Major", "Moderate", "Minor", "Unknown"]
SEMENTE = 42


def adjacencia(pares, indices):
    a, b = (pares[coluna].map(indices).to_numpy() for coluna in PARES)
    n = len(indices)
    return csr_matrix(
        (np.ones(2 * len(pares), dtype=np.int32), (np.r_[a, b], np.r_[b, a])),
        shape=(n, n),
    )


def metricas(A, nome):
    n = A.shape[0]
    graus = np.asarray(A.sum(axis=1)).ravel()
    m = int(graus.sum() // 2)
    n_componentes, rotulos = connected_components(A, directed=False)
    tamanhos = np.bincount(rotulos)
    triangulos_duplos = np.asarray(A.multiply(A @ A).sum(axis=1)).ravel()
    triplos = graus.astype(np.int64) * (graus - 1)
    clustering = np.divide(
        triangulos_duplos, triplos, out=np.zeros(n), where=triplos > 0
    )
    dados = {
        "Rede": nome,
        "Farmacos": n,
        "Ligacoes": m,
        "Isolados": int(np.sum(graus == 0)),
        "Componentes": int(n_componentes),
        "MaiorComponente": int(tamanhos.max()),
        "ProporcaoMaiorComponente": tamanhos.max() / n,
        "Densidade": 2 * m / (n * (n - 1)) if n > 1 else 0.0,
        "GrauMedio": graus.mean(),
        "GrauMediano": np.median(graus),
        "GrauMaximo": graus.max(),
        "ClusteringMedio": clustering.mean(),
        "Transitividade": triangulos_duplos.sum() / triplos.sum() if triplos.sum() else 0.0,
    }
    return dados, graus, rotulos, tamanhos, clustering


def comunidades_espectrais(A, graus, rotulos):
    """Bisseções da matriz de modularidade com ganho estritamente positivo."""
    dobro_m = int(graus.sum())
    rng = np.random.default_rng(SEMENTE)
    pendentes = [
        np.flatnonzero((rotulos == r) & (graus > 0)) for r in np.unique(rotulos)
    ]
    finais = []
    while pendentes:
        inds = pendentes.pop()
        if not len(inds):
            continue
        if len(inds) == 1:
            finais.append(inds)
            continue
        sub = A[inds][:, inds].astype(float)
        k = graus[inds].astype(float)
        somas = np.asarray(sub.sum(axis=1)).ravel() - k * k.sum() / dobro_m

        def produto(x):
            return sub @ x - k * (k @ x) / dobro_m - somas * x

        operador = LinearOperator(sub.shape, matvec=produto, dtype=float)
        vals, vecs = eigsh(operador, k=1, which="LA", v0=rng.standard_normal(len(inds)))
        sinais = np.where(vecs[:, 0] >= 0, 1.0, -1.0)
        ganho = float(sinais @ produto(sinais) / (2 * dobro_m))
        positivos = sinais > 0
        if vals[0] > 1e-9 and ganho > 1e-9 and positivos.any() and not positivos.all():
            pendentes.extend([inds[positivos], inds[~positivos]])
        else:
            finais.append(inds)

    grupos = sorted(finais, key=lambda inds: (-len(inds), int(inds.min())))
    modularidade = sum(
        A[inds][:, inds].sum() / dobro_m - (graus[inds].sum() / dobro_m) ** 2
        for inds in grupos
    ) if dobro_m else 0.0
    return grupos, float(modularidade)


def guardar_figura(figura, nome):
    figura.tight_layout()
    figura.savefig(SAIDA / f"{nome}.png", dpi=220, bbox_inches="tight")
    plt.close(figura)


def desenhar_rede(rede, farmacos):
    comunidades = farmacos["Comunidade"].fillna(0).to_numpy(dtype=int)
    grupos = np.unique(comunidades)
    paleta = plt.get_cmap("tab10")
    cores = {g: to_hex(paleta((g - 1) % 10)) if g else "#888888" for g in grupos}
    # Só as ligações influenciam a disposição; as comunidades dão a cor.
    layout = nx.spring_layout(rede, seed=SEMENTE, weight=None, method="energy")
    fig, ax = plt.subplots(figsize=(9, 8))
    nx.draw_networkx_edges(
        rede, layout,
        edge_color="#303030", width=0.45, alpha=0.15, ax=ax,
    )
    for grupo in grupos:
        nos = np.flatnonzero(comunidades == grupo).tolist()
        rotulo = f"Comunidade {grupo} ({len(nos)})" if grupo else f"Sem comunidade ({len(nos)})"
        nx.draw_networkx_nodes(
            rede, layout, nodelist=nos, node_size=6 if len(nos) > 10 else 20,
            node_color=cores[grupo], linewidths=0, label=rotulo, ax=ax,
        )
    ax.set_aspect("equal")
    ax.set_axis_off()
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, -0.07), ncol=3, frameon=False)
    guardar_figura(fig, "rede_completa")
    return cores


def selecionar_subgrafo(rede, farmacos, tamanho=40):
    principal = farmacos[farmacos["Componente"] == farmacos["Componente"].mode().iat[0]]
    principal = principal.dropna(subset=["Comunidade"])
    if principal.empty:
        return []

    quantidades = principal.groupby("Comunidade").size()
    tamanho = min(tamanho, len(principal))
    quotas = tamanho * quantidades / len(principal)
    vagas = quotas.astype(int)
    # Distribui as vagas restantes pelas maiores partes fracionárias.
    for grupo in (quotas - vagas).nlargest(tamanho - vagas.sum()).index:
        vagas.loc[grupo] += 1

    bandas = []
    for comunidade, grupo in principal.groupby("Comunidade"):
        n = vagas.loc[comunidade]
        if not n:
            continue
        ids = grupo.sort_values(["GrauTotal", "DDInterID"]).index.to_numpy()
        for i, banda in enumerate(np.array_split(ids, n)):
            distancia_mediana = abs((i + 0.5) / n - 0.5)
            bandas.append((distancia_mediana, comunidade, banda))

    escolhidos = set()
    for _, _, banda in sorted(bandas, key=lambda b: (b[0], b[1])):
        meio = (len(banda) - 1) / 2
        # Em cada faixa de grau, prefere um nó ligado aos já escolhidos.
        _, no = min(enumerate(banda), key=lambda p: (
            escolhidos.isdisjoint(rede[p[1]]), abs(p[0] - meio), p[0]
        ))
        escolhidos.add(no)
    return sorted(escolhidos)


def desenhar_subgrafo(rede, farmacos, pares, indices, cores):
    escolhidos = selecionar_subgrafo(rede, farmacos)
    if not escolhidos:
        return

    subgrafo = rede.subgraph(escolhidos).copy()
    amostra = farmacos.loc[escolhidos, ["DDInterID", "Drug", "Comunidade", "GrauTotal"]].copy()
    ligacoes = pares[pares[PARES].isin(set(amostra["DDInterID"])).all(axis=1)]
    nx.set_edge_attributes(
        subgrafo, {(indices[a], indices[b]): nivel
                   for a, b, nivel in ligacoes[[*PARES, "Level"]].itertuples(index=False, name=None)},
        "Level",
    )
    amostra["GrauSubgrafo"] = amostra.index.map(dict(subgrafo.degree()))
    amostra = amostra.sort_values(["Comunidade", "GrauSubgrafo", "DDInterID"],
                                 ascending=[True, False, True])
    amostra["NumeroNaFigura"] = range(1, len(amostra) + 1)
    posicoes = nx.spring_layout(
        subgrafo, seed=SEMENTE, iterations=100, weight=None, method="force"
    )
    cores_gravidade = {
        "Major": "#A00036",
        "Moderate": "#735008",
        "Minor": "#004C6D",
        "Unknown": "#555555",
    }
    fig, (ax, ax_legenda) = plt.subplots(
        1, 2, figsize=(12.5, 7.5), gridspec_kw={"width_ratios": [1.35, 1]},
    )
    legenda_gravidade = []
    for nivel in NIVEIS:
        arestas = [(a, b) for a, b, grau in subgrafo.edges(data="Level") if grau == nivel]
        if arestas:
            nx.draw_networkx_edges(
                subgrafo, posicoes, edgelist=arestas, edge_color=cores_gravidade[nivel],
                width=1.25 if nivel == "Major" else 0.85, alpha=0.64, ax=ax,
            )
            legenda_gravidade.append(Line2D(
                [], [], color=cores_gravidade[nivel], lw=2, alpha=0.64, label=nivel
            ))

    nx.draw_networkx_nodes(
        subgrafo, posicoes, nodelist=escolhidos,
        node_color=[cores[farmacos.loc[no, "Comunidade"]] for no in escolhidos],
        node_size=130, edgecolors="white", linewidths=0.7, ax=ax,
    )

    legenda_farmacos = []
    for no, farmaco in amostra.iterrows():
        cor = cores[farmaco["Comunidade"]]
        numero = farmaco["NumeroNaFigura"]
        luminosidade = np.dot(to_rgb(cor), [0.2126, 0.7152, 0.0722])
        x, y = posicoes[no]
        ax.text(x, y, str(numero), ha="center", va="center", fontsize=7,
                fontweight="bold", color="black" if luminosidade > 0.49 else "white",
                zorder=3)
        legenda_farmacos.append(Line2D(
            [], [], color=cor, marker="o", linestyle="None", markersize=5,
            label=f"{numero:02d}  {farmaco['Drug']}",
        ))

    if legenda_gravidade:
        ax.legend(handles=legenda_gravidade, title="Gravidade registada",
                  loc="lower center", bbox_to_anchor=(0.5, -0.045), ncol=len(legenda_gravidade),
                  frameon=False, fontsize=9)
    ax_legenda.legend(handles=legenda_farmacos, title="Fármacos",
                      loc="center", ncol=2, frameon=False, fontsize=8.5)
    ax_legenda.set_axis_off()
    ax.set_aspect("equal")
    ax.margins(x=0.11, y=0.11)
    ax.set_axis_off()
    guardar_figura(fig, "subgrafo_rede")
    amostra.to_csv(SAIDA / "subgrafo_farmacos.csv", index=False)
    ligacoes.to_csv(SAIDA / "subgrafo_interacoes.csv", index=False)


def main():
    farmacos = pd.read_csv(DADOS / "farmacos_ddinter.csv", dtype=str, keep_default_na=False)
    pares = pd.read_csv(DADOS / "interacoes_ddinter.csv", dtype=str, keep_default_na=False)
    if farmacos.empty or farmacos["DDInterID"].duplicated().any() or farmacos["DDInterID"].eq("").any():
        raise ValueError("Tabela de fármacos vazia ou com identificadores inválidos.")
    farmacos = farmacos.sort_values("DDInterID").reset_index(drop=True)
    indices = pd.Series(farmacos.index, index=farmacos["DDInterID"])
    if not pares[PARES].isin(indices.index).all().all():
        raise ValueError("Existem ligações com um fármaco ausente da tabela.")
    chaves = np.sort(pares[PARES].to_numpy(dtype=str), axis=1)
    if (chaves[:, 0] == chaves[:, 1]).any() or pd.DataFrame(chaves).duplicated().any():
        raise ValueError("Existem ligações consigo próprio ou pares repetidos.")
    if not pares["Level"].isin(NIVEIS).all():
        raise ValueError("Foi encontrado um nível de gravidade inesperado.")

    total = adjacencia(pares, indices)
    grave = adjacencia(pares.loc[pares["Level"].eq("Major")], indices)
    geral, graus, rotulos, tamanhos, clustering = metricas(total, "Completa")
    major, graus_major, _, _, _ = metricas(grave, "Major")
    grupos, modularidade = comunidades_espectrais(total, graus, rotulos)
    geral["Comunidades"] = len(grupos)
    geral["Modularidade"] = modularidade

    farmacos["GrauTotal"] = graus
    farmacos["ClusteringLocal"] = clustering
    farmacos["Componente"] = rotulos + 1
    farmacos["TamanhoComponente"] = tamanhos[rotulos]
    farmacos["Comunidade"] = pd.Series(pd.NA, index=farmacos.index, dtype="Int64")
    for numero, inds in enumerate(grupos, start=1):
        farmacos.loc[inds, "Comunidade"] = numero
    farmacos["GrauMajor"] = graus_major
    for nivel in NIVEIS[1:]:
        p = pares.loc[pares["Level"].eq(nivel), PARES]
        counts = pd.concat([p[coluna] for coluna in PARES]).value_counts()
        farmacos[f"Grau{nivel}"] = farmacos["DDInterID"].map(counts).fillna(0).astype(int)
    conhecidos = farmacos["GrauTotal"] - farmacos["GrauUnknown"]
    farmacos["GrauComGravidadeConhecida"] = conhecidos
    farmacos["ProporcaoMajorEntreConhecidas"] = farmacos["GrauMajor"].div(conhecidos.where(conhecidos.gt(0)))
    if not farmacos[[f"Grau{n}" for n in NIVEIS]].sum(axis=1).eq(farmacos["GrauTotal"]).all():
        raise RuntimeError("Os graus por gravidade não reproduzem o grau total.")

    top_total = farmacos.sort_values(["GrauTotal", "Drug", "DDInterID"], ascending=[False, True, True])
    top_major = farmacos.sort_values(["GrauMajor", "Drug", "DDInterID"], ascending=[False, True, True])
    comunidades = (
        farmacos.dropna(subset=["Comunidade"]).groupby("Comunidade")
        .agg(Farmacos=("DDInterID", "size"), GrauMedio=("GrauTotal", "mean"))
        .reset_index()
    )
    gravidade = pares["Level"].value_counts().reindex(NIVEIS, fill_value=0).rename("Pares").rename_axis("Level").reset_index()
    gravidade["Proporcao"] = gravidade["Pares"] / len(pares) if len(pares) else 0.0

    SAIDA.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([geral, major]).to_csv(SAIDA / "metricas_redes.csv", index=False)
    farmacos.to_csv(SAIDA / "metricas_farmacos.csv", index=False)
    top_total.head(20).to_csv(SAIDA / "top_grau_total.csv", index=False)
    top_major.head(20).to_csv(SAIDA / "top_grau_major.csv", index=False)
    comunidades.to_csv(SAIDA / "comunidades.csv", index=False)
    pd.DataFrame({"Componente": np.arange(1, len(tamanhos) + 1), "Farmacos": tamanhos}).to_csv(
        SAIDA / "componentes.csv", index=False
    )
    gravidade.to_csv(SAIDA / "distribuicao_gravidade.csv", index=False)

    fig, ax = plt.subplots(figsize=(7.3, 4.1))
    ax.hist(graus, bins=30, color="#176B87", edgecolor="white")
    ax.set(xlabel="Número de interações registadas por fármaco", ylabel="Número de fármacos")
    guardar_figura(fig, "distribuicao_grau")

    fig, ax = plt.subplots(figsize=(7.3, 4.1))
    top = top_major.head(12).iloc[::-1]
    ax.barh(top["Drug"], top["GrauMajor"], color="#176B87")
    ax.set(xlabel="Número de interações Major registadas", ylabel="Fármaco")
    guardar_figura(fig, "top_interacoes_major")

    rede = nx.from_scipy_sparse_array(total)
    cores = desenhar_rede(rede, farmacos)
    desenhar_subgrafo(rede, farmacos, pares, indices, cores)

    print(pd.DataFrame([geral, major]).to_string(index=False))
    print(top_major[["Drug", "GrauMajor", "GrauTotal"]].head(5).to_string(index=False))


if __name__ == "__main__":
    main()

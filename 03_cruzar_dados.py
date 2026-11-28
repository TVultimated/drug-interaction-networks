# 03_cruzar_dados.py

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

def chave_nome(nomes):
    return nomes.str.casefold().str.split().str.join(" ")

raiz = Path(__file__).resolve().parent
data = raiz / "data" / "processed"

farmacos = pd.read_csv(data / "farmacos_ddinter.csv", dtype=str, keep_default_na=False)
interacoes = pd.read_csv(data / "interacoes_ddinter.csv", dtype=str, keep_default_na=False)
alvos = pd.read_csv(data / "alvos_humanos_drugcentral.csv", dtype=str, keep_default_na=False)

farmacos["NomeNormalizado"] = chave_nome(farmacos["Drug"])
nomes = alvos[["STRUCT_ID", "DRUG_NAME"]].drop_duplicates().copy()
nomes["NomeNormalizado"] = chave_nome(nomes["DRUG_NAME"])

candidatos = farmacos[["DDInterID", "NomeNormalizado"]].merge(
    nomes, on="NomeNormalizado"
)
candidatos = candidatos.drop_duplicates(["DDInterID", "STRUCT_ID"])
ambiguos = (
    candidatos["DDInterID"].duplicated(keep=False)
    | candidatos["STRUCT_ID"].duplicated(keep=False)
)
validos = candidatos.loc[~ambiguos, ["DDInterID", "STRUCT_ID", "DRUG_NAME"]]

correspondencias = farmacos.merge(validos, on="DDInterID", how="left", validate="one_to_one")
ids_candidatos = candidatos.groupby("DDInterID")["STRUCT_ID"].agg(
    lambda ids: "|".join(sorted(ids))
)
correspondencias["Candidatos"] = correspondencias["DDInterID"].map(ids_candidatos).fillna("")
correspondencias["Estado"] = "Sem correspondência"
correspondencias.loc[
    correspondencias["DDInterID"].isin(candidatos.loc[ambiguos, "DDInterID"]), "Estado"
] = "Ambígua"
correspondencias.loc[correspondencias["STRUCT_ID"].notna(), "Estado"] = "Correspondência"

alvos_moa = alvos.loc[alvos["MOA"].eq("1"), ["STRUCT_ID", "ACCESSION"]].drop_duplicates()
alvos_moa = validos[["DDInterID", "STRUCT_ID"]].merge(alvos_moa, on="STRUCT_ID")
alvos_por_farmaco = alvos_moa.groupby("DDInterID")["ACCESSION"].agg(set).to_dict()
n_alvos = {id_: len(accessions) for id_, accessions in alvos_por_farmaco.items()}
correspondencias["AlvosMOA"] = correspondencias["DDInterID"].map(n_alvos).fillna(0).astype(int)

vazio = frozenset()
resultados = []
for id_a, id_b in zip(interacoes["DDInterID_A"], interacoes["DDInterID_B"]):
    alvos_a = alvos_por_farmaco.get(id_a, vazio)
    alvos_b = alvos_por_farmaco.get(id_b, vazio)
    if alvos_a and alvos_b:
        comuns = alvos_a & alvos_b
        resultados.append(("Ambos", len(comuns), "|".join(sorted(comuns))))
    elif alvos_a or alvos_b:
        resultados.append(("Um", None, ""))
    else:
        resultados.append(("Nenhum", None, ""))

partilha = pd.DataFrame(
    resultados, columns=["CoberturaMOA", "NAlvosComuns", "AccessionsEmComum"]
)
partilha["NAlvosComuns"] = partilha["NAlvosComuns"].astype("Int64")
interacoes = pd.concat([interacoes, partilha], axis=1)

niveis = ["Major", "Moderate", "Minor", "Unknown"]
por_gravidade = pd.crosstab(interacoes["Level"], interacoes["CoberturaMOA"]).reindex(
    index=niveis, columns=["Nenhum", "Um", "Ambos"], fill_value=0
)
com_partilha = interacoes["NAlvosComuns"].gt(0).fillna(False)
por_gravidade["Com partilha"] = (
    com_partilha.groupby(interacoes["Level"]).sum().reindex(niveis, fill_value=0).astype(int)
)
por_gravidade.loc["Total"] = por_gravidade.sum()

correspondencias.to_csv(data / "correspondencias_farmacos.csv", index=False)
alvos_moa.to_csv(data / "alvos_moa_por_farmaco.csv", index=False)
interacoes.to_csv(data / "interacoes_com_alvos.csv", index=False)

estados = correspondencias["Estado"].value_counts()
n_comparaveis = int(por_gravidade.loc["Total", "Ambos"])
n_partilha = int(com_partilha.sum())
percentagem = f"{n_partilha / n_comparaveis:.1%}" if n_comparaveis else "—"

resumo = [
    "03 — Cruzamento dos dados",
    "",
    f"Fármacos DDInter: {len(farmacos)}",
    f"Com correspondência no DrugCentral (registos humanos): {estados.get('Correspondência', 0)}",
    f"Sem correspondência: {estados.get('Sem correspondência', 0)}",
    f"Correspondências ambíguas: {estados.get('Ambígua', 0)}",
    f"Com alvos MOA: {len(alvos_por_farmaco)}",
    "",
    f"Pares DDInter: {len(interacoes)}",
    f"Com alvos MOA nos dois fármacos: {n_comparaveis}",
    f"Com alvos em comum: {n_partilha} ({percentagem} dos pares comparáveis)",
    "",
    "Cobertura de alvos MOA por gravidade",
    por_gravidade.to_string(),
]

relatorio = raiz / "reports" / "03_cruzamento_dados" / "relatorio.txt"
relatorio.parent.mkdir(parents=True, exist_ok=True)
relatorio.write_text("\n".join(resumo) + "\n", encoding="utf-8")
print(f"Relatório: {relatorio.relative_to(raiz)}")

cobertura = por_gravidade.loc[niveis, ["Nenhum", "Um", "Ambos"]]
percentagens = cobertura.div(cobertura.sum(axis=1), axis=0).mul(100).dropna()

ax = percentagens.plot.barh(
    stacked=True,
    color=["#DDDDDD", "#A5B0BC", "#176B87"],
    figsize=(8, 3.8),
)

ax.invert_yaxis()
ax.set_xlim(0, 100)
ax.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
ax.set_xlabel("Percentagem de pares em cada nível")
ax.set_ylabel("Gravidade registada no DDInter")

ax.bar_label(
    ax.containers[-1],
    labels=[f"{valor:.1f}%".replace(".", ",") if valor > 0 else ""
            for valor in percentagens["Ambos"]],
    label_type="center",
    color="white",
)

ax.legend(
    title="Fármacos com alvos MOA registados no par",
    loc="upper center",
    bbox_to_anchor=(0.5, -0.2),
    ncol=3,
    frameon=False,
)

grafico = relatorio.with_name("cobertura_moa_por_gravidade.png")
ax.figure.savefig(grafico, bbox_inches="tight")
plt.close(ax.figure)
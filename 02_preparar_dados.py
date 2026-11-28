# 02_preparar_dados.py

from pathlib import Path
import pandas as pd


def ler_dados(ficheiro, colunas, separador=","):
    dados = pd.read_csv(
        ficheiro,
        sep=separador,
        usecols=colunas,
        dtype=str,
        keep_default_na=False,
        encoding="utf-8-sig",
    )
    for coluna in colunas:
        dados[coluna] = dados[coluna].str.strip()
    return dados[colunas]


raiz = Path(__file__).resolve().parent
data = raiz / "data"
saida = data / "processed"

ficheiros = [
    data / "ddinter" / f"ddinter_downloads_code_{codigo}.csv"
    for codigo in "ABDHLPRV"
]
em_falta = [ficheiro.name for ficheiro in ficheiros if not ficheiro.is_file()]
if em_falta:
    raise FileNotFoundError(f"CSV em falta: {', '.join(em_falta)}")

colunas_ddinter = ["DDInterID_A", "Drug_A", "DDInterID_B", "Drug_B", "Level"]
tabelas = [ler_dados(ficheiro, colunas_ddinter) for ficheiro in ficheiros]
ddinter = pd.concat(tabelas, ignore_index=True)

niveis = ["Major", "Moderate", "Minor", "Unknown"]

if ddinter.eq("").any().any():
    raise ValueError("Campos obrigatórios vazios no DDInter.")
if ddinter["DDInterID_A"].eq(ddinter["DDInterID_B"]).any():
    raise ValueError("Autointeração no DDInter.")
if not ddinter["Level"].isin(niveis).all():
    raise ValueError("Nível de gravidade inválido no DDInter.")

lado_a = ddinter[["DDInterID_A", "Drug_A"]].rename(
    columns={"DDInterID_A": "DDInterID", "Drug_A": "Drug"}
)
lado_b = ddinter[["DDInterID_B", "Drug_B"]].rename(
    columns={"DDInterID_B": "DDInterID", "Drug_B": "Drug"}
)
farmacos = pd.concat([lado_a, lado_b], ignore_index=True).drop_duplicates()

if farmacos["DDInterID"].duplicated().any():
    raise ValueError("Há IDs do DDInter com mais de um nome.")

pares = [
    sorted((id_a, id_b))
    for id_a, id_b in zip(ddinter["DDInterID_A"], ddinter["DDInterID_B"])
]
colunas_par = ["DDInterID_A", "DDInterID_B"]
interacoes = pd.DataFrame(pares, columns=colunas_par)
interacoes["Level"] = ddinter["Level"]
interacoes = interacoes.drop_duplicates()

if interacoes.duplicated(colunas_par).any():
    raise ValueError("Há pares do DDInter com níveis de gravidade diferentes.")

ficheiro_drugcentral = data / "drug_central" / "drug.target.interaction.tsv"
colunas_drugcentral = [
    "STRUCT_ID", "DRUG_NAME", "TARGET_NAME", "ACCESSION", "ORGANISM", "MOA"
]
drugcentral = ler_dados(ficheiro_drugcentral, colunas_drugcentral, separador="\t")

moa_inesperados = sorted(set(drugcentral["MOA"]) - {"", "1"})
if moa_inesperados:
    raise ValueError(f"Valores inesperados em MOA: {moa_inesperados}")

alvos = drugcentral.loc[drugcentral["ORGANISM"].eq("Homo sapiens")].copy()
if alvos.empty:
    raise ValueError("Sem registos de Homo sapiens no DrugCentral.")

campos_obrigatorios = ["STRUCT_ID", "DRUG_NAME", "ACCESSION"]
if alvos[campos_obrigatorios].eq("").any().any():
    raise ValueError("Há registos humanos sem STRUCT_ID, DRUG_NAME ou ACCESSION.")

n_humanos = len(alvos)
com_moa = alvos["MOA"].eq("1")
com_varios_ids = alvos["ACCESSION"].str.contains("|", regex=False)

alvos["ACCESSION_ORIGINAL"] = alvos["ACCESSION"]
alvos["ACCESSION"] = alvos["ACCESSION"].str.split("|")
alvos = alvos.explode("ACCESSION", ignore_index=True)
alvos["ACCESSION"] = alvos["ACCESSION"].str.strip()

if alvos["ACCESSION"].eq("").any():
    raise ValueError("Identificador vazio na lista de ACCESSION.")

n_apos_separacao = len(alvos)
alvos = alvos.drop_duplicates()

saida.mkdir(parents=True, exist_ok=True)
farmacos.to_csv(saida / "farmacos_ddinter.csv", index=False)
interacoes.to_csv(saida / "interacoes_ddinter.csv", index=False)
alvos.to_csv(saida / "alvos_humanos_drugcentral.csv", index=False)

gravidade = interacoes["Level"].value_counts().reindex(niveis, fill_value=0)

resumo = ["02 — Preparação dos dados", "", "DDInter"]
for ficheiro, tabela in zip(ficheiros, tabelas):
    resumo.append(f"  {ficheiro.name}: {len(tabela)} linhas")

resumo.extend([
    f"Linhas lidas: {len(ddinter)}",
    f"Fármacos: {len(farmacos)}",
    f"Pares únicos: {len(interacoes)}",
    f"Ocorrências repetidas removidas: {len(ddinter) - len(interacoes)}",
    "Gravidade dos pares únicos:",
    gravidade.to_string(),
    "",
    "DrugCentral",
    f"Ficheiro: {ficheiro_drugcentral.name}",
    f"Linhas lidas: {len(drugcentral)}",
    f"Linhas excluídas pelo filtro de organismo: {len(drugcentral) - n_humanos}",
    f"Registos humanos: {n_humanos}",
    f"  Com MOA=1: {com_moa.sum()}",
    f"  Com MOA em branco: {n_humanos - com_moa.sum()}",
    f"  Com vários identificadores em ACCESSION: {com_varios_ids.sum()}",
    f"  Com vários identificadores e MOA=1: {(com_varios_ids & com_moa).sum()}",
    f"Linhas após separar ACCESSION: {n_apos_separacao}",
    f"Linhas idênticas removidas: {n_apos_separacao - len(alvos)}",
    f"Linhas exportadas: {len(alvos)}",
])

relatorio = raiz / "reports" / "02_preparacao_dados" / "relatorio.txt"
relatorio.parent.mkdir(parents=True, exist_ok=True)
relatorio.write_text("\n".join(resumo) + "\n", encoding="utf-8")

print(f"Tabelas: {saida.relative_to(raiz)}")
print(f"Relatório: {relatorio.relative_to(raiz)}")
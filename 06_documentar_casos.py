# 06_documentar_casos.py

from pathlib import Path
import pandas as pd

RAIZ = Path(__file__).resolve().parent
DADOS = RAIZ / "data" / "processed"
SAIDA = RAIZ / "reports" / "06_casos_clinicos"
PARES = ["DDInterID_A", "DDInterID_B"]

CASOS = [
    {
        "DDInterID_A": "DDInter1033",
        "DDInterID_B": "DDInter1771",
        "PerfilEsperado": "Com partilha",
        "Documento": "AUBAGIO (teriflunomide), DailyMed",
        "Seccoes": "4 e 12.3",
        "URL": "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=4650d12c-b9c8-4525-b07f-a2d773eca155",
        "ObservacaoDocumental": (
            "O documento indica que o teriflunomide é o principal metabolito ativo do "
            "leflunomide e classifica a coadministração como contraindicada. "
            "As secções consultadas não quantificam o risco clínico do par."
        ),
    },
    {
        "DDInterID_A": "DDInter1951",
        "DDInterID_B": "DDInter76",
        "PerfilEsperado": "Sem partilha registada",
        "Documento": "Amiodarone Hydrochloride, DailyMed",
        "Seccoes": "7 — Drug Interactions (Warfarin)",
        "URL": "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=57f7f2ea-4ca9-4ada-e063-6294a90a492b",
        "ObservacaoDocumental": (
            "O documento refere potenciação da resposta anticoagulante da varfarina "
            "com a amiodarona e a possibilidade de hemorragia grave ou fatal."
        ),
    },
    {
        "DDInterID_A": "DDInter1675",
        "DDInterID_B": "DDInter393",
        "PerfilEsperado": "Cobertura insuficiente",
        "Documento": "Simvastatin, DailyMed",
        "Seccoes": "7.1, tabela 2",
        "URL": "https://dailymed.nlm.nih.gov/dailymed/drugInfo.cfm?setid=50733b85-067d-99c3-e063-6394a90a4244",
        "ObservacaoDocumental": (
            "O documento inclui a claritromicina entre os inibidores fortes do CYP3A4. "
            "Descreve um aumento da exposição à sinvastatina e do risco de miopatia "
            "e rabdomiólise com esta classe de inibidores."
        ),
    },
]


def main():
    farmacos = pd.read_csv(DADOS / "farmacos_ddinter.csv", dtype=str, keep_default_na=False)
    nomes = farmacos.set_index("DDInterID")["Drug"]
    pares = pd.read_csv(DADOS / "interacoes_com_alvos.csv", dtype=str, keep_default_na=False)
    pares = pares.set_index(PARES, verify_integrity=True)

    linhas = []
    for caso in CASOS:
        a, b = sorted(caso[c] for c in PARES)
        if (a, b) not in pares.index:
            raise ValueError(f"Par ausente do DDInter: {a}, {b}.")
        par = pares.loc[(a, b)]
        if par["Level"] != "Major":
            raise ValueError(f"Par sem classificação Major: {a}, {b}.")
        n = par["NAlvosComuns"]
        if par["CoberturaMOA"] != "Ambos":
            perfil = "Cobertura insuficiente"
        elif int(n) > 0:
            perfil = "Com partilha"
        else:
            perfil = "Sem partilha registada"
        if perfil != caso["PerfilEsperado"]:
            raise ValueError(f"Cobertura ou partilha diferente da esperada: {a}, {b}.")

        linhas.append({
            "DDInterID_A": a, "Drug_A": nomes[a],
            "DDInterID_B": b, "Drug_B": nomes[b],
            "Level": par["Level"],
            "CoberturaMOA": par["CoberturaMOA"],
            "Perfil": perfil,
            "NAlvosComuns": n,
            "AccessionsEmComum": par["AccessionsEmComum"],
            **{k: caso[k] for k in ("Documento", "Seccoes", "URL", "ObservacaoDocumental")},
        })

    SAIDA.mkdir(parents=True, exist_ok=True)
    tabela = pd.DataFrame(linhas)
    tabela.to_csv(SAIDA / "casos_clinicos.csv", index=False)
    print(tabela[["Drug_A", "Drug_B", "Level", "Perfil", "NAlvosComuns"]].to_string(index=False))


if __name__ == "__main__":
    main()

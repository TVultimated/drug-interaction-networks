# 06_documentar_casos.py

from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import re
from urllib.parse import urlencode
from urllib.request import urlopen
from uuid import UUID
from xml.etree import ElementTree as ET

import pandas as pd

RAIZ = Path(__file__).resolve().parent
DADOS = RAIZ / "data" / "processed"
SAIDA = RAIZ / "reports" / "06_casos_clinicos"
URL = "https://dailymed.nlm.nih.gov/dailymed/"
API = URL + "services/v2/"
NS = {"s": "urn:hl7-org:v3"}
COLUNAS_PAR = ["DDInterID_A", "DDInterID_B"]
CASOS = [
    ("DDInter1033", "DDInter1771"),
    ("DDInter1951", "DDInter76"),
    ("DDInter1675", "DDInter393"),
    ("DDInter1166", "DDInter393"),
    ("DDInter1497", "DDInter1707"),
]
DOCUMENTOS_POR_FARMACO = 2
ORAL = re.compile(r"\b(?:tablet|capsule|oral|suspension)\b", re.I)
RISCO = re.compile(
    r"\b(?:risk of|may (?:cause|result in|lead to)|can (?:cause|result in|lead to)|"
    r"associated with|resulting in|result(?:s|ed)? in|reported with|fatal|life[- ]threatening)\b",
    re.I,
)
DESFECHO = re.compile(
    r"\b(?:bleeding|h[ae]+morrhag\w*|myopath\w*|rhabdomyolysis|bradycardia|"
    r"arrhythmia\w*|torsad\w*|hypotension|syncope|seizure\w*|thrombosis|"
    r"(?:liver|renal|kidney|heart|respiratory) (?:injury|failure)|hepatotoxicity|"
    r"respiratory depression|hypoglyc[ae]mia|hyperkal[ae]mia|sedation|"
    r"serotonin syndrome|angioedema|anaphylaxis|death|toxicity)\b", re.I,
)
NEGACAO = re.compile(r"\b(?:no (?:evidence of |significant |increased )?risk|did not|does not|not associated)\b", re.I)
RESTRICAO = re.compile(r"\b(?:contraindicat\w*|avoid|not recommended|must not)\b", re.I)
TOMA_CONJUNTA = re.compile(
    r"\b(?:co[- ]?administr\w*|concomitant\w*|concurrent\w*|together|combination)\b", re.I
)
CONTRA = "Contraindicação ou restrição sem consequência detetada no excerto"
DIRETA = "Possível consequência descrita para o par"
CLASSE = "Possível consequência descrita para a classe"
MENCAO = "Menção sem consequência detetada no excerto"
ORDEM = {DIRETA: 0, CLASSE: 1, CONTRA: 2, MENCAO: 3}


def ler_url(url):
    with urlopen(url, timeout=20) as resposta:
        return resposta.read()


def guardar(ficheiro, dados):
    ficheiro.parent.mkdir(parents=True, exist_ok=True)
    ficheiro.write_bytes(dados)


def procurar_documentos(nome):
    consulta = API + "spls.json?" + urlencode(
        {"drug_name": nome, "doctype": "34391-3", "pagesize": 20}
    )
    ficheiro = SAIDA / "consultas" / (nome_seguro(nome) + ".json")
    dados = ler_url(consulta)
    resultado = json.loads(dados)
    guardar(ficheiro, dados)
    documentos = resultado["data"]
    documentos = sorted(documentos, key=lambda d: not bool(ORAL.search(d["title"])))
    return documentos[:DOCUMENTOS_POR_FARMACO], resultado["metadata"]["total_elements"], consulta


def nome_seguro(nome):
    prefixo = re.sub(r"[^a-zA-Z0-9]+", "_", nome).strip("_")[:60]
    return f"{prefixo}_{sha256(nome.encode()).hexdigest()[:10]}"


def atributo(elemento, campo, nome):
    filho = elemento.find(f"s:{campo}", NS)
    return filho.get(nome, "") if filho is not None else ""


def descarregar_documento(set_id):
    set_id = str(UUID(set_id))
    dados = ler_url(f"{API}spls/{set_id}.xml")
    raiz = ET.fromstring(dados)
    if atributo(raiz, "setId", "root").casefold() != set_id:
        raise ValueError("O XML recebido não corresponde ao identificador solicitado.")
    documento_id = str(UUID(atributo(raiz, "id", "root")))
    ficheiro = SAIDA / "documentos_dailymed" / f"{set_id}_{documento_id}.xml"
    guardar(ficheiro, dados)
    return raiz, documento_id, ficheiro.relative_to(SAIDA).as_posix()


def texto(elemento):
    return " ".join("".join(elemento.itertext()).split()) if elemento is not None else ""


def blocos_tabela(tabela):
    for corpo in tabela.findall("s:tbody", NS) or [tabela]:
        grupo = []
        titulo = ""
        for linha in corpo.findall("s:tr", NS):
            celulas = [texto(c) for c in linha]
            if not any(celulas):
                continue
            if len(celulas) == 1:
                if grupo:
                    yield "\n".join(grupo), titulo
                titulo, grupo = celulas[0], [celulas[0]]
            elif titulo and celulas[0].rstrip(":").casefold() in {
                "clinical impact", "intervention", "examples"
            }:
                grupo.append(" | ".join(celulas))
            else:
                if len(grupo) > 1:
                    yield "\n".join(grupo), titulo
                grupo, titulo = [], ""
                yield " | ".join(celulas), ""
        if len(grupo) > 1:
            yield "\n".join(grupo), titulo


def blocos_texto(corpo):
    for elemento in corpo:
        tipo = elemento.tag.rsplit("}", 1)[-1]
        if tipo == "table":
            yield from blocos_tabela(elemento)
        elif tipo == "list":
            for item in elemento.findall("s:item", NS):
                yield texto(item), ""
        else:
            yield texto(elemento), ""
    if not len(corpo):
        yield texto(corpo), ""


def seccoes(elemento, numero_pai="", titulo_pai=""):
    for sec in elemento.findall("s:component/s:section", NS):
        titulo = texto(sec.find("s:title", NS))
        numero = re.match(r"^(\d+(?:\.\d+)*)(?:\s|$)", titulo)
        numero = numero.group(1) if numero else numero_pai
        titulo = titulo or titulo_pai
        corpo = sec.find("s:text", NS)
        if corpo is not None and (numero.split(".")[0] in {"4", "5", "7"} or numero == "12.3"):
            yield numero, titulo, corpo
        yield from seccoes(sec, numero, titulo)


def indica_desfecho(texto):
    return bool(RISCO.search(texto) and DESFECHO.search(texto) and not NEGACAO.search(texto))


def extrair_evidencia(raiz, parceiro):
    mencao = re.compile(r"(?<!\w)" + re.escape(parceiro) + r"(?!\w)", re.I)
    corpo = raiz.find("s:component/s:structuredBody", NS)
    if corpo is None:
        return
    for numero, titulo, sec in seccoes(corpo):
        for excerto, classe in blocos_texto(sec):
            if not mencao.search(excerto):
                continue
            if classe:
                impacto = next((s for s in excerto.splitlines()
                                if s.casefold().startswith("clinical impact:")), "")
                exemplos = next((s for s in excerto.splitlines()
                                 if s.casefold().startswith("examples:")), "")
                if mencao.search(exemplos) and indica_desfecho(impacto):
                    yield numero, titulo, CLASSE, classe, impacto, excerto
                    continue
            else:
                celulas = excerto.split(" | ")
                linha_par = len(celulas) > 1 and any(mencao.fullmatch(c.strip()) for c in celulas[:-1])
                frases = re.split(r"\s*[•▪]\s*|(?<=[.!?])\s+(?=[A-Z])", celulas[-1])
                consequencia = next((f for f in frases if indica_desfecho(f) and (
                    linha_par or (mencao.search(f) and TOMA_CONJUNTA.search(f))
                )), "")
                restricao = next((f for f in frases if (
                    (linha_par or mencao.search(f)) and (
                        RESTRICAO.search(f) or (numero == "4" and TOMA_CONJUNTA.search(f))
                    )
                )), "")
                if consequencia:
                    yield numero, titulo, DIRETA, "", consequencia, excerto
                elif restricao and (linha_par or TOMA_CONJUNTA.search(restricao)):
                    yield numero, titulo, CONTRA, "", "", restricao
                elif numero != "12.3":
                    yield numero, titulo, MENCAO, "", "", excerto
                continue
            yield numero, titulo, MENCAO, classe, "", excerto


def pares_para_analisar():
    farmacos = pd.read_csv(DADOS / "farmacos_ddinter.csv", dtype=str, keep_default_na=False)
    nomes = farmacos.set_index("DDInterID", verify_integrity=True)["Drug"]
    dados = pd.read_csv(DADOS / "interacoes_com_alvos.csv", dtype=str, keep_default_na=False)
    dados = dados.set_index(COLUNAS_PAR, verify_integrity=True)
    vistos = set()
    casos = []
    for pedido in CASOS:
        a, b = sorted(pedido)
        if (a, b) in vistos:
            raise ValueError(f"Par repetido: {a}, {b}.")
        vistos.add((a, b))
        if (a, b) not in dados.index or dados.at[(a, b), "Level"] != "Major":
            raise ValueError(f"Par ausente ou sem classificação Major: {a}, {b}.")
        par = dados.loc[(a, b)]
        casos.append(dict(DDInterID_A=a, DDInterID_B=b, Drug_A=nomes[a], Drug_B=nomes[b],
                          Level=par["Level"], CoberturaMOA=par["CoberturaMOA"],
                          NAlvosComuns=par["NAlvosComuns"]))
    return casos


def pesquisar_par(caso, listas, documentos, erros):
    evidencias, fontes = [], []
    falhas = 0
    par = {k: caso[k] for k in (*COLUNAS_PAR, "Drug_A", "Drug_B")}
    for nome, parceiro in ((caso["Drug_A"], caso["Drug_B"]), (caso["Drug_B"], caso["Drug_A"])):
        if nome not in listas:
            fontes.append(dict(par, FarmacoFonte=nome, Estado="Erro na pesquisa", Erro=erros[nome]))
            falhas += 1
            continue
        candidatos, total, consulta = listas[nome]
        if not candidatos:
            fontes.append(dict(par, FarmacoFonte=nome, Consulta=consulta, TotalResultados=total,
                               Estado="Sem documentos devolvidos"))
        for candidato in candidatos:
            set_id = candidato["setid"]
            fonte = dict(par, FarmacoFonte=nome, FarmacoProcurado=parceiro, Consulta=consulta,
                         TotalResultados=total, Documento=candidato["title"],
                         SetID=set_id, URL=f"{URL}drugInfo.cfm?setid={set_id}")
            if set_id not in documentos:
                fontes.append(dict(fonte, Estado="Erro no documento", Erro=erros[set_id]))
                falhas += 1
                continue
            raiz, doc_id, xml = documentos[set_id]
            fonte.update(DocumentoID=doc_id, Versao=atributo(raiz, "versionNumber", "value"),
                         DataEfetiva=atributo(raiz, "effectiveTime", "value"), XML=xml)
            achados = list(dict.fromkeys(extrair_evidencia(raiz, parceiro)))
            fontes.append(dict(fonte, Estado="Consultado", Excertos=len(achados)))
            for numero, titulo, tipo, classe, efeito, excerto in achados:
                evidencias.append(dict(fonte, Seccao=numero, TituloSeccao=titulo, Tipo=tipo,
                                       Classe=classe, ConsequenciaCandidata=efeito, Excerto=excerto))
    ordenadas = sorted(evidencias, key=lambda r: (ORDEM[r["Tipo"]], not bool(ORAL.search(r["Documento"]))))
    melhor = ordenadas[0] if ordenadas else {}
    n_fontes = sum(f["Estado"] == "Consultado" for f in fontes)
    sem_resultado = ("Sem excertos nas fontes consultadas" if n_fontes
                     else "Nenhum documento consultado")
    resumo = dict(caso, DocumentosConsultados=n_fontes,
                  Falhas=falhas, Excertos=len(evidencias),
                  Resultado=melhor.get("Tipo", sem_resultado),
                  ConsequenciaCandidata=melhor.get("ConsequenciaCandidata", ""),
                  Fonte=melhor.get("URL", ""), Seccao=melhor.get("Seccao", ""),
                  DocumentoID=melhor.get("DocumentoID", ""),
                  RevisaoHumana="Pendente")
    return resumo, ordenadas, fontes


def recolher_em_paralelo(chaves, funcao, pool, erros):
    trabalhos = {chave: pool.submit(funcao, chave) for chave in chaves}
    resultado = {}
    for chave, trabalho in trabalhos.items():
        try:
            resultado[chave] = trabalho.result()
        except (OSError, ValueError, ET.ParseError, KeyError) as erro:
            erros[chave] = str(erro)
    return resultado


def main():
    casos = pares_para_analisar()
    nomes = sorted({c[k] for c in casos for k in ("Drug_A", "Drug_B")})
    recolha_utc = datetime.now(timezone.utc).isoformat(timespec="seconds")
    erros = {}
    with ThreadPoolExecutor(max_workers=4) as pool:
        listas = recolher_em_paralelo(nomes, procurar_documentos, pool, erros)
        ids = sorted({d["setid"] for candidatos, _, _ in listas.values() for d in candidatos})
        documentos = recolher_em_paralelo(ids, descarregar_documento, pool, erros)
    resumos, evidencias, fontes = [], [], []
    for caso in casos:
        resumo, achados, consultadas = pesquisar_par(caso, listas, documentos, erros)
        resumos.append(resumo)
        evidencias.extend(achados)
        fontes.extend(consultadas)
        print(f"{caso['Drug_A']} + {caso['Drug_B']}: {resumo['Resultado']}")
    SAIDA.mkdir(parents=True, exist_ok=True)
    for nome, linhas in (("casos_clinicos", resumos),
                         ("evidencia_dailymed", evidencias), ("fontes_dailymed", fontes)):
        tabela = pd.DataFrame(linhas)
        if tabela.empty:
            tabela = pd.DataFrame(columns=[*COLUNAS_PAR, "Tipo", "Excerto"])
        tabela.insert(0, "RecolhaUTC", recolha_utc)
        tabela.to_csv(SAIDA / f"{nome}.csv", index=False, encoding="utf-8-sig")
    print(f"Resultados em {SAIDA.relative_to(RAIZ)}")
    return int(bool(erros))


if __name__ == "__main__":
    raise SystemExit(main())

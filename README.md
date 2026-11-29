# Redes de interações medicamentosas

Análise da rede de interações registadas no **DDInter**, cruzada com dados sobre alvos biológicos do **DrugCentral**. O projeto foi desenvolvido na unidade curricular de Análise de Redes Avançada, no Mestrado em Inteligência Artificial do Iscte.

![Subgrafo de 40 fármacos do DDInter. A cor dos nós indica a comunidade; a cor das ligações indica a gravidade.](reports/04_analise_rede/subgrafo_rede.png)

*Subgrafo de 40 fármacos da maior componente conexa, usado para visualizar as ligações. A rede completa inclui 1 939 fármacos e 160 235 interações registadas.*

## Perguntas e resultados

| Pergunta | Resultado |
| --- | --- |
| **Quais são os fármacos com mais interações e como varia a gravidade?** | A dexametasona teve mais interações registadas (910). Quando se contam apenas as interações graves, o siponimod ficou em primeiro lugar (504). [Ver métricas e ordenações](reports/04_analise_rede/). |
| **Os pares com interação registada partilham alvos biológicos mais frequentemente?** | Entre os pares com dados de alvos para ambos os fármacos, 2,63% dos pares com interação registada partilhavam pelo menos um alvo humano assinalado como parte do mecanismo de ação, face a 1,15% dos pares sem registo. A diferença de 1,49 pontos percentuais foi sustentada pelo teste de permutação. [Ver comparação](reports/05_comparacao_alvos/). |
| **Que consequências clínicas são descritas para interações graves?** | A pesquisa no DailyMed identificou consequências clínicas possíveis em dois dos cinco pares selecionados. Os casos ilustram o que está documentado para esses pares; não permitem estimar a frequência dos efeitos ou generalizar ao resto da rede. [Ver casos e fontes](reports/06_casos_clinicos/). |

Na comparação de alvos, «sem registo» significa que o par não consta da extração do DDInter. A análise não permite concluir que a partilha de alvos seja a causa das interações.

## Como reproduzir a análise

1. Na raiz do projeto, instala as dependências num ambiente Python:

   ```sh
   python -m pip install -r requirements.txt
   ```

2. Coloca os ficheiros de origem nas pastas abaixo. O repositório não inclui a pasta `data/`.

   | Fonte | Ficheiros esperados |
   | --- | --- |
   | [DDInter](https://ddinter2.scbdd.com/) | Em `data/ddinter/`, os oito ficheiros `ddinter_downloads_code_<código>.csv`, com os códigos `A`, `B`, `D`, `H`, `L`, `P`, `R` e `V`. |
   | [DrugCentral](https://drugcentral.org/) | Em `data/drug_central/`, o ficheiro `drug.target.interaction.tsv`. |

3. Executa os scripts pela ordem indicada:

   ```sh
   python 01_analisar_dados.py
   python 02_preparar_dados.py
   python 03_cruzar_dados.py
   python 04_analisar_rede.py
   python 05_comparar_alvos.py
   python 06_documentar_casos.py
   ```

Os três primeiros scripts inventariam, preparam e cruzam os dados. Os três seguintes analisam a rede, comparam a partilha de alvos e pesquisam a informação de prescrição no [DailyMed](https://dailymed.nlm.nih.gov/dailymed/).

As tabelas intermédias são geradas em `data/processed/`. Os gráficos, relatórios e tabelas de resultados encontram-se em [`reports/`](reports/). Os resultados podem variar com a versão dos dados de origem; o último script consulta o DailyMed pela internet e os documentos disponíveis podem mudar.

## Licença

O código usa a [licença MIT](LICENSE). Os dados e documentos de terceiros mantêm os termos das respetivas fontes.

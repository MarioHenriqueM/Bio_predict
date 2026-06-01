# 🧬 BioPredict AI

> Pipeline **genômico** de predição de resistência antimicrobiana a partir de
> FASTA, com triagem complementar por **coloração de Gram**. Sempre mostra a
> **evidência** que sustenta cada conclusão.

![Python](https://img.shields.io/badge/Python-3.12-blue)
![version](https://img.shields.io/badge/version-0.2.0-green)
![tests](https://img.shields.io/badge/tests-171%20passing-brightgreen)
![status](https://img.shields.io/badge/status-prot%C3%B3tipo%20acad%C3%AAmico-orange)

> ⚠️ **Aviso:** protótipo **acadêmico** de apoio *in silico*, **não validado
> clinicamente** e **não é dispositivo médico** (ANVISA RDC 657/2022; FDA CDS).
> Não substitui cultura + antibiograma. Ver [Limitações](#-limitações-honestas).

---

## Índice

- [O que é](#-o-que-é)
- [O problema que resolve](#-o-problema-que-resolve)
- [A reformulação (por que o projeto mudou)](#-a-reformulação-por-que-o-projeto-mudou)
- [Como funciona](#-como-funciona)
- [Escopo](#-escopo-fechado)
- [Instalação](#-instalação)
- [Uso](#-uso)
- [Estrutura do projeto](#-estrutura-do-projeto)
- [Testes e qualidade](#-testes-e-qualidade)
- [Documentação](#-documentação)
- [Limitações honestas](#-limitações-honestas)

---

## 🔬 O que é

A partir do **genoma** de uma bactéria (ou de uma **observação de Gram**), o
BioPredict AI prediz:

- a **espécie**,
- a **morfologia / coloração de Gram**,
- e um **painel de resistência/sensibilidade a antibióticos** —

sempre acompanhado da **evidência** (genes, mutações, k-mers) que embasa cada
decisão.

## 🎯 O problema que resolve

Determinar a quais antibióticos uma bactéria é resistente por **antibiograma de
bancada** (padrão-ouro) é **lento (24–72 h) e custoso**. Em paralelo,
sequenciar genomas ficou barato. Como boa parte da resistência vem de **genes
adquiridos** e **mutações pontuais** legíveis no DNA, dá para *prever* o perfil
direto do genoma — um apoio rápido à decisão, **antes** do resultado de bancada.

## ♻️ A reformulação (por que o projeto mudou)

A primeira versão classificava resistência a partir de atributos **tabulares
sintéticos** (temperatura, pH, %GC) — uma construção **circular e
cientificamente inválida**, que foi **descartada** (vive em [`legacy/`](legacy/)).
A versão atual lê o **sinal causal real** no próprio genoma. Essa lição — *não
inferir um desfecho a partir de um proxy que não o contém* — guia todas as
decisões do sistema.

## ⚙️ Como funciona

```
                       ┌── Modalidade A: GENOMA (autoritativa) ──┐
FASTA do genoma  ──►  [E1] espécie ─► [E2] morfologia/Gram ─► [E3] resistência
                       (k-mers, ML)    (lookup)               (genes+mutações → R/S)

                       ┌── Modalidade B: IMAGEM (triagem/apoio) ─┐
Observação de Gram ─► [E0] diferencial de patógenos + orientação empírica educacional
(gram, morfologia)        (regra; NUNCA espécie no grupo Gram-negativo, NUNCA R/S)

Genoma + Gram juntos ─► modo HÍBRIDO: cross-check de coerência (só Gram/morfologia)
```

| Estágio | O que faz | Como |
|---|---|---|
| **1 — Espécie** | identifica a espécie | ML (Regressão Logística) sobre a **frequência de k-mers canônicos** (k=6, 2080 atributos); limiar de rejeição 0,97 → genoma fora do escopo vira "não identificada"; recusa genomas < 500 kb |
| **2 — Morfologia/Gram** | morfologia + coloração de Gram | *lookup* determinístico da espécie (`species_traits.yaml`) |
| **3a/3a′ — Genes AMR** | genes de resistência **adquiridos** | *containment* de k-mers (k=15, limiar 0,80) + **confirmação por BLAST** (identidade/cobertura ≥ 80%) |
| **3c — Mutações** | mutações cromossômicas em `gyrA`/`parC` | BLAST + tradução do códon (notação `S83L`) |
| **3b — Resistência** | painel R/S por antibiótico | **regra de conhecimento** (gene/mutação → antibiótico), **não** ML |

> **Por que regra e não ML no Estágio 3b?** É o que ResFinder/AMRFinderPlus
> fazem. Um ML treinado em "presença de gene → R" só re-aprenderia a tabela
> (circularidade). Expor a regra é mais transparente e auditável.

**Filosofia "falha honesta":** um estágio sem modelo/dado **não inventa
resultado** — devolve vazio/`UNKNOWN` e acumula um **aviso**. É o contraponto
deliberado ao *fallback* silencioso do preditor legado.

## 📋 Escopo (fechado)

- **6 espécies:** *Escherichia coli, Klebsiella pneumoniae, Staphylococcus
  aureus, Pseudomonas aeruginosa, Acinetobacter baumannii, Salmonella enterica*.
- **8 antibióticos:** Ampicilina, Amoxicilina-clavulanato, Ceftriaxona,
  Meropenem, Gentamicina, Ciprofloxacino, Sulfametoxazol-trimetoprim,
  Tetraciclina.
- **8 famílias de genes AMR:** `blaTEM, blaCTX-M, blaKPC, blaNDM, aac6, qnrS,
  sul1, tetA` + mutações em `gyrA`/`parC`.

## 📦 Instalação

Requer **Python 3.12+**. O **BLAST+** é o único componente externo e é
**opcional** (sem ele, o Estágio 3 roda só por k-mer, com aviso honesto).

```bash
# 1. Ambiente virtual
python -m venv .venv
# Windows:  .venv\Scripts\activate
# Linux/macOS:  source .venv/bin/activate

# 2. Dependências de runtime
pip install -r requirements.txt
```

- **BLAST+ (opcional):** passo a passo em [`docs/INSTALL.md`](docs/INSTALL.md).
- **Docker (recomendado — já traz Python, deps, BLAST+ e dados):** ver
  [`docs/DOCKER.md`](docs/DOCKER.md).

## 🚀 Uso

```bash
# Genômico (FASTA) — caminho principal
python -m biopredict.interfaces.cli genoma.fasta

# Triagem por Gram (roda sem Biopython)
python -m biopredict.interfaces.cli --gram neg --morfo bacilo

# Híbrido (genoma + Gram, com cross-check)
python -m biopredict.interfaces.cli genoma.fasta --gram pos --morfo coco --arranjo cacho

# API REST:  GET /health · POST /analyze · POST /analyze-image · POST /analyze-hybrid
uvicorn biopredict.interfaces.api:app --port 8000

# Interface web
streamlit run biopredict/interfaces/streamlit_app.py

# Stack containerizada (API :8000 + Streamlit :8501)
docker compose up -d
```

Há FASTAs de exemplo em [`data/samples/`](data/samples/).

## 🗂️ Estrutura do projeto

```
biopredict/                # pacote da aplicação
├── core/                  # orquestração: pipeline, hybrid_pipeline, config, logger
├── domain/                # dataclasses imutáveis (contratos entre estágios)
├── genomics/              # fasta_io, kmers (featurização)
├── stage0_imaging/        # triagem por Gram (observação + advisor)
├── stage1_species/        # identificação de espécie (ML sobre k-mers)
├── stage2_morphology/     # morfologia/Gram por lookup
├── stage3_resistance/     # genes AMR + mutações + BLAST + regra R/S
└── interfaces/            # cli, api (FastAPI), streamlit_app
data/
├── reference/             # YAMLs de referência + amr_sequences.fasta
└── samples/               # FASTAs de exemplo (toy)
docs/                      # METHOD, LIMITATIONS, SOURCES, apresentação, artigo
models/                    # metadados do modelo treinado (species_metadata.json)
tests/                     # unit/ + integration/ (171 casos)
```

## ✅ Testes e qualidade

```bash
pytest                     # 171 casos (unitários + integração)
ruff check . && ruff format --check .
```

- **171 testes** verdes cobrindo k-mers, FASTA, identificador, detector/
  confirmador AMR, mutações, preditor, triagem por Gram, pipeline híbrido e as
  3 interfaces.
- **Reprodutibilidade:** semente fixa (42), dados versionados, imagem Docker
  determinística (`biopredict:0.2.0`, deps travadas por *lockfile*
  [`requirements.lock`](requirements.lock)).
- **Stack:** Python 3.12, scikit-learn, Biopython, BLAST+, FastAPI, Streamlit.

## 📚 Documentação

- [`explica.md`](explica.md) — visão geral didática do sistema.
- [`docs/METHOD.md`](docs/METHOD.md) — método e decisões técnicas.
- [`docs/LIMITATIONS.md`](docs/LIMITATIONS.md) — limites e validade.
- [`docs/SOURCES.md`](docs/SOURCES.md) — fontes e referências.
- [`docs/apresentacao/`](docs/apresentacao/) — material de apresentação (CRISP-DM,
  comparação de algoritmos, métricas).
- [`docs/artigo/artigo.pdf`](docs/artigo/artigo.pdf) — artigo do projeto.

## ⚖️ Limitações honestas

- **Não identifica espécie por imagem** no grupo Gram-negativo (limite
  biológico — são idênticos no Gram) e **não prediz resistência por imagem**.
- Detecção em **nível de família** de gene, não de alelo (detecta `blaKPC`, não
  `blaKPC-2`).
- **"Sensível" = ausência de evidência conhecida**, não garantia de eficácia.
- **Não é validado clinicamente nem é dispositivo médico.** A decisão
  terapêutica é do médico; a confirmação definitiva é **cultura + antibiograma**.

---

*Protótipo acadêmico. BioPredict AI v0.2.0.*

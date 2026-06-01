# ROADMAP — BioPredict AI

Reformulação para pipeline genômico (2026-05-22). Fases com status e
critérios de aceite. Status: ✅ feito | 🟡 em andamento | ⏳ planejado.

Spec de design completa: `.paul/PLAN-reformulacao-genomica.md`.

---

## Fase 0 — Rede de segurança ✅

`git init`, `.gitignore`, commit do snapshot pré-reformulação, branch
`reformulacao-genomica`; `pip install pyyaml pytest` no `.venv`.

**Aceite:** snapshot no git; `import yaml, pytest` OK. ✅

## Fase 1 — Fundação ✅

Pacote `biopredict/` (core, domain, genomics, 3 estágios, interfaces);
orquestrador; dados de referência curados offline; FASTA-toy; CLI; testes
unitários e de integração; código legado movido para `legacy/`.

**Aceite:** CLI roda os 3 estágios ponta-a-ponta; estágio 2 funcional;
estágios 1/3 em placeholder honesto; `pytest` verde; disclaimer na saída. ✅

## Fase 2 — Estágio 2 completo + interfaces ✅

API REST (`GET /health`, `POST /analyze`) e UI Streamlit funcionando, com
disclaimer; `species_traits.yaml` com as 6 espécies e fonte citada.

**Aceite:** as 3 interfaces (CLI, API, Streamlit) sobem e respondem; teste de
integração do estágio 2 cobre as 6 espécies; 41 testes passando. ✅

## Fase 3 — Dados + Estágio 1 (espécie) ✅

90 genomas RefSeq (15/espécie) + 9 de outgroup baixados do NCBI. Classificador
de espécie por k-mers (k=6) treinado — LogReg venceu o RandomForest por CV.
Limiar de rejeição calibrado em 0.97.

**Aceite:** 100% de acurácia em hold-out de 18 genomas não vistos; genoma fora
do conjunto -> "não identificada"; matriz de confusão sem erros. Ressalva:
hold-out pequeno e genomas não curados para diversidade — ver `config.md`. ✅

## Fase 4 — Estágio 3 (detecção AMR + resistência) ✅

Banco de 182 genes AMR do NCBI AMRFinderPlus; `amr_detector` por k-mer
containment; preditor de resistência por regra de conhecimento (gene → R),
não ML — evita a circularidade de um classificador genótipo→fenótipo.

**Aceite:** o detector encontra genes plantados num genoma de teste e não
acusa em genoma aleatório; a CLI num genoma real reporta os genes e o painel
R/S com a evidência; 44 testes verdes. ✅

## Fase 5 — Qualidade, validação, disclaimers ✅

Cobertura de teste ampliada das camadas críticas: 91 testes (47 novos na
Fase 5) cobrindo kmers, fasta_io, models, identifier (com fake model),
features, config, predictor, resolver, CLI, AMR detector, API, pipeline
integration e pipeline warnings. `docs/SOURCES.md`, `docs/LIMITATIONS.md` e
`docs/METHOD.md` criados. Disclaimer auditado em CLI, API e Streamlit.

**Aceite:** `pytest` verde (91/91 em 5.83s); `docs/` documenta limitações e
fontes. ✅

## Fase 6 — Confirmação por alinhamento BLAST ✅

Nova camada `blast_confirmer.py` revalida hits do k-mer alinhando o genoma
contra `amr_sequences.fasta` com BLAST+. Campos opcionais em `AMRGeneHit`
(`confirmed_by_blast`, `blast_identity`, `blast_coverage`); predictor
filtra hits não-confirmados quando a confirmação rodou. Fallback honesto:
sem BLAST, warning + modo Fase 4. Plano em
`.paul/phases/06-refinement/06-01-PLAN.md`.

**Aceite:** 107 testes passing (0 skipped); `docs/` inclui `INSTALL.md`,
`Provedora_problens.md`, `Provedora_problens_cybersec.md`,
`base_dados.md`. BLAST+ 2.17.0 portable em `ncbi-blast-2.17.0+/bin/`,
configurado via `BLAST_BIN_DIR` no `.env`. ✅

## Fase 7 — Mutação cromossômica gyrA/parC ✅

Novo estágio 3c (`mutation_detector.py`) entre 3a' e 3b. Algoritmo
BLAST-based: alinha gene de referência contra o genoma, mapeia códon
catalogado pelo alinhamento, traduz e compara com AA mutante esperado.
20 mutações em gyrA/parC para as 6 espécies, todas afetando
Ciprofloxacino, curadas de literatura primária (Pubmed). Predictor
combina genes adquiridos + mutações; `ResistanceCall.supporting_mutations`
expõe a evidência. `ChromosomalMutation` em domain.
Plano em `.paul/phases/07-chromosomal/07-01-PLAN.md`.

**Aceite:** 140 testes passing (0 skipped) em ~30 s; smoke test
ponta-a-ponta com mutação plantada detecta via `blastn` real;
`docs/METHOD.md`, `LIMITATIONS.md`, `SOURCES.md`, `base_dados.md`
atualizados. ✅

**Escopo deliberadamente enxuto:** apenas Ciprofloxacino; substituições
pontuais (não indel/frameshift); curadoria manual (não importa
PointFinder, evita GPL3).

## Fase 8 — Dockerização ✅

`Dockerfile` multi-stage (`python:3.12-slim` builder + runtime) com
BLAST+ via `apt install ncbi-blast+`; `docker-compose.yml` serve API
(porta 8000) e Streamlit (porta 8501) da mesma imagem via YAML anchor.
Usuário não-root, healthchecks, labels OCI. `.dockerignore` exclui
legacy/portable/genomas. Pip com `--retries 10` para sobreviver à
instabilidade PyPI/Fastly. Plano em
`.paul/phases/08-dockerization/08-01-PLAN.md`.

**Aceite:** build completo em ~12 min; imagem 1.39 GB (acima do alvo de
700 MB, mas funcional); `docker run` da CLI no toy ok; `docker compose
up` sobe ambos serviços healthy em <10s; `curl /health` 200 OK em ambos;
140 testes do host continuam verdes; `docs/DOCKER.md` cobre tudo. ✅

**Refinamento conhecido:** encolher imagem (sklearn + pandas + numpy +
streamlit puxam ~1.1 GB) e push em registry ficam para fases futuras.

## Refinamentos opcionais

- Ampliar catálogo de mutações (rpoB/Rifampicina exige novo antibiótico
  no `antibiotics.yaml`; embB, katG, ftsI).
- Curadoria de diversidade dos genomas do Estágio 1.
- ✅ **Lint/format** — `ruff` adicionado em `pyproject.toml` (E, W, F, I,
  UP, B); 18 issues corrigidos; 26 arquivos reformatados; `ruff check`
  clean; 140 testes verdes.
- AMRFinderPlus opcional para confirmar genes no Estágio 3a com a
  ferramenta de referência clínica.

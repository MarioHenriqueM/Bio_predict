# STATE — BioPredict AI

**Última atualização:** 2026-05-31
**Atualizado por:** lock plugado/validado + teste de persistência e limpeza do daemon Docker (Claude)

---

## Current Position

- **Estado geral:** Fases 0-8 concluídas e validadas. Pipeline genômico
  empacotado como imagem Docker `biopredict:0.2.0` (1.35 GB), agora com
  `requirements.txt` PINADO e `requirements.lock` plugado no build (`-c`
  constraints; build reprodutível e validado, 2026-05-31).
  **140 testes passing (0 skipped)** no host; container roda CLI/API/Streamlit
  via override de comando. Documentação completa em `docs/`.
- **Fase atual:** Fase 8 ✅ — `Dockerfile` multi-stage, `docker-compose.yml`
  com API (8000) + Streamlit (8501), ambos healthy. BLAST+ via apt
  (2.16.0+). `docs/DOCKER.md` cobre build/run/compose/retreino.
- **Branch git:** `reformulacao-genomica`. Sem commits de trabalho.
- **Estado do daemon Docker (snapshot 2026-05-31, pós-limpeza):** imagem
  `biopredict:0.2.0` (`ce4e8926…`, 305 MB content / 1.35 GB) presente e
  íntegra — integridade confirmada por teste de persistência (run → `stop`
  → `start` a frio → `/health` `{"status":"ok",…}` OK). Sem containers ou
  redes órfãos do projeto (`compose down` limpo). Housekeeping de espaço:
  4 imagens dangling de abril removidas (layers compartilhadas → 0 B diretos)
  e **~11,9 GB de build cache recuperável** liberados (`docker image prune -f`
  + `docker builder prune -f`, escopo "recuperável"); build cache 30,2 →
  18,27 GB. Preservados: cache de build reutilizável e imagens de outros
  projetos (daemon compartilhado). O cache de wheels do pip foi liberado —
  rebuild a frio re-baixa wheels (rede normalizada). *Número de cache é
  pontual; muda no próximo build.*

## Loop Position

- **Etapa do ciclo:** Fase 7 fechada integralmente. Predictor agora
  combina duas fontes de evidência (genes adquiridos + mutações);
  `ResistanceCall` ganhou `supporting_mutations`; `PipelineResult`
  ganhou `chromosomal_mutations`. Curadoria manual em YAML (sem
  PointFinder direto, evita GPL3).
- **Próximos ciclos candidatos (sem obrigatoriedade)** — alinhados com
  `paul.json` (`loop_position`); Fases 7, 8 (dockerização) e lint/format
  (ruff) **já concluídas**:
  - **Encolhimento agressivo da imagem** — imagens CLI/UI separadas tirariam
    ~250 MB do Streamlit, mas contraria a decisão de imagem única.
  - **Push em registry** (Docker Hub / GHCR).
  - **Ampliar catálogo de mutações cromossômicas** — `rpoB`/Rifampicina
    (a Fase 7 já cobre `gyrA`/`parC` para Ciprofloxacino).
  - **Curadoria de diversidade dos genomas do estágio 1** — reduz o
    otimismo do 100% de hold-out.

## O que foi feito na reformulação

- **Fase 0:** git, snapshot, branch, pyyaml/pytest.
- **Fase 1:** pacote `biopredict/` — domínio, genomics, core, 3 estágios, CLI;
  legado em `legacy/`.
- **Fase 2:** API REST (FastAPI) e UI Streamlit.
- **Fase 3:** estágio 1 — classificador de espécie por k-mers, treinado em
  90 genomas RefSeq do NCBI.
- **Fase 4:** estágio 3 — detecção de genes AMR por k-mer containment (banco
  do AMRFinderPlus) + predição de resistência por regra de conhecimento.
- **Fase 5:** 91 testes verdes (cobertura nas camadas críticas — kmers,
  models, identifier com fake model, predictor, features, config, CLI,
  pipeline integration); `docs/SOURCES.md`, `docs/LIMITATIONS.md`,
  `docs/METHOD.md`; disclaimer auditado em CLI, API e Streamlit.
- **Fase 6:** estágio 3a' opcional — `blast_confirmer.py` revalida hits
  do k-mer por alinhamento BLAST+; `AMRGeneHit` ganhou campos
  `confirmed_by_blast`/`blast_identity`/`blast_coverage` (default None);
  predictor filtra não-confirmados quando confirmação rodou; +16 testes
  (107 total, 1 skipped sem `blastn`); `docs/INSTALL.md` novo;
  `docs/METHOD.md` e `LIMITATIONS.md` atualizados.
- **Fase 7:** estágio 3c — `mutation_detector.py` detecta substituições
  pontuais em gyrA/parC catalogadas; `ChromosomalMutation` em domain;
  predictor combina genes + mutações como evidências paralelas;
  `supporting_mutations` em `ResistanceCall`; +33 testes (140 total);
  `chromosomal_mutations.yaml` com 20 mutações curadas de literatura
  primária; `download_chromosomal.py` análogo aos demais downloaders.
- **Fase 8:** dockerização — `Dockerfile` multi-stage (builder com
  build-essential, runtime com BLAST+ via apt); `docker-compose.yml`
  com API (8000) + Streamlit (8501) compartilhando build; `.dockerignore`
  exclui legacy/blast portable/genomas; `docs/DOCKER.md` cobre todos
  os fluxos; pip ganhou `--retries 10` no Dockerfile para sobreviver à
  instabilidade do PyPI/Fastly. Imagem final 1.39 GB (→ **1.33 GB** após
  refinamento de 2026-05-29: split runtime/dev + rebuild; ver
  `08-dockerization/SUMMARY.md`).

## Estado dos estágios — todos funcionais

- **Estágio 1 (espécie):** classificador k-mer treinado; rejeita genomas fora
  do conjunto e input curto demais para ser um genoma.
- **Estágio 2 (morfologia/Gram):** lookup determinístico.
- **Estágio 3 (resistência):** detecção de genes AMR + painel R/S por
  antibiótico, com a evidência (genes) exposta.

## Ressalvas honestas

- Estágio 1: 100% em hold-out é otimista (hold-out pequeno; genomas não
  curados para diversidade de cepas). Documentado em `docs/LIMITATIONS.md`.
- Estágio 3: detecta só genes AMR **adquiridos** (não mutação cromossômica),
  em nível de família de gene; "Sensível" = "sem gene adquirido detectado".
- Reprodutibilidade (FECHADA, 2026-05-31): `requirements.txt` PINADO
  (`==`, Opção A) materializado na imagem; `pip freeze` confirma pandas
  2.3.3 (não 3.0.x), numpy 2.4.6, scikit-learn 1.8.0, scipy 1.17.1,
  streamlit 1.58.0 — conjunto validado pelos 140 testes do host. Descoberta
  durável: o `.venv` do host é pip-inconsistente (streamlit 1.31.0 declara
  `numpy<2` mas roda numpy 2.4.6), por isso streamlit foi fixado em 1.58.0
  (aceita numpy 2.x). **2026-05-31:** o `requirements.lock` (56 pkgs, com
  transitivas) foi **plugado no build** como constraints (`-c requirements.lock`
  nas 3 etapas de pip) e validado — rebuild exit 0 re-executando o install
  offline (`Successfully installed … == lock`), `pip freeze` da imagem nova
  **== lock** (Compare-Object vazio), smokes CLI + compose (API/Streamlit
  healthy) OK; imagem 1.35 GB (o lock não inchou). O build ficou bloqueado dias
  por instabilidade de rede (PyPI/Fastly, IncompleteRead); resolvido endurecendo
  o Dockerfile (cache mount + download/install em camadas + `--resume-retries 100`
  + digests pinados) e quando a operadora normalizou a rede. Ver
  `08-dockerization/SUMMARY.md` e `onde_parou.md`.

## Decisões pendentes

Ver `config.md`, item ❌: curadoria de diversidade de genomas. A pendência
"`docs/` de proveniência" foi resolvida na Fase 5; a pendência "lint/format"
foi resolvida no refinamento pós-Fase 7 (ruff em `pyproject.toml`).

---

> Estado atualizado em 2026-05-31 (Fases 0-8 ✅ + `requirements.lock` plugado
> no build e validado). Spec de design:
> `.paul/PLAN-reformulacao-genomica.md`. Não há commits de trabalho — o
> estado é rastreado por estes arquivos PAUL.

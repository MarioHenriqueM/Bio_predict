# Plano de Reformulação — BioPredict AI → Pipeline Genômico de 3 Estágios

> **Proveniência.** Plano gerado em 2026-05-22 por agente de planejamento na
> sessão `e6a52b82`, recuperado dos transcripts após queda de energia que
> interrompeu a sessão no instante exato em que o plano foi entregue — antes
> de ser apresentado e aprovado.
>
> **Decisões já travadas pelo usuário nessa sessão:**
> - Caminho **Genômico** — entrada = sequência/genoma FASTA da cepa.
> - Arquitetura em **3 estágios**: morfologia → parede celular (Gram) → resistência.
> - Estágio 3 prediz resistência por **antibiótico específico** (multi-label).
>
> **Status: AGUARDANDO APROVAÇÃO.** Nada foi executado; nenhum arquivo de
> código ou do PAUL foi modificado. O projeto está no mesmo estado de antes
> da sessão interrompida.

---

Projeto: `C:\Developer\bio_predict_app` | Python 3.12.10 | venv em `.venv` (já existe). Framework PAUL (não-git), tipo educacional/exploratório.

## 0. Estado verificado do ambiente (checado, não inferido)

- `.venv` instalado com: biopython **1.87**, pandas 2.3.3, numpy 2.4.6, scikit-learn **1.8.0**, scipy 1.17.1, fastapi 0.136.1, uvicorn 0.47.0, streamlit **1.31.0**, shap 0.51.0, joblib 1.5.3.
- `Bio.SeqIO` e `Bio.Align.PairwiseAligner` importam OK. `Bio.pairwise2` existe mas está **deprecated** — usar `PairwiseAligner`.
- **`pyyaml` NÃO está instalado. `pytest` NÃO está instalado.** Ambos precisam de `pip install` dentro do `.venv` (permitido pela regra do usuário — não é software de host).
- `matplotlib`/`seaborn` (usados por `tests/stress_test.py`) não aparecem instalados — o stress test atual provavelmente já está quebrado.
- Não é repo git (`fatal: not a git repository`).
- `.pyc` em `__pycache__` foram compilados com **cpython-313**, mas o venv atual é 3.12.10. Os `.pkl` de `ml/` datam de 15/Mar; os de `ml/artifacts/` de 20/Mai. Modelos antigos serão descartados de qualquer forma.

## 1. Validação técnica das decisões de design

### 1.1 Estágio 1 — identificação de espécie por k-mers: VIÁVEL

Classificação alignment-free por frequência de k-mers + classificador sklearn funciona offline e de forma reprodutível. Pontos concretos:

- **k recomendado: k=6 (hexâmeros), não k=4.** Espaço de features = 4^k. k=4 → 256 features, insuficiente para distinguir Enterobacteriaceae próximas (E. coli, Salmonella, Klebsiella têm GC e composição parecidos). k=6 → 4096 features, equilíbrio clássico de "genomic signature". k=8 → 65536, esparso demais para ~6 espécies. **Default k=6, parametrizável em config.**
- **Canonicalização de k-mer obrigatória.** O FASTA tem só uma fita; um genoma tem as duas. Para cada k-mer, contar o menor lexicograficamente entre ele e seu reverso-complemento. Sem isso o vetor de features fica instável. Reduz o espaço efetivo de ~4096 para ~2080 em k=6.
- **Normalização para frequência relativa** — genomas variam de ~2 Mb (Staphylococcus) a ~6 Mb (Pseudomonas); sem normalizar o modelo aprende tamanho de genoma, não composição.
- **Classificador**: para vetor denso de 2-4k dims com poucas amostras, `LogisticRegression` multinomial regularizada tende a generalizar melhor que RandomForest. Treinar ambos e escolher por CV (o `train_classifier.py` atual já tem esse padrão — reaproveitar).
- **Conjunto fechado + rejeição**: usar `predict_proba`; se a probabilidade máxima < limiar (~0.70, calibrar), retornar `"desconhecida / baixa confiança"`. RF/LogReg não extrapolam para classes não vistas — o limiar é heurística, não garantia. Documentar.

**Furos do Estágio 1:**
1. **Poucos genomas/espécie = modelo decora cepas.** Baixar ≥10-20 genomas diversos/espécie; CV estratificada; reservar cepas de teste cego.
2. **Contaminação/plasmídeos** em genomas montados — aceitável no escopo educacional, documentar.
3. **k-mer signature confunde gêneros próximos** — esperar erro E. coli↔Salmonella na matriz de confusão; reportar honestamente.
4. **Memória**: extração é O(tamanho do genoma), rápida; usar `collections.Counter` por genoma e descartar, guardar só o vetor final.

### 1.2 Estágio 3 — detecção de genes AMR sem BLAST: VIÁVEL com ressalvas

A decisão de não depender de BLAST+/AMRFinderPlus é correta dada a restrição. Algoritmo recomendado, em ordem:

**Recomendação primária: k-mer containment (Jaccard contido).**
- Para cada gene AMR de referência (~600-2000 bp), pré-computar o conjunto de k-mers canônicos (k=11-21; k maior = mais específico).
- Para o genoma de query, computar o conjunto de k-mers canônicos uma vez (reutiliza a infra do Estágio 1 com k próprio).
- **Containment** = |k-mers do gene ∩ k-mers do genoma| / |k-mers do gene|. Se ≥ limiar (~0.80), gene **presente**.
- Vantagens: O(N) no tamanho do genoma; robusto a SNPs pontuais (um SNP destrói só ~k k-mers); trivial com `set`. É o princípio de `sourmash`/Mash screen — cientificamente reconhecido.

**Por que não as outras:**
- **Exact substring**: rígido demais. Genes AMR reais têm variantes alélicas; qualquer SNP quebra o match. Inviável de curar todas as variantes à mão.
- **Alinhamento Biopython (`PairwiseAligner`)**: dá identidade %/cobertura corretas, mas é **O(genoma × gene)** por par — minutos a dezenas de minutos por genoma em Python puro. Usar containment como filtro rápido e, opcionalmente, `PairwiseAligner` só na região candidata para confirmar. Isso é a fase OPCIONAL, não a Fundação.
- **Minimizers**: otimização para genomas enormes; desnecessária para genomas bacterianos pequenos. Complexidade não se paga.

**Furos do Estágio 3 (parte mais frágil — leia com atenção):**
1. **Containment não distingue variante alélica nem dá cobertura/identidade.** Diz "presença de algo parecido com a família", não "blaCTX-M-15 com 99.8% identidade". Declarar explicitamente: detecção em nível de **família de gene**, não de alelo.
2. **Não detecta resistência por mutação cromossômica.** Boa parte da resistência real (fluoroquinolona via gyrA/parC; rifampicina via rpoB) é SNP num gene nativo, não gene adquirido. Presença/ausência de gene **não captura isso**. O Estágio 3 só cobre **genes adquiridos** (beta-lactamases, aac/aph, tet, sul, qnr). Isso precisa estar no `<boundaries>` e nos disclaimers — não é furo do algoritmo, é limitação de escopo que precisa ser honesta.
3. **Genótipo→fenótipo não é 1:1.** Gene presente ≠ expresso ≠ resistência clínica. Por isso o desenho de usar um **modelo treinado em pares genótipo+fenótipo** em vez de regra "gene→R" está correto — o modelo aprende a relação estatística. Mas exige dataset real (seção 2.3).
4. **Falsos positivos por k-mer compartilhado** entre genes homólogos. Mitigar com k=15-21 e limiar 0.8+. Testar empiricamente.
5. **Reverse complement** — gene AMR pode estar em qualquer fita; canonicalização obrigatória aqui também.

**Veredito**: design sólido para escopo educacional, **desde que** os disclaimers deixem claro: (a) só genes adquiridos; (b) nível de família de gene; (c) não validado clinicamente.

### 1.3 Outras decisões

- **(1) Entrada FASTA de nucleotídeo**: correto. `Bio.SeqIO.parse(path, "fasta")` lida com multi-FASTA (genoma montado = vários contigs). Validar alfabeto ACGTN, rejeitar proteína.
- **(3) Lookup YAML espécie→(morfologia, Gram)**: correto e trivial, 100% offline na Fundação. Nuance de domínio: para as 6 espécies escolhidas morfologia/Gram são bem definidos; documentar a fonte (Bergey's Manual).
- **(5) Stack**: manter Python 3.12/sklearn/pandas/numpy/streamlit/fastapi. **Adicionar `pyyaml` e `pytest`** (testes são critério de aceite). **Remover `shap`** do escopo imediato e do `requirements.txt` — não há TreeExplainer trivial para modelos multi-label e o estágio 1 não é prioridade de XAI. `scipy` provavelmente pode sair; `matplotlib`/`seaborn` só como dependência opcional de dev.
- **(6) Escopo 6 espécies / 8 antibióticos**: adequado. As 6 sugeridas são todas ESKAPE-relevantes com genomas abundantes no NCBI. Para 8 antibióticos, priorizar os cuja resistência seja majoritariamente por gene adquirido (seção 5.1).
- **(7) Estrutura modular de pacote único**: alinhado ao CLAUDE.md. Detalhada na seção 3.

## 2. Aquisição de dados

> Toda aquisição é FASE POSTERIOR (precisa de internet). A Fundação não baixa nada.

### 2.1 (a) Genomas de referência por espécie — Estágio 1
- **Fonte: NCBI RefSeq / NCBI Datasets.** CLI `datasets` da NCBI baixa por taxon; alternativa sem instalar nada: `Bio.Entrez` (biopython, já instalado) via E-utilities.
- Baixar assemblies de referência/representativos, FASTA genômico (`_genomic.fna.gz`).
- **Volume**: 10-20 genomas/espécie × 6 = 60-120 genomas, ~1-2 MB comprimido cada → **~100-250 MB** total. Gerenciável.
- **Anti-overfit**: cepas diversas, não 15 do mesmo surto. Reservar cepas para teste cego.
- Para a classe "desconhecida": baixar 2-3 genomas de espécies fora do conjunto (Bacillus subtilis, Enterococcus faecalis) só para validar o limiar de rejeição.

### 2.2 (b) Sequências de genes AMR de referência — Estágio 3
- **Fonte: CARD** (`card.mcmaster.ca`) — distribui `card-data.tar.bz2` com sequências nucleotídicas dos genes (`nucleotide_fasta_protein_homolog_model.fasta`) + ontologia ARO. Fonte canônica curada.
- **Alternativa: NCBI Reference Gene Catalog** (do AMRFinderPlus) — disponível como FASTA no FTP do NCBI Pathogen Detection **sem instalar o AMRFinderPlus**.
- **Curadoria**: não usar o CARD inteiro (milhares de genes). Selecionar ~20-40 genes cobrindo os 8 antibióticos.
- **Volume**: 20-40 genes × ~1-2 kb = **< 1 MB**. Trivial.

### 2.3 (c) Dataset de treino do Estágio 3 — genótipo + fenótipo (AST)
**A aquisição mais difícil e o maior risco do projeto.** Precisa de cepas com genoma sequenciado E antibiograma pareados.
- **Fonte: BV-BRC** (`bv-brc.org`, sucessor do PATRIC) — tabela de **AMR phenotypes** ligando genome ID → antibiótico → R/I/S + MIC. Melhor fonte pública de pares genótipo-fenótipo em escala.
- **Secundária: NCBI Pathogen Detection** — isolados com metadados de AST; cobertura variável.
- **Fluxo**: filtrar por espécie no BV-BRC → baixar tabela AMR + genome IDs → baixar genomas → rodar o detector próprio → vetor de presença/ausência → juntar features (presença de genes + espécie one-hot) e labels (R/S por antibiótico) → treinar.
- **Furos críticos**:
  - ≥200-500 cepas/espécie com AST para um modelo honesto. Cada genoma ~5 MB → **alguns GB** se baixar tudo. Começar com 1-2 espécies.
  - **Label esparsa**: nem toda cepa foi testada contra todos os 8 antibióticos → matriz de label com **NaN**. `MultiOutputClassifier` do sklearn **não aceita NaN no y**. **Recomendação revisada: usar um classificador binário por antibiótico** (`dict {antibiótico: modelo}`) em vez de `MultiOutputClassifier` monolítico — mesma interface externa, mas lida com label esparsa naturalmente e cada modelo pode ser avaliado/calibrado isolado. Registrar como decisão em `config.md`.
  - **Definição de label**: AST padroniza em R/I/S. Decidir: tratar Intermediate como S, como R, ou descartar. Decisão de domínio — registrar.
  - **Risco circular**: se as features (genes AMR) forem detectadas pelo mesmo critério que define o fenótipo na fonte, o modelo re-deriva regra conhecida. Mitigar com hold-out honesto e reportar baseline "regra gene→R".

**Conclusão**: (a) e (b) são fáceis; (c) é o gargalo. **Fatiar**: pipeline primeiro com (a)+(b) e dataset (c) pequeno/sintético curado, depois substituir por dados reais do BV-BRC numa fase posterior.

## 3. Estrutura de pacote do projeto reformulado

Pacote único `biopredict`. Um módulo = uma responsabilidade. Orquestrador visível. Dados/regras em pastas dedicadas. Config central.

```
bio_predict_app/
├── .paul/phases/                  # PROJECT, ROADMAP, STATE, config, SPECIAL-FLOWS (atualizados)
├── biopredict/                    # PACOTE DA APLICAÇÃO
│   ├── __init__.py
│   ├── core/
│   │   ├── config.py              # paths, k, limiares, listas de espécies/antibióticos
│   │   ├── logger.py              # logging estruturado (substitui print())
│   │   └── pipeline.py            # GenomicPipeline: orquestra estágios 1→2→3
│   ├── domain/
│   │   └── models.py              # dataclasses + enums (contrato entre estágios)
│   ├── genomics/                  # primitivas de bioinformática (reuso entre estágios)
│   │   ├── fasta_io.py            # parse/validação de FASTA (biopython SeqIO)
│   │   └── kmers.py               # extração + canonicalização (reverse-complement)
│   ├── stage1_species/
│   │   ├── features.py            # genoma → vetor de frequência de k-mers
│   │   ├── identifier.py          # SpeciesIdentifier: prediz + rejeição
│   │   └── train.py               # treino offline (Fase 3)
│   ├── stage2_morphology/
│   │   └── resolver.py            # MorphologyResolver: lê species_traits.yaml
│   ├── stage3_resistance/
│   │   ├── amr_detector.py        # AMRGeneDetector: k-mer containment
│   │   ├── features.py            # hits AMR + espécie → features
│   │   ├── predictor.py           # ResistancePredictor: dict {antibiótico: modelo}
│   │   └── train.py               # treino offline (Fase 4)
│   └── interfaces/                # CLI, API, UI — finas, só chamam o pipeline
│       ├── cli.py
│       ├── api.py                 # FastAPI: POST /analyze
│       └── streamlit_app.py
├── data/
│   ├── reference/
│   │   ├── species_traits.yaml    # ESTÁGIO 2: espécie → (morfologia, Gram)   [Fase 1]
│   │   ├── antibiotics.yaml       # lista canônica de antibióticos            [Fase 1]
│   │   ├── amr_genes.yaml         # metadados gene AMR → antibiótico afetado  [Fase 1]
│   │   └── amr_sequences.fasta    # sequências dos genes AMR (CARD/NCBI) [Fase de dados]
│   ├── genomes/<especie>/*.fna    # genomas de referência estágio 1     [Fase de dados]
│   ├── training/amr_phenotypes.csv# dataset genótipo+fenótipo estágio 3 [Fase de dados]
│   └── samples/*.fasta            # FASTA-toy auto-contidos p/ teste e2e      [Fase 1]
├── models/                        # artefatos .pkl (gitignored)
│   ├── species_classifier.pkl + species_metadata.json
│   └── resistance/                # um .pkl por antibiótico
├── tests/{unit,integration}/
├── docs/                          # disclaimers, proveniência, método
├── requirements.txt
├── pyproject.toml                 # opcional — pacote instalável
├── .gitignore
└── README.md
```

**Notas:**
- `genomics/kmers.py` é compartilhado entre estágio 1 e 3 — daí estar fora dos pacotes de estágio.
- `core/pipeline.py` é o **orquestrador visível**: quem lê `GenomicPipeline.run(fasta_path)` vê os 3 estágios em sequência — coração do padrão do CLAUDE.md.
- Interfaces são **finas**: parsing + chamada ao pipeline + render, zero lógica de domínio.
- `__init__.py` em todo pacote resolve a ausência atual e permite `import biopredict...` sem hack de `sys.path`.

## 4. ROADMAP novo (fases com critério de aceite)

**Fase 0 — Rede de segurança e setup**
`git init` + `.gitignore` (`.venv/`, `__pycache__/`, `*.pkl` grandes, `models/`, `data/genomes/`, `logs/`); commit `chore: snapshot pré-reformulação`; branch `reformulacao-genomica`; `pip install pyyaml pytest` no `.venv`.
**Aceite:** `git log` mostra o snapshot; branch criada; `python -c "import yaml, pytest"` OK.

**Fase 1 — Fundação** *(detalhada na seção 5)*
Nova estrutura, domínio, esqueleto dos 3 estágios, orquestrador, dados curados offline. Sem downloads.
**Aceite:** `python -m biopredict.interfaces.cli data/samples/<toy>.fasta` roda ponta-a-ponta; estágio 1 e 3 retornam placeholder honesto; estágio 2 resolve espécie→(morfologia,Gram) de verdade; `pytest tests/unit` passa; nenhum import depende de `sys.path` hack; disclaimer presente na saída.

**Fase 2 — Estágio 2 completo + interfaces base**
`species_traits.yaml` cobrindo as 6 espécies com fonte citada; CLI, API (`POST /analyze`) e Streamlit funcionando com disclaimer.
**Aceite:** as 3 interfaces sobem e respondem; teste de integração do estágio 2 passa para as 6 espécies.

**Fase 3 — Dados + Estágio 1 (identificação de espécie)**
Script de download de genomas (`Bio.Entrez`/NCBI `datasets`); `stage1_species/train.py` com k-mers canônicos, comparação por CV, persistência + metadata; calibração do limiar de rejeição.
**Aceite:** acurácia em hold-out de cepas não vistas ≥ limiar a definir em `config.md` (sugestão ≥85% top-1); genoma fora do conjunto → "desconhecida"; matriz de confusão reportada e comentada.

**Fase 4 — Dados + Estágio 3 (resistência AMR)**
Download do banco AMR (CARD/NCBI) → curadoria ~20-40 genes; `amr_detector.py` com containment; download do dataset genótipo+fenótipo (BV-BRC); `stage3_resistance/train.py` com um classificador binário por antibiótico.
**Aceite:** detector encontra genes plantados num genoma de teste; cada antibiótico tem modelo com precision/recall/F1 + baseline "gene→R"; predição multi-label sai como lista nomeada R/S.

**Fase 5 — Qualidade, validação e disclaimers**
Cobertura de teste das camadas críticas; métricas além de acurácia; disclaimers revisados (educacional / só genes adquiridos / nível de família de gene / não validado clinicamente); `docs/` com proveniência.
**Aceite:** `pytest` verde; `docs/` documenta limitações e fontes; toda interface mostra disclaimer.

**Fase 6 — Refinamento opcional (a decidir)**
Integração opcional BLAST+/AMRFinderPlus (requer aprovação para instalar no host); confirmação de hits por `PairwiseAligner`; detecção de mutação cromossômica (gyrA/parC/rpoB — muda o método); dockerização/deploy.

**Backlog**: versionamento de modelos; tratamento de "Intermediate"; reconsiderar `MultiOutputClassifier` se a label deixar de ser esparsa.

## 5. Detalhamento da Fase 1 — Fundação (execução imediata, sem internet)

### 5.1 Arquivos de dados curados (conhecimento, dá pra fazer já)

**`data/reference/species_traits.yaml`** — Estágio 2, lookup determinístico:
```yaml
# Fonte: Bergey's Manual of Systematics of Archaea and Bacteria.
species:
  "Escherichia coli":        { morphology: "Bacilo",      gram: "Gram-negativa" }
  "Klebsiella pneumoniae":   { morphology: "Bacilo",      gram: "Gram-negativa" }
  "Staphylococcus aureus":   { morphology: "Coco",        gram: "Gram-positiva" }
  "Pseudomonas aeruginosa":  { morphology: "Bacilo",      gram: "Gram-negativa" }
  "Acinetobacter baumannii": { morphology: "Cocobacilo",  gram: "Gram-negativa" }
  "Salmonella enterica":     { morphology: "Bacilo",      gram: "Gram-negativa" }
```
(Nota de domínio: A. baumannii é classicamente cocobacilo — manter esse valor, é o tecnicamente correto.)

**`data/reference/antibiotics.yaml`** — ~8 antibióticos, priorizando resistência por gene adquirido:
```yaml
antibiotics:
  - { name: "Ampicilina",                 class: "Beta-lactâmico (penicilina)" }
  - { name: "Amoxicilina-clavulanato",    class: "Beta-lactâmico + inibidor" }
  - { name: "Ceftriaxona",                class: "Cefalosporina 3a geração" }
  - { name: "Meropenem",                  class: "Carbapenêmico" }
  - { name: "Gentamicina",                class: "Aminoglicosídeo" }
  - { name: "Ciprofloxacino",             class: "Fluoroquinolona" }  # ressalva: tb por mutação
  - { name: "Sulfametoxazol-trimetoprim", class: "Sulfonamida + diaminopirimidina" }
  - { name: "Tetraciclina",               class: "Tetraciclina" }
```

**`data/reference/amr_genes.yaml`** — mapa gene→antibiótico (sequências vêm na Fase 4):
```yaml
genes:
  blaTEM:   { affects: ["Ampicilina", "Amoxicilina-clavulanato"], mechanism: "Beta-lactamase" }
  blaCTX-M: { affects: ["Ceftriaxona", "Ampicilina"], mechanism: "Beta-lactamase espectro estendido" }
  blaKPC:   { affects: ["Meropenem", "Ceftriaxona"], mechanism: "Carbapenemase" }
  blaNDM:   { affects: ["Meropenem", "Ceftriaxona"], mechanism: "Metalo-beta-lactamase" }
  aac6:     { affects: ["Gentamicina"], mechanism: "Aminoglicosídeo acetiltransferase" }
  qnrS:     { affects: ["Ciprofloxacino"], mechanism: "Proteção da girase (gene adquirido)" }
  sul1:     { affects: ["Sulfametoxazol-trimetoprim"], mechanism: "Di-hidropteroato sintase resistente" }
  tetA:     { affects: ["Tetraciclina"], mechanism: "Bomba de efluxo" }
```

**`data/samples/*.fasta`** — 2-3 FASTA-toy curtos e sintéticos para teste end-to-end sem download. Não precisam ser genomas reais — sequências curtas com cabeçalho FASTA válido e alfabeto ACGT, suficientes para o pipeline percorrer os 3 estágios.

### 5.2 Modelo de domínio — `biopredict/domain/models.py`
Substitui `src/models/bacteria.py` e `metabolism.py`. Enums: `Morphology` (COCCUS, BACILLUS, COCCOBACILLUS, SPIRILLUM, VIBRIO), `GramStain` (POSITIVE, NEGATIVE, UNKNOWN), `Phenotype` (RESISTANT, SUSCEPTIBLE, UNKNOWN). Dataclasses: `GenomeInput` (source_path, n_contigs, total_length, sequences), `SpeciesCall` (species, confidence, is_confident), `MorphologyCall` (morphology, gram, source), `AMRGeneHit` (gene_family, containment, affects), `ResistanceCall` (antibiotic, phenotype, probability), `PipelineResult` (agrega tudo + disclaimer + warnings). Validação em `__post_init__` onde fizer sentido (ex.: confidence em [0,1]).

### 5.3 Camada genomics
- **`fasta_io.py`**: `load_genome(path) -> GenomeInput` via `Bio.SeqIO.parse`. Valida: arquivo existe, ≥1 registro, alfabeto ⊆ {A,C,G,T,N} (rejeita proteína), reporta n_contigs e total_length.
- **`kmers.py`**: `reverse_complement`, `canonical_kmer` (min entre k-mer e seu RC), `kmer_counts(seq, k)`, `kmer_set(seq, k)` (para containment), `kmer_frequency_vector(seq, k, vocabulary)` (normalizado, vocabulário fixo p/ ordem estável). Camada **mais testável** — alvo prioritário de unit test.

### 5.4 Esqueleto dos 3 estágios
- **Estágio 1** (`stage1_species/`): `features.py` (`genome_to_feature_vector`), `identifier.py` (`SpeciesIdentifier` — `__init__` tenta carregar `models/species_classifier.pkl`, se ausente `self.model=None`; `identify()` retorna `SpeciesCall(None, 0.0, False)` + warning "classificador não treinado — execute stage1.train"). **Falha honesta, não silenciosa.** `train.py` com assinatura/docstring (corpo na Fase 3).
- **Estágio 2** (`stage2_morphology/resolver.py`): **fica 100% funcional na Fundação.** `MorphologyResolver` carrega `species_traits.yaml`; `resolve(species)` faz lookup; espécie `None`/desconhecida → `MorphologyCall(UNKNOWN, UNKNOWN)` + warning.
- **Estágio 3** (`stage3_resistance/`): `amr_detector.py` (`AMRGeneDetector` — sem banco retorna `[]` + warning), `features.py` (esqueleto `hits_to_features`), `predictor.py` (`ResistancePredictor` — sem modelos retorna `ResistanceCall(UNKNOWN)` por antibiótico do YAML + warning), `train.py` (corpo na Fase 4).

### 5.5 Orquestrador — `biopredict/core/pipeline.py`
```python
class GenomicPipeline:
    def __init__(self, config): ...                       # instancia os 3 estágios
    def run(self, fasta_path) -> PipelineResult:
        genome  = load_genome(fasta_path)                  # genomics
        species = self.identifier.identify(genome)         # ESTÁGIO 1
        morph   = self.resolver.resolve(species.species)   # ESTÁGIO 2
        hits    = self.detector.detect(genome)             # ESTÁGIO 3a
        resist  = self.predictor.predict(hits, species.species)  # ESTÁGIO 3b
        return PipelineResult(species, morph, hits, resist,
                              disclaimer=DISCLAIMER, warnings=[...])
```
Os 3 estágios visíveis em sequência num só método — o padrão "quem lê o orquestrador entende o fluxo inteiro" do CLAUDE.md.

### 5.6 Config e logger — `biopredict/core/`
- `config.py`: dataclass `Config` com paths absolutos via `Path(__file__)` (resolve o gotcha de caminho relativo do `main.py` atual), `KMER_SIZE_SPECIES=6`, `KMER_SIZE_AMR=15`, `SPECIES_CONFIDENCE_THRESHOLD=0.70`, `AMR_CONTAINMENT_THRESHOLD=0.80`, listas de espécies/antibióticos, paths dos YAMLs. Lê `.env` se houver.
- `logger.py`: `get_logger(name)` com logging estruturado — substitui `print()`.

### 5.7 Interface mínima — `biopredict/interfaces/cli.py`
CLI recebe path de FASTA como argumento, instancia `GenomicPipeline`, chama `.run()`, imprime `PipelineResult` formatado **com disclaimer**. `api.py` e `streamlit_app.py` ficam como esqueleto mínimo na Fundação, completados na Fase 2.

### 5.8 Atualização dos arquivos PAUL
- **`paul.json`**: `current_position` → `{phase: "Fase 1 — Fundação", ...}`; `loop_position` conforme etapa.
- **`PROJECT.md`**: reescrever Objetivo (pipeline genômico de 3 estágios a partir de FASTA), Escopo (dentro: 6 espécies, 8 antibióticos, genes AMR adquiridos; fora: mutação cromossômica, validação clínica, alelo-específico), Critério de sucesso.
- **`ROADMAP.md`**: substituir integralmente pelas Fases 0-6.
- **`config.md`**: novas decisões — k=6 espécie / k=15 AMR; LogReg vs RF por CV; **classificador por antibiótico em vez de MultiOutputClassifier** (justificativa: label esparsa); containment de k-mer para AMR; SHAP removido; pyyaml+pytest adicionados. ❌ pendentes: limiar de acurácia do estágio 1, tratamento de "Intermediate", fontes de dados finais.
- **`STATE.md`**: registrar a reformulação, o snapshot git, Current Position = início Fase 1.
- **`SPECIAL-FLOWS.md`**: nova ordem de execução (treinar estágio 1 e 3 offline antes de predizer; estágio 2 funciona sem treino); gotcha de label esparsa; disclaimer obrigatório atualizado (incluir "só genes adquiridos").

### 5.9 `<boundaries>` sugeridos para o PLAN da Fundação
- **Cria** estrutura `biopredict/`, `data/reference/`, `data/samples/`, `tests/`, `models/` (vazio); os YAMLs e os FASTA-toy.
- **NÃO baixa** nada da internet. **NÃO treina** modelo real. **NÃO instala** software de host (`pip install pyyaml pytest` já coberto na Fase 0).
- Estágios 1 e 3 entregam **placeholder honesto**. Estágio 2 entregue **completo e funcional**.
- Código atual arquivado (seção 6), não deletado. `requirements.txt` atualizado; `analise.ipynb` fora de escopo.

## 6. Código atual: arquivar / adaptar / remover

Como a Fase 0 cria snapshot git, "remover" preserva tudo no histórico. Recomendo mover o legado para `legacy/` na branch de reformulação em vez de `git rm` direto — facilita consulta.

| Arquivo atual | Destino | Motivo |
|---|---|---|
| `data/mp.py` | **Arquivar** | Gerador de dataset sintético — premissa cientificamente inválida. |
| `data/training_data.csv` | **Arquivar** | Dataset sintético circular. Substituído por dados reais (Fase 4). |
| `data/bacteria_db.json` | **Arquivar** | Schema antigo (features bioquímicas). Entrada nova é FASTA. |
| `ml/train.py` | **Arquivar** | Treina resistência binária com features inválidas. |
| `ml/predictor.py` | **Arquivar (consultar)** | Tem o bug do `self.explainer`. O padrão de carregar `.pkl` com path por `__file__` é bom — reaproveitar a ideia, não o arquivo. |
| `ml/classifier.py` + `ml/train_classifier.py` | **Arquivar** | Órfãos; preveem Gram/Shape de temp/pH/GC — a premissa inválida. **Mas** o padrão de comparar candidatos por CV estratificada em `train_classifier.py` é bom — reaproveitar como referência no `stage1_species/train.py`. |
| `ml/artifacts/*.pkl`, `ml/*.pkl` | **Remover** (após snapshot) | Modelos treinados em dados inválidos. `resistance_model.pkl` tem 13 MB. |
| `src/models/bacteria.py` | **Adaptar → arquivar** | `GramType`/`BacterialShape` têm valor de domínio — portar conceito para `domain/models.py`. A dataclass `Bacteria` (temp/pH/GC) não serve. |
| `src/models/metabolism.py` | **Remover** | Órfão, nunca usado. |
| `src/services/analyzer.py` | **Arquivar** | `BioAnalyzer` é análise bioquímica, sem entrada no fluxo genômico (sem temp/pH). Feature opcional futura — arquivar, não destruir. |
| `src/services/bio_utils.py` | **Remover** | Vazio. |
| `src/utils/data_loader.py` | **Arquivar** | Carrega schema JSON antigo. Substituído por `genomics/fasta_io.py`. |
| `src/api/routes.py` | **Remover** | Vazio. Substituído por `interfaces/api.py`. |
| `src/main.py` | **Arquivar** | Bug de indentação (linhas 39-47 fora do loop). Substituído por `interfaces/cli.py`. |
| `src/app.py` | **Adaptar → arquivar** | Layout Streamlit reaproveitável — portar padrões de UI, mas inputs mudam (upload de FASTA, não sliders). |
| `config/constants.py` | **Adaptar** | `BioConstants` perde sentido sem features bioquímicas. `ModelSettings` (RANDOM_SEED, TEST_SIZE) é útil — portar para `core/config.py`. |
| `tests/stress_test.py` | **Arquivar** | Testa o predictor antigo; depende de matplotlib/seaborn (provavelmente já quebrado). |
| `analise.ipynb` | **Decidir depois** | 188 KB, conteúdo não inspecionado. Arquivar até decidir. |
| `requirements.txt` | **Reescrever** | Tirar `shap`; avaliar tirar `scipy`. Adicionar `pyyaml`, `pytest`. Fixar versões. |
| `.venv/`, `.vscode/`, `.claude/` | **Manter** | Ambiente; não tocar. |

**Resumo**: quase nada do código atual sobrevive como está — a premissa (features bioquímicas → Gram/resistência) é o que está sendo descartado. Reaproveitam-se **padrões** (path absoluto por `__file__`, comparação de modelos por CV, layout Streamlit, enums de domínio), não arquivos.

## 7. Riscos principais e pontos fracos

| # | Risco | Severidade | Mitigação |
|---|---|---|---|
| R1 | Estágio 3 não cobre resistência por mutação cromossômica (gyrA/parC/rpoB). | Alta | Escopo explícito em `<boundaries>` e disclaimer "só genes adquiridos". Escolher antibióticos cuja resistência seja majoritariamente por gene adquirido. Mutação = Fase 6. |
| R2 | Dataset genótipo+fenótipo (BV-BRC) é o gargalo: esparso, desbalanceado, label NaN, volume grande. | Alta | Classificador por antibiótico (não MultiOutput). Fatiar: pipeline primeiro com dataset toy, dados reais depois. Reportar baseline e balanceamento. |
| R3 | k-mer signature confunde Enterobacteriaceae próximas (E. coli↔Salmonella↔Klebsiella). | Média | k=6 + canonicalização; ≥10-20 genomas diversos/espécie; matriz de confusão honesta; limiar de rejeição. |
| R4 | Containment ≠ identidade/cobertura — detecta família de gene, não alelo. | Média | Disclaimer "nível de família de gene". Confirmação por `PairwiseAligner` como Fase 6. |
| R5 | Poucos genomas → modelo decora cepas (o mesmo erro conceitual do projeto antigo, outra roupagem). | Média | Hold-out de cepas não vistas, não só split aleatório. CV por cepa. Métricas honestas. |
| R6 | Limiar de rejeição "desconhecida" é heurístico — `predict_proba` pode dar alta confiança a genoma fora do conjunto. | Média | Calibrar com genomas fora do conjunto; documentar; considerar score de novidade (distância ao centróide de k-mers) como complemento. |
| R7 | Reformulação destrutiva sem git — perda de código. | Alta (mitigável) | Fase 0 obrigatória: `git init` + snapshot ANTES de qualquer mudança. Legado em `legacy/`. |
| R8 | `pyyaml`/`pytest` ausentes quebram a Fundação. | Baixa | Fase 0 instala no `.venv` (permitido). |
| R9 | Custo de alinhamento se alguém tentar `PairwiseAligner` genoma×genes. | Baixa | Containment é o caminho primário; alinhamento só em região candidata, fase opcional. |
| R10 | Genótipo→fenótipo não é determinístico (expressão, regulação). | Inerente | Por isso se usa modelo treinado em fenótipo real, não regra. Disclaimer. |
| R11 | Encoding Windows — acentos em YAML/saída. | Baixa | `encoding="utf-8"` explícito em toda I/O. |
| R12 | `.pyc` cpython-313 vs venv 3.12 — caches obsoletos. | Trivial | `.gitignore` cobre `__pycache__`; limpar caches na Fase 0. |

**Ponto fraco conceitual mais honesto**: mesmo bem executado, este pipeline é uma **demonstração educacional**. Identificação por k-mer é inferior a MLST/ANI; detecção de AMR sem alinhamento é inferior ao AMRFinderPlus; predição de fenótipo a partir de presença de gene ignora mutações e regulação. O valor do projeto é **pedagógico e arquitetural** (pipeline limpo, modular, reproduzível, honesto sobre limites) — não competir com ferramentas de produção. Os disclaimers precisam vender isso como feature, não esconder como bug.

## 8. Verificação e teste end-to-end

**Testes unitários (`tests/unit/`, pytest):**
- `kmers.py` (prioritário): `reverse_complement("ACGT")=="ACGT"`; `canonical_kmer` igual para k-mer e seu RC; soma do vetor normalizado ≈ 1.0; dimensão = tamanho do vocabulário.
- `fasta_io.py`: carrega multi-FASTA-toy (n_contigs, total_length); rejeita FASTA de proteína; erro claro em arquivo inexistente.
- `resolver.py`: as 6 espécies retornam `(morphology, gram)` correto; espécie desconhecida/`None` → `UNKNOWN` + warning.
- `amr_detector.py` (Fase 4): genoma-toy com gene plantado → containment do gene certo ≥ limiar; gene ausente abaixo.

**Teste de integração (`tests/integration/`):**
- `test_pipeline_end_to_end`: `GenomicPipeline.run(data/samples/<toy>.fasta)` retorna `PipelineResult` bem-formado, com `disclaimer` não-vazio, sem exceção — mesmo com estágios 1 e 3 em placeholder.
- Pós-Fase 3: genoma E. coli conhecido → `SpeciesCall.species == "Escherichia coli"`; genoma fora do conjunto → `is_confident == False`.
- Pós-Fase 4: genoma com gene AMR conhecido → `AMRGeneHit` correspondente presente; `ResistanceCall` do antibiótico afetado conforme o modelo.

**Verificação manual por interface:**
- CLI: `python -m biopredict.interfaces.cli data/samples/<toy>.fasta` → espécie, morfologia+Gram, hits AMR, resistência por antibiótico, disclaimer visível.
- API: `uvicorn biopredict.interfaces.api:app --port 8000`, `POST /analyze` com upload de FASTA → JSON do `PipelineResult`.
- Streamlit: `streamlit run biopredict/interfaces/streamlit_app.py` → upload de FASTA, resultado renderizado, disclaimer no rodapé.

**Verificação científica (honestidade):**
- Estágio 1: rodar com cepas que não entraram no treino — não só split aleatório. Reportar acurácia top-1, matriz de confusão, comentar erros esperados (Enterobacteriaceae).
- Estágio 3: para cada antibiótico, comparar o modelo contra a baseline "regra gene→R". Se não bate a baseline, é sinal de problema. Reportar precision/recall/F1 + suporte por antibiótico.
- Reprodutibilidade: `random_state` fixo via `Config`; versões em `requirements.txt`; `docs/` registra proveniência (assemblies RefSeq, versão do CARD, snapshot BV-BRC).

**Critério de aceite global da reformulação**: pipeline reproduzível FASTA→resultado sem erro; estágio 2 100% funcional; estágios 1 e 3 com modelos reais e métricas honestas; `pytest` verde; disclaimers em todas as interfaces deixando claras as 3 limitações (educacional / só genes adquiridos / nível de família de gene); `docs/` com proveniência.

---

## Pontos onde o agente de planejamento divergiu / refinou o desenho

1. **k=4 → k=6** para o estágio 1 (k=4 não distingue Enterobacteriaceae próximas).
2. **`MultiOutputClassifier` → um classificador binário por antibiótico** — a label de AST é esparsa (NaN); `MultiOutputClassifier` do sklearn não aceita NaN no `y`. A interface externa (lista nomeada R/S) fica idêntica.
3. **Canonicalização de k-mer (reverse-complement)** é obrigatória em ambos os estágios — não estava explícita no desenho e é a causa #1 de bug silencioso nessa abordagem.
4. **Limitação dura do estágio 3**: só captura resistência por **gene adquirido**, não por mutação cromossômica. Isso precisa virar `<boundary>` e disclaimer, não ficar implícito.
5. **`pytest` também precisa de `pip install`** (não só `pyyaml`) — testes são critério de aceite de fase.
6. **`Bio.pairwise2` está deprecated** no biopython 1.87 — se a fase opcional de alinhamento acontecer, usar `Bio.Align.PairwiseAligner`.

## Arquivos críticos para a implementação

A criar na reformulação (o projeto atual não tem equivalentes funcionais):
- `biopredict/core/pipeline.py` — orquestrador dos 3 estágios; coração da arquitetura.
- `biopredict/genomics/kmers.py` — primitivas de k-mer canônico reusadas por estágio 1 e 3; camada mais crítica e mais testável.
- `biopredict/domain/models.py` — modelo de domínio que define o contrato entre todos os estágios.
- `biopredict/stage3_resistance/amr_detector.py` — detecção de genes AMR por containment; parte mais frágil e de maior risco.
- `.paul/phases/ROADMAP.md` — substituído integralmente; contrato de fases que guia a execução PAUL.

Arquivos atuais de referência para a migração:
- `ml/train_classifier.py` — padrão de comparação de modelos por CV estratificada a reaproveitar no estágio 1.
- `.paul/phases/config.md` — registro de decisões arquiteturais a atualizar.

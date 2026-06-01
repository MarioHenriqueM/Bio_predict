# config.md — Decisões arquiteturais

Reformulação genômica de 2026-05-22. Cada decisão tem estado
(✅ decidido / ❌ pendente) e justificativa.

---

## ✅ Abordagem — pipeline genômico a partir de FASTA

Entrada = genoma FASTA. Caminho escolhido pelo usuário priorizando
**confiabilidade**: o genoma carrega o sinal causal da resistência (genes
AMR). A abordagem tabular anterior (temp/pH/GC) foi descartada — dataset
sintético circular, cientificamente inválida.

## ✅ Linguagem e versão

Python 3.12 (testado em 3.12.10). Versões mínimas em `requirements.txt`;
pytest configurado em `pyproject.toml`.

## ✅ Estágio 1 — identificação de espécie

k-mers canônicos, k=6 (`KMER_SIZE_SPECIES`). Vetor de frequência relativa;
canonicalização por reverso-complemento obrigatória. Conjunto fechado de 6
espécies + rejeição por limiar.

**Treinado na Fase 3:** 90 genomas RefSeq (15/espécie). LogReg venceu o
RandomForest por CV (ambos ~1.0). Acurácia 100% em hold-out de 18 genomas;
limiar de rejeição calibrado em **0.97** (vive no metadata do modelo;
`SPECIES_CONFIDENCE_THRESHOLD = 0.70` é o fallback). Ressalva honesta: o
hold-out tem só 18 genomas e os 15/espécie foram os top-RefSeq, não curados
para diversidade — 100% é otimista.

**Salvaguarda (Fase 4):** genomas menores que `min_genome_length` (500 kb)
são reportados como não identificados sem rodar o modelo — o LogReg é
super-confiante para input fora da distribuição (risco R6); a salvaguarda
evita falso positivo em sequências curtas demais para serem um genoma.

## ✅ Estágio 2 — morfologia e Gram

Lookup determinístico (`species_traits.yaml`), sem ML. Funcional desde a
Fundação.

## ✅ Estágio 3 — detecção AMR e predição de resistência

**3a — detecção:** genes AMR adquiridos por k-mer containment (k=15,
`KMER_SIZE_AMR`; limiar `AMR_CONTAINMENT_THRESHOLD = 0.80`), sem dependência
de BLAST. Banco de referência: 182 sequências do NCBI AMRFinderPlus, cobrindo
as 8 famílias de `amr_genes.yaml`.

**3b — predição (decisão da Fase 4): regra de conhecimento, não ML.** Um gene
detectado que afeta o antibiótico → Resistente; nenhum → Sensível. A relação
gene→antibiótico vem de `amr_genes.yaml`. Razão: é o que as ferramentas de
produção (ResFinder, AMRFinderPlus) fazem — transparente e confiável; um ML
treinado em "presença de gene" tenderia a só re-aprender a regra
(circularidade), repetindo o erro da abordagem tabular descartada. Isto
reverte a decisão inicial de "classificador binário por antibiótico".

## ✅ Resistência — painel multi-antibiótico

Saída = lista nomeada R/S por antibiótico, cada veredito com a evidência (os
genes que o sustentam) exposta.

## ✅ Usuário-alvo e tom

Ferramenta de apoio para **biólogos** (pesquisa/laboratório), não decisão
clínica nem público leigo. Saída transparente — cada veredito com a evidência.
Disclaimer: apoio in silico, não substitui antibiograma.

## ✅ Fontes de dados

Bases públicas abertas: NCBI RefSeq (genomas, estágio 1) e NCBI AMRFinderPlus
(sequências de genes AMR, estágio 3). O BV-BRC (genótipo-fenótipo) não foi
usado — o estágio 3b é por regra, não ML.

## ✅ Stack

biopython, scikit-learn, joblib, pyyaml, requests, FastAPI, Streamlit,
python-multipart. **SHAP removido.** pytest + httpx para teste.

## ✅ Persistência de modelo

joblib `.pkl` em `models/` (gitignored). Estágio 1: `species_classifier.pkl`
+ `species_metadata.json`. O estágio 3 não tem modelo (é regra).

## ✅ Versionamento

Git apenas como rede de segurança (snapshot pré-reformulação em `master`;
trabalho na branch `reformulacao-genomica`). **Não se fazem commits de
trabalho** (decisão do usuário) — o estado é rastreado pelos arquivos PAUL.

## ❌ Pendentes

- Curadoria de diversidade dos genomas do estágio 1 — mais genomas e cepas
  comprovadamente diversas reduziriam o otimismo do 100% (Fase 8+).

## ✅ Resolvidos na Fase 5

- Proveniência das fontes documentada em `docs/SOURCES.md`; limitações por
  estágio em `docs/LIMITATIONS.md`; método técnico em `docs/METHOD.md`.

## ✅ Resolvidos no refinamento pós-Fase 7

- **Lint/format** — `ruff` (substitui black + flake8 + isort + pyupgrade)
  adicionado em `pyproject.toml` com config conservadora (E, W, F, I, UP, B);
  18 issues corrigidos (15 auto, 3 manuais: B017 em `test_config` →
  `FrozenInstanceError` explícito; B904 em `api.py` → `raise ... from exc`;
  B905 em `mutation_detector` → `zip(..., strict=True)`); 26 arquivos
  reformatados cosmeticamente. `ruff check` clean, 140 testes verdes.

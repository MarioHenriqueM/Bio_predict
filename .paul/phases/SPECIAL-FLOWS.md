# SPECIAL-FLOWS — BioPredict AI

Fluxos não-padrão, convenções e gotchas do pipeline genômico.

---

## Ordem de execução do pipeline

O pipeline genômico (`biopredict/core/pipeline.py`) roda offline. Para
predição completa, os estágios 1 e 3 precisam de modelos/dados treinados:

```
python -m biopredict.interfaces.cli data/samples/toy_single_contig.fasta
```

- **Estágio 1:** precisa de `models/species_classifier.pkl` (Fase 3).
- **Estágio 3:** precisa de `data/reference/amr_sequences.fasta` e de
  `models/resistance/*.pkl` (Fase 4).
- **Estágio 2:** funciona sem treino (lookup determinístico).
- Sem os modelos, os estágios 1 e 3 emitem **aviso explícito** e o pipeline
  segue — não há falha silenciosa.

## Falha honesta — convenção

Um estágio sem modelo/dado treinado NUNCA finge um resultado: devolve um call
"desconhecido"/"indeterminado" e acumula um warning em
`PipelineResult.warnings`. É o contraponto deliberado ao bug do preditor
legado (que fazia fallback silencioso para 0.0).

## k-mer canônico — gotcha crítico

Todo k-mer é canonicalizado (o menor entre ele e o reverso-complemento) em
`biopredict/genomics/kmers.py`. Pular isso é a causa nº 1 de bug silencioso —
o vetor de features fica instável conforme a fita sequenciada. Vale para os
estágios 1 e 3.

## Encoding — Windows

`cli.py` e `logger.py` fazem `reconfigure(encoding="utf-8")` em stdout/stderr.
Toda I/O de arquivo usa `encoding="utf-8"` explícito. Os FASTA-toy mantêm
headers em ASCII.

## Disclaimer — obrigatório

Toda interface (CLI/API/UI) que mostre predição deve exibir o
`biopredict/core/config.py::DISCLAIMER`: apoio in silico, só genes AMR
adquiridos, nível de família de gene, não substitui antibiograma de bancada.

## Testes

`pytest` — config em `pyproject.toml` (`pythonpath = ["."]`,
`testpaths = ["tests"]`). Não coleta `legacy/`. Camada prioritária de
cobertura: `genomics/kmers.py`.

## Convenção PAUL — quando atualizar STATE.md

- ✅ Ao concluir uma fase do ROADMAP.
- ✅ Ao descobrir algo que muda prioridades.
- ❌ Não a cada edição — STATE.md é "onde paramos", não log de mudanças.

Não se fazem commits de trabalho neste projeto (ver `config.md`); o estado
vive nos arquivos PAUL.

## Interfaces — portas (Fase 2)

- API FastAPI: `uvicorn biopredict.interfaces.api:app --port 8000`.
- Streamlit: `streamlit run biopredict/interfaces/streamlit_app.py` (8501).
- Usar portas diferentes para não colidir em desenvolvimento.

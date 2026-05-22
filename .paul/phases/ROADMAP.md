# ROADMAP — BioPredict AI

Fases em ordem cronológica, com status e critérios de aceite.
Status: ✅ feito | 🟡 em andamento | ⏳ planejado | ❌ a definir

---

## Fase 0 — Bootstrap ✅ (concluído)

**Objetivo:** estrutura modular do projeto + dependências.

- ✅ Layout `src/` (api, models, services, utils) + `ml/` + `data/`
  + `config/` + `tests/`.
- ✅ `requirements.txt` com biopython, pandas, sklearn, fastapi,
  streamlit, shap.
- ✅ Modelo de domínio: `Bacteria`, `GramType`, `BacterialShape`
  com validação em `__post_init__`.
- ✅ Loader de dados (`DataLoader.load_from_json`).

---

## Fase 1 — Pipeline ML básico ✅ (concluído)

**Objetivo:** treinar e servir modelo de classificação binária.

- ✅ Script de treino (`ml/train.py`) com RandomForest.
- ✅ Split treino/teste 80/20 com `random_state=42`.
- ✅ Persistência do modelo (`resistance_model.pkl`) e colunas
  (`model_columns.pkl`) via joblib.
- ✅ Predictor (`ml/predictor.py`) com `predict_probability`.
- ✅ Dataset inicial em `data/training_data.csv`.

**Aceite:** rodar `ml/train.py` produz modelo e métricas (acurácia,
matriz de confusão, classification report). ✅

---

## Fase 2 — Interfaces ✅ (parcialmente concluído)

**Objetivo:** expor o modelo via CLI e Streamlit.

- ✅ CLI (`src/main.py`) — análise em lote do `bacteria_db.json`.
- ✅ Streamlit (`src/app.py`) — entrada manual + visualização.
- ⏳ FastAPI (`src/api/routes.py`) — **arquivo vazio**, implementação
  pendente.

**Aceite:** Streamlit roda local; API REST responde a POST com bactéria
e devolve `{prob, explanation}`.

---

## Fase 3 — Explicabilidade (XAI) 🟡 (em andamento, com bug)

**Objetivo:** explicar **por que** cada predição deu o valor que deu,
não só importância global do modelo.

- ✅ `predict_with_explanation` — usa feature importance global
  (aproximação grosseira).
- 🟡 `predict_with_xai` — **bug**: usa `self.explainer` que nunca
  é instanciado no `__init__`. Precisa criar `shap.TreeExplainer(self.model)`.
- ⏳ Renderização do SHAP na UI Streamlit (waterfall ou force plot).
- ⏳ Integração da explicação no payload da API.

**Aceite:** dado uma bactéria, sistema retorna probabilidade + top-3
features que mais empurraram a predição em qual direção.

---

## Fase 4 — Qualidade e validação ⏳ (planejado)

**Objetivo:** garantir que o sistema não está fazendo bobagem.

- ⏳ Cobrir `BioAnalyzer`, `ResistancePredictor`, `Bacteria` com
  testes unitários.
- ⏳ Teste de integração: train → predict ponta-a-ponta.
- ⏳ Validação de entrada na API (Pydantic schemas).
- ⏳ Métricas além de acurácia: precision/recall/F1 por classe, ROC AUC.
- ⏳ Análise de balanceamento de classes no dataset.
- ⏳ Stress test (`tests/stress_test.py` existe — revisar e expandir).

**Aceite:** `pytest` passa; relatório mostra que modelo está calibrado
e dataset não está enviesado.

---

## Fase 5 — Refinamento de dataset ❌ (a decidir)

**Objetivo:** decidir destino do dataset atual.

- ❌ Documentar **origem** do `training_data.csv` (sintético? real?
  derivado de paper?).
- ❌ Avaliar se vale buscar dataset público real (NCBI, CARD, NDARO).
- ❌ Definir critério ético: o sistema vai pra uso educacional
  apenas ou claim científico mais forte?

---

## Fase 6 — Deploy ⏳ (planejado)

**Objetivo:** sistema acessível além do desktop.

- ⏳ Dockerfile + docker-compose.
- ⏳ Streamlit Cloud ou container deployment.
- ⏳ Endpoint FastAPI hospedado.
- ⏳ Disclaimers científicos e de uso em todas as interfaces.

---

## Backlog técnico (sem fase)

- `train_classifier.py` existe em paralelo a `train.py` — investigar
  diferença, consolidar ou documentar.
- `metabolism.py` em `src/models/` — uso não claro, mapear.
- `data/mp.py` — script avulso, documentar ou mover.
- `bacteria_db.json` — caminho relativo em `main.py` está dando match
  por sorte (carrega de cwd) — corrigir.

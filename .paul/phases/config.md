# config.md — Decisões arquiteturais

Cada decisão tem estado (✅ decidido / ❌ pendente) e justificativa.
Decisões pendentes podem bloquear progresso de fases que dependem
delas — resolver antes de avançar.

---

## ✅ Linguagem e versão

- **Python 3** (versão exata não fixada em `requirements.txt`).
- **Justificativa:** ecossistema de ML/bioinformática maduro, biopython
  como peça central.
- ❌ **Pendente:** fixar versão mínima exata (3.10? 3.11?) e adicionar
  ao `requirements.txt` / `pyproject.toml`.

## ✅ Framework de ML

- **scikit-learn** com `RandomForestClassifier`.
- **Justificativa:** dataset tabular pequeno, features categóricas +
  numéricas, interpretabilidade boa, treino rápido. Random Forest é
  baseline razoável e funciona bem com SHAP TreeExplainer.
- **Alternativas consideradas:** XGBoost, LightGBM — adiados porque
  ganho marginal não justifica complexidade neste estágio.

## ✅ Explicabilidade

- **SHAP** (Shapley values) — `TreeExplainer` específico pra modelos
  baseados em árvore.
- **Justificativa:** explicações locais por instância, com base teórica
  sólida (teoria dos jogos). Combina bem com Random Forest.
- ⚠️ **Implementação incompleta:** `self.explainer` não é instanciado
  no `__init__` do `ResistancePredictor` — bug ativo da Fase 3.

## ✅ Persistência do modelo

- **joblib** com arquivos `.pkl` em `ml/artifacts/` (ou direto em `ml/`).
- **Justificativa:** padrão sklearn, simples, sem dependência externa.
- ❌ **Pendente:** decidir versionamento de modelos (vai sobrescrever?
  vai manter histórico? schema de nome `resistance_model_v2.pkl`?).

## ✅ Modelo de domínio

- **dataclasses** com validação em `__post_init__`.
- **Justificativa:** simples, tipado, validação centralizada.
  Funciona bem com FastAPI/Pydantic depois (conversível).
- **Constantes** em `config/constants.py` (`BioConstants`) — separa
  números mágicos do código de domínio.

## ✅ Interfaces

- **CLI** (`src/main.py`) — análise em lote.
- **Streamlit** (`src/app.py`) — UI interativa pra entrada manual.
- **FastAPI** (`src/api/routes.py`) — planejado, ainda vazio.
- **Justificativa:** três audiências diferentes (script automatizado,
  exploração interativa, integração programática).

## ❌ Dataset — proveniência e licença

- **Pendente:** documentar de onde vem `data/training_data.csv`.
  - É sintético gerado por script? (procurar gerador)
  - Veio de paper? (citar)
  - Foi montado à mão? (anotar critérios)
- **Por quê é importante:** sem isso não dá pra fazer claim científico,
  e qualquer publicação ou uso externo trava.

## ❌ Threshold de acurácia pra "pronto"

- **Pendente:** definir critério numérico.
- Sugestão default conservadora: ≥ 80% acurácia + F1 ≥ 0.75 em hold-out.
  Ajustar conforme balanceamento de classes.

## ❌ Validação científica vs uso educacional

- **Pendente:** decidir o "tom" do projeto.
- Se uso educacional/demo: dispensa validação clínica, mas precisa
  disclaimer pesado em todas as interfaces.
- Se claim científico: precisa dataset real, métricas robustas, peer
  review do método, comparação com baselines da literatura.
- Decisão afeta Fases 4, 5 e 6.

## ❌ API REST — design

- **Pendente:** definir endpoints e schemas Pydantic.
- Sugestão: `POST /predict` recebe Bacteria, devolve `{prob, top_factors,
  classical_analyses}`.
- Decidir: auth? rate limit? versionamento (`/v1/predict`)?

## ❌ Deploy target

- **Pendente:** Streamlit Cloud, container próprio, HuggingFace Spaces,
  ou só local?
- Afeta complexidade do CI/CD, custos, e se precisa ou não de Docker.

## ❌ Banco de bactérias (`bacteria_db.json`)

- **Pendente:** schema, validação, e se é statically loaded ou vai
  vir de fonte externa.
- Hoje é arquivo plano, carregado de `cwd` (frágil — `main.py:11`).
- Corrigir caminho usando `pathlib` + path absoluto baseado no arquivo.

## Convenções de código

- ✅ **Logs:** `print()` é tolerado por enquanto (debug/educacional).
  Migrar pra logging estruturado se for deploy.
- ✅ **Type hints:** parcialmente usados (em dataclasses sim, em
  services nem sempre). Padronizar conforme refactor.
- ❌ **Testes:** `pytest` ainda não estabelecido como standard —
  decidir e configurar antes da Fase 4.
- ❌ **Lint/format:** sem black/ruff configurado — decidir se entra
  ou não.

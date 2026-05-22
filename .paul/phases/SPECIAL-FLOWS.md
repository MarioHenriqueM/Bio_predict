# SPECIAL-FLOWS — BioPredict AI

Fluxos não-padrão, convenções específicas, e exceções que vale
documentar pra futuro-eu não esquecer.

---

## Pipeline ML — ordem de execução

**Antes de qualquer predição, garantir que existe modelo treinado:**

```bash
# 1. Gerar/atualizar dataset (se necessário)
# (verificar como training_data.csv é gerado — ❌ proveniência indefinida)

# 2. Treinar modelo
python -m ml.train

# 3. Verificar que artefatos foram criados
ls ml/resistance_model.pkl ml/model_columns.pkl

# 4. Rodar predição
python -m src.main           # CLI
# ou
streamlit run src/app.py     # UI
```

Se `predictor.py` for instanciado sem os `.pkl` no lugar, ele faz
fallback silencioso pra `self.model = None` e `predict_probability`
devolve `0.0`. **Cuidado:** isso pode mascarar bugs.

## Caminhos de arquivo — gotcha

- `src/main.py:11` chama `DataLoader.load_from_json("bacteria_db.json")`
  com **caminho relativo do cwd**. Só funciona se rodar do root do
  projeto (`C:/Developer/bio_predict_app/`).
- `ml/predictor.py` e `ml/train.py` usam `os.path.dirname(__file__)`
  — robusto, funciona de qualquer cwd. **Esse é o padrão a seguir.**
- ❌ **TODO:** corrigir `main.py` pra usar path absoluto.

## XAI — estado atual (bug ativo)

`predict_with_xai` em `ml/predictor.py:21` usa `self.explainer`, mas
`self.explainer` **não é instanciado** no `__init__`. Vai dar
`AttributeError` se chamado.

**Fix esperado:**
```python
import shap

def __init__(self):
    # ... carregamento atual ...
    if self.model is not None:
        self.explainer = shap.TreeExplainer(self.model)
```

Por enquanto, **usar `predict_with_explanation`** (feature importance
global) em vez de `predict_with_xai`.

## Streamlit — encoding

Se UI estiver com caracteres `?` no lugar de emojis/acentos, problema
é encoding do terminal Windows, não do código. Streamlit serve UTF-8
direto.

## SHAP — versão

`shap>=0.45` é importante: APIs antigas de `TreeExplainer.shap_values`
retornam formato diferente (list vs ndarray). Código em
`predict_with_xai` já tem branch defensivo (`isinstance(shap_values, list)`),
mas verificar versão instalada antes de debugar.

## Streamlit run — porta padrão

`streamlit run src/app.py` sobe em `localhost:8501`. Se a porta
estiver ocupada, usar `--server.port 8502`.

## FastAPI (quando for implementado)

Plano: rodar com `uvicorn src.api.routes:app --reload --port 8000`.
**Cuidado pra não colidir com Streamlit** (rodar em portas diferentes
em desenvolvimento).

## Disclaimer científico — obrigatório

Qualquer interface (CLI, Streamlit, API) que mostre predição deve
incluir disclaimer visível: **"Predição com caráter exploratório.
Não substitui antibiograma laboratorial nem decisão clínica."**

Razão: o modelo não foi validado clinicamente e o dataset tem
proveniência incerta (ver `config.md`). Sem disclaimer, qualquer
uso fora do contexto educacional vira problema.

## Convenção PAUL — quando atualizar STATE.md

- ✅ Sempre depois de `paul:unify` (automático via skill).
- ✅ Quando descobrir bug/observação que muda prioridades (manual).
- ✅ Ao trocar de fase no ROADMAP.
- ❌ Não atualizar a cada commit ou edit — STATE é "onde paramos",
  não "log de mudanças".

## Convenção PAUL — boundaries em ML

Pra mudanças no pipeline ML (`ml/train.py`, `ml/predictor.py`,
features), boundary do PLAN deve **sempre** incluir:

- Qual feature ou hiperparâmetro muda.
- Se retreinar modelo é necessário (sim/não).
- Como validar a mudança (métricas que devem subir/manter).

Razão: ML é fácil de fazer scope creep ("vou só ajustar uma feature"
vira "refiz todo o pipeline"). Boundary protege.

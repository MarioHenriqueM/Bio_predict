# STATE — BioPredict AI

**Última atualização:** 2026-05-20
**Atualizado por:** inicialização PAUL via Claude

---

## Current Position

- **Estado geral:** PAUL **recém-inicializado**. Nenhum ciclo
  PLAN/APPLY/UNIFY foi rodado ainda.
- **Fase do ROADMAP em aberto:** Fase 3 (XAI) e Fase 2 (FastAPI)
  estão parcialmente feitas. Fase escolhida pra próximo ciclo
  **ainda não decidida pelo usuário**.
- **Tarefa atual:** nenhuma — aguardando o usuário revisar PROJECT,
  ROADMAP e config, e decidir prioridade do próximo ciclo PLAN.

## Loop Position

- **Etapa do ciclo:** — (nenhum ciclo aberto)
- **Próxima ação sugerida:** depois da revisão humana destes arquivos,
  rodar `paul:plan` apontando pra fase escolhida.

## Decisões pendentes que bloqueiam progresso

Ver `.paul/phases/config.md` — itens marcados com ❌.

Principais bloqueios pra avançar de fase:

- ❌ **Tom do projeto** (uso educacional/demo vs claim científico) —
  afeta Fases 4, 5 e 6. Decidir antes de tudo.
- ❌ **Threshold de acurácia** pra considerar modelo "pronto".
- ❌ **Proveniência do dataset** `data/training_data.csv` —
  documentar antes de qualquer claim externo.

## Descobertas / observações registradas

Lidas do código atual durante a inicialização do PAUL. Bugs reais
encontrados (todos confirmados por leitura, não inferidos):

- **`src/api/routes.py` está vazio** — FastAPI listado no
  `requirements.txt` mas nenhum endpoint implementado.
- **`ml/predictor.py:37` — bug latente.** Usa `self.explainer` que
  nunca é instanciado no `__init__`. **Mas:** `predict_with_xai`
  não é chamado de lugar nenhum (`main.py` e `app.py` usam
  `predict_with_explanation`). Logo, **bug não está quebrando nada
  em runtime** — só vai falhar se alguém invocar `predict_with_xai`.
- **`src/main.py:39-47` — provável bug de indentação.** As linhas
  39-47 (prints de "Predição de Resistência", "Explicação da IA"
  e recomendações por threshold) estão **fora do `for` loop**.
  Como `prob` e `motivo` são atribuídos dentro do loop (linha 37),
  os prints externos imprimem só os valores da **última bactéria**
  iterada. Quase certamente intenção era manter dentro do loop.
- **`src/main.py:11` — caminho relativo frágil.** Chama
  `load_from_json("bacteria_db.json")` com path relativo do `cwd`.
  Só funciona se rodar do root do projeto. Inconsistente com
  `ml/predictor.py` e `ml/train.py`, que usam `os.path.dirname(__file__)`.
- **`ml/predictor.py` tem 3 métodos com lógica redundante:**
  `predict_probability`, `predict_with_explanation`, `predict_with_xai`.
  Todos preparam o `df_input` da mesma forma. Candidato a refatoração
  depois que o XAI estiver decidido.
- **`ml/train_classifier.py` coexiste com `ml/train.py`** — finalidade
  diferente? Versão antiga? **Não verificado ainda** — fica como
  pendência de mapeamento.
- **`src/models/metabolism.py` e `data/mp.py`** — existem mas não
  foram lidos. Mapear uso e propósito.

## Próximos passos sugeridos (em ordem)

1. **Usuário revisar** `PROJECT.md`, `ROADMAP.md` e `config.md` e
   ajustar onde a inferência do Claude errou ou ficou genérica.
2. **Resolver pelo menos a decisão de "tom"** (`config.md` — uso
   educacional vs claim científico) — destrava o resto.
3. **Escolher fase do primeiro ciclo PLAN.** Opções razoáveis:
   - Fix rápido: corrigir indentação do `main.py:39-47` + caminho do
     `bacteria_db.json` (1 PLAN curto).
   - Fechar Fase 2: implementar `routes.py` (FastAPI).
   - Fechar Fase 3: instanciar `TreeExplainer` + integrar SHAP na UI.
4. **Após escolher:** rodar `paul:plan` com boundaries explícitos.

---

> Este STATE.md foi gerado por inferência do código existente.
> Tudo que afirma estado do código (linhas, bugs) foi verificado por
> leitura. O que afirma **intenção** (prioridades, "tarefa atual")
> é chute — corrigir aqui antes de seguir.

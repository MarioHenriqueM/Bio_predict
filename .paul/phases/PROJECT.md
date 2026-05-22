# PROJECT — BioPredict AI

## Identificação

- **Nome:** BioPredict AI / BioPredict-Py
- **Tipo:** Sistema de predição com IA (classificação binária supervisionada)
- **Domínio:** Bioquímica computacional / microbiologia
- **Stack principal:** Python 3, scikit-learn, FastAPI (planejado), Streamlit, SHAP

## Objetivo

Prever a **probabilidade de resistência a antibióticos** de uma cepa
bacteriana a partir de características morfológicas e bioquímicas
(tipo de Gram, formato, temperatura ótima, pH ótimo, conteúdo GC),
**com explicabilidade local** (justificativa por instância).

A predição é complementada por **análises bioquímicas tradicionais**
(estabilidade do DNA via GC%, fase de crescimento por temperatura,
tempo de geração) pra fornecer um perfil clínico completo.

## Por que existe

- **Triagem rápida** de cepas com perfil suspeito antes de antibiograma
  completo (caro e demorado).
- **Educação / pesquisa** em bioquímica computacional: o sistema
  documenta as análises e mostra **por quê** a IA tomou cada decisão
  (XAI via SHAP).
- **Demonstração técnica** de ML aplicado a microbiologia com pipeline
  reproduzível.

## Escopo

### Dentro do escopo

- Classificação binária: **resistente / sensível**.
- Features bioquímicas: gram, shape, temperatura, pH, GC%.
- Análises bioquímicas determinísticas (estabilidade DNA, fase de
  crescimento, tempo de geração).
- Explicabilidade via SHAP local + feature importance global.
- Interface CLI (`main.py`), interface Streamlit (`app.py`).
- API REST (FastAPI) — skeleton existe, implementação pendente.

### Fora do escopo (por ora)

- Predição multi-classe (resistência por antibiótico específico).
- Identificação de espécie a partir de sequência genética.
- Integração com banco de dados clínicos reais (CLSI, EUCAST, etc.).
- Deploy em produção / hardening / autenticação.
- Multi-tenancy ou usuários.

## Usuários-alvo

- Pesquisadores / estudantes de microbiologia explorando o pipeline.
- Desenvolvedor (autor) iterando sobre o modelo e infra.
- ❌ **Definir se haverá usuário externo** (clínico, ensino formal,
  paper) — afeta requisitos de validação científica.

## Restrições

- Modelo **não é validado clinicamente**. Predições têm caráter
  exploratório/educacional. Qualquer uso clínico real exigiria:
  validação com dataset real, aprovação ética, revisão por
  especialista. Tornar isso explícito em qualquer interface pública.
- Dataset atual em `data/training_data.csv` é sintético/derivado
  (verificar origem). ❌ **Documentar proveniência dos dados de treino.**

## Critério de sucesso

Sistema considerado "pronto" quando:

- Pipeline ML reproduzível (train → predict) sem erros.
- Acurácia ≥ ❌ **definir threshold** em hold-out test.
- XAI funcionando local (SHAP por instância, não só global).
- API REST funcional pra integração externa.
- Documentação suficiente pra reproduzir o experimento.
- Testes cobrindo as camadas críticas (model loading, prediction,
  validation de entrada).

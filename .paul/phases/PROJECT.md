# PROJECT — BioPredict AI

## Identificação

- **Nome:** BioPredict AI
- **Tipo:** Pipeline de bioinformática + ML para predição de resistência
  antimicrobiana.
- **Domínio:** Genômica microbiana / resistência a antibióticos (AMR).
- **Stack:** Python 3.12, biopython, scikit-learn, pyyaml, FastAPI, Streamlit.

## Objetivo

Ser um **auxiliador confiável para biólogos**: a partir do genoma de uma cepa
bacteriana (FASTA), prever se ela resiste ou não a antibióticos específicos,
com a evidência exposta para o biólogo julgar.

Pipeline de 3 estágios:
1. **Espécie** — identificação por assinatura de k-mers.
2. **Morfologia + Gram** — lookup determinístico a partir da espécie.
3. **Resistência** — detecção de genes AMR adquiridos + predição de
   resistência por antibiótico (painel multi-antibiótico).

## Por que existe

Determinar resistência por antibiograma de bancada é confiável, porém custoso
e lento. Este projeto explora a predição genômica in silico como ferramenta
de apoio — o genoma carrega o sinal causal da resistência (genes AMR), o que
sustenta uma predição confiável.

Reformulado em 2026-05-22: a versão anterior usava features tabulares
(temp/pH/GC) com dataset sintético circular — cientificamente inválida.
Histórico em `legacy/`.

## Escopo

### Dentro

- Entrada: FASTA de nucleotídeos (genoma montado).
- Identificação de espécie num conjunto fechado (6 espécies ESKAPE-relevantes).
- Morfologia (Coco/Bacilo/Cocobacilo/Espirilo/Víbrio) e Gram.
- Detecção de genes AMR **adquiridos** por containment de k-mer.
- Predição de resistência por antibiótico (painel; um modelo binário por
  antibiótico).
- Interfaces: CLI, API REST (FastAPI), UI (Streamlit).
- Saída transparente: cada veredito acompanhado da evidência.

### Fora

- Resistência por **mutação cromossômica** (gyrA/parC/rpoB) — só genes
  adquiridos.
- Detecção em nível de **alelo** — só nível de família de gene.
- Validação clínica; uso em decisão de tratamento de paciente.
- Espécies fora do conjunto fechado (reportadas como "desconhecida").

## Usuário-alvo

Biólogos e pesquisadores em microbiologia. Ferramenta de **apoio in silico**,
não substituta do antibiograma de bancada.

## Critério de sucesso

- Pipeline reproduzível FASTA -> resultado, sem erro.
- Estágio 2 100% funcional; estágios 1 e 3 com modelos reais e validação
  honesta (hold-out de cepas não vistas, baselines, métricas além de acurácia).
- `pytest` verde.
- Disclaimers em todas as interfaces.
- `docs/` com proveniência dos dados.

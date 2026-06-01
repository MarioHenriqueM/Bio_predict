# legacy/ — código pré-reformulação

Código do BioPredict AI **antes** da reformulação para o pipeline genômico
(2026-05-22). Mantido apenas para consulta; não faz parte do pacote
`biopredict/` e não é importado por ele.

## Por que foi arquivado

A abordagem tabular (temperatura/pH/%GC → Gram/forma/resistência) era
cientificamente inválida: o dataset era gerado por `data/mp.py`, que definia a
resistência por uma regra fixa de arquétipo. Qualquer métrica obtida media o
gerador, não biologia real — o próprio `ml/artifacts/classifier_metadata.json`
admitia isso no campo `caveat`.

A reformulação substituiu essa abordagem por um pipeline genômico de 3
estágios a partir de FASTA (ver `.paul/PLAN-reformulacao-genomica.md`).

## Conteúdo

- `ml/` — classificadores e preditor tabulares + artefatos `.pkl`.
- `src/` — modelos de domínio, serviços, CLI e UI antigos.
- `config/constants.py` — `BioConstants` e `ModelSettings`; este último foi
  portado para `biopredict/core/config.py`.
- `data/` — `mp.py` (gerador sintético), `training_data.csv`, `bacteria_db.json`.
- `tests/stress_test.py` — stress test do preditor antigo.
- `analise.ipynb` — notebook exploratório.

O histórico completo está preservado no git (commit `chore: snapshot
pre-reformulacao`).

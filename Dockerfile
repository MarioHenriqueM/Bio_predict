# syntax=docker/dockerfile:1.7@sha256:a57df69d0ea827fb7266491f2813635de6f17269be881f696fbfdf2d83dda33e
# BioPredict AI — imagem única que serve CLI, API e Streamlit via override
# de comando. Multi-stage: builder com toolchain para wheels nativas,
# runtime enxuto com BLAST+ via apt.

# ---------- Stage 1: builder ----------
FROM python:3.12-slim@sha256:090ba77e2958f6af52a5341f788b50b032dd4ca28377d2893dcf1ecbdfdfe203 AS builder

WORKDIR /build

RUN apt-get update \
 && apt-get install -y --no-install-recommends gcc g++ build-essential \
 && rm -rf /var/lib/apt/lists/*

COPY requirements.txt requirements.lock ./

# Instalação em CAMADAS com cache mount do pip (BuildKit). Motivação: a rede
# (PyPI/Fastly) derruba wheels grandes no meio com IncompleteRead; com
# --no-cache-dir cada falha jogava fora TODOS os downloads já feitos (um build
# baixou ~60 MB em ~78 min e perdeu tudo ao morrer no pydeck). O cache mount
# persiste os wheels baixados ENTRE tentativas de `docker build` (sobrevive a um
# RUN que falha), então cada retry só baixa o que falta — converge mesmo com a
# rede instável. Separar download (rede, falível) de install (offline) garante
# que, uma vez baixados os wheels, a instalação não falha mais por rede.
# --resume-retries 100: a rede derruba reads no meio dos wheels grandes; o teto
# default de resume do pip (~5) estourava no pandas. 100 deixa o pip retomar o
# mesmo wheel até completar. Digests pinados (syntax + base) cortam o round-trip
# ao registry que matava ~1/3 das tentativas antes mesmo de chegar no pip.
# -c requirements.lock: trava TAMBÉM as transitivas (scipy/pyarrow/pydantic/…)
# nas versões exatas do lock — download e install determinísticos mesmo com
# cache frio. requirements.txt segue como fonte das deps DIRETAS (editado à mão).
RUN --mount=type=cache,target=/root/.cache/pip \
    pip install --upgrade --retries 10 --timeout 60 pip

# Camada 1 — núcleo científico pesado (puxa scipy via sklearn). Quando completa,
# vira layer cacheada: numpy/pandas/scipy/sklearn não re-baixam nas retries.
RUN --mount=type=cache,target=/root/.cache/pip \
    pip download --retries 15 --timeout 60 --resume-retries 100 -d /wheels -c requirements.lock \
        biopython pandas numpy scikit-learn joblib pyyaml

# Camada 2 — stack web/UI (puxa pyarrow/pydeck/pillow/altair via streamlit).
RUN --mount=type=cache,target=/root/.cache/pip \
    pip download --retries 15 --timeout 60 --resume-retries 100 -d /wheels -c requirements.lock \
        fastapi uvicorn python-multipart streamlit

# Instalação offline a partir dos wheels já baixados — sem rede, sem IncompleteRead.
RUN --mount=type=cache,target=/root/.cache/pip \
    pip install --retries 15 --timeout 60 --resume-retries 100 --no-index --find-links /wheels \
        --target /install -r requirements.txt -c requirements.lock

# ---------- Stage 2: runtime ----------
FROM python:3.12-slim@sha256:090ba77e2958f6af52a5341f788b50b032dd4ca28377d2893dcf1ecbdfdfe203 AS runtime

LABEL org.opencontainers.image.title="BioPredict AI"
LABEL org.opencontainers.image.version="0.2.0"
LABEL org.opencontainers.image.description="Pipeline genômico de predição de resistência antimicrobiana"
LABEL org.opencontainers.image.licenses="MIT"

WORKDIR /app

# BLAST+ do Debian (~10 MB) substitui o tarball portable de 375 MB.
# curl entra para o HEALTHCHECK da API.
RUN apt-get update \
 && apt-get install -y --no-install-recommends ncbi-blast+ curl \
 && rm -rf /var/lib/apt/lists/*

# Dependências Python prontas, vindas do builder
COPY --from=builder /install /usr/local/lib/python3.12/site-packages

# Código + dados de referência + modelo treinado
COPY biopredict ./biopredict
COPY data/reference ./data/reference
COPY data/samples ./data/samples
COPY models ./models
COPY pyproject.toml .

# Usuário não-root por segurança e boas práticas
RUN useradd -m -u 1000 biopredict \
 && chown -R biopredict:biopredict /app
USER biopredict

# Healthcheck relevante para o serviço API; CLI termina antes do health rodar.
HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
    CMD curl -fsS http://localhost:8000/health || exit 1

ENV PYTHONUNBUFFERED=1 \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONPATH=/app:/usr/local/lib/python3.12/site-packages

# CLI por default. Compose override troca para uvicorn / streamlit.
ENTRYPOINT ["python"]
CMD ["-m", "biopredict.interfaces.cli", "/app/data/samples/toy_single_contig.fasta"]

"""API REST do BioPredict AI — FastAPI.

Interface fina: recebe um FASTA por upload, chama o GenomicPipeline e devolve
o PipelineResult como JSON. Zero lógica de domínio.

Rodar: uvicorn biopredict.interfaces.api:app --port 8000
Documentação interativa em /docs.
"""

from __future__ import annotations

import os
import tempfile

from fastapi import FastAPI, File, Form, HTTPException, UploadFile

from biopredict.core.hybrid_pipeline import HybridPipeline
from biopredict.core.image_pipeline import ImagePipeline
from biopredict.core.pipeline import GenomicPipeline
from biopredict.domain.models import PipelineResult, TriageResult
from biopredict.genomics.fasta_io import FastaError
from biopredict.stage0_imaging.observation import build_observation

app = FastAPI(
    title="BioPredict AI",
    description="Pipeline genômico de predição de resistência antimicrobiana.",
    version="0.2.0",
)


def result_to_dict(result: PipelineResult) -> dict:
    """Serializa um PipelineResult em dict JSON-friendly.

    Enums viram strings (seus valores); o genoma bruto (sequências de
    nucleotídeos) é omitido — só os metadados, para a resposta não inchar.
    Os campos da triagem por imagem só entram quando `triage_result` existe,
    preservando o contrato do caminho genômico puro.
    """
    d: dict = {
        "genome": {
            "source": result.genome.source_path,
            "n_contigs": result.genome.n_contigs,
            "total_length": result.genome.total_length,
        },
        "species": {
            "species": result.species.species,
            "confidence": result.species.confidence,
            "is_confident": result.species.is_confident,
        },
        "morphology": {
            "morphology": result.morphology.morphology.value,
            "gram": result.morphology.gram.value,
            "source": result.morphology.source,
        },
        "amr_genes": [
            {
                "gene_family": hit.gene_family,
                "containment": hit.containment,
                "affects": hit.affects,
                "confirmed_by_blast": hit.confirmed_by_blast,
                "blast_identity": hit.blast_identity,
                "blast_coverage": hit.blast_coverage,
            }
            for hit in result.amr_hits
        ],
        "chromosomal_mutations": [
            {
                "gene": mut.gene,
                "species": mut.species,
                "change": mut.change,
                "codon_position": mut.codon_position,
                "ref_aa": mut.ref_aa,
                "mut_aa": mut.mut_aa,
                "affects": mut.affects,
                "evidence_score": mut.evidence_score,
            }
            for mut in result.chromosomal_mutations
        ],
        "resistance": [
            {
                "antibiotic": call.antibiotic,
                "phenotype": call.phenotype.value,
                "probability": call.probability,
                "supporting_genes": call.supporting_genes,
                "supporting_mutations": call.supporting_mutations,
            }
            for call in result.resistance
        ],
        "warnings": result.warnings,
        "disclaimer": result.disclaimer,
    }
    if result.triage_result is not None:
        d.update(_triage_payload(result.triage_result))
        d["warnings_image"] = result.triage_result.warnings
    return d


def _triage_payload(tr: TriageResult) -> dict:
    """Serializa a triagem por imagem (campos no 1º nível do JSON da resposta)."""
    t = tr.triage
    return {
        "triage": {
            "gram": t.gram.value,
            "morphology": t.morphology.value,
            "arrangement": t.arrangement.value,
            "compatible_species": t.compatible_species,
            "confidence": t.confidence,
            "source": t.source,
            "image": (
                {"mime": t.image.mime, "width": t.image.width, "height": t.image.height}
                if t.image is not None
                else None
            ),
        },
        "empirical_guidance": [
            {
                "spectrum_class": g.spectrum_class,
                "rationale": g.rationale,
                "source_citation": g.source_citation,
                "not_considered": g.not_considered,
                "tier": g.tier,
            }
            for g in tr.empirical_guidance
        ],
        "coherence": [
            {
                "dimension": n.dimension,
                "genome_expected": n.genome_expected,
                "image_observed": n.image_observed,
                "agree": n.agree,
                "note": n.note,
            }
            for n in tr.coherence
        ],
        "clinical_use_prohibited": tr.clinical_use_prohibited,
        "image_disclaimer": tr.disclaimer,
        "next_step_required": tr.next_step_required,
    }


def image_result_to_dict(tr: TriageResult) -> dict:
    """Serializa um TriageResult (modo só-imagem) em dict JSON-friendly."""
    payload = _triage_payload(tr)
    payload["warnings"] = tr.warnings
    return payload


@app.get("/health")
def health() -> dict:
    """Healthcheck — confirma que o serviço está no ar."""
    return {"status": "ok", "service": "BioPredict AI", "version": app.version}


@app.post("/analyze")
def analyze(file: UploadFile = File(...)) -> dict:
    """Analisa um genoma FASTA e devolve o resultado do pipeline.

    Um GenomicPipeline é criado por requisição (os estágios têm estado mutável
    de avisos). Nas Fases 3-4, com modelos `.pkl` carregados, reconsiderar um
    cache compartilhado.
    """
    conteudo = file.file.read()
    if not conteudo:
        raise HTTPException(status_code=400, detail="arquivo FASTA vazio")

    fd, caminho = tempfile.mkstemp(suffix=".fasta")
    try:
        with os.fdopen(fd, "wb") as tmp:
            tmp.write(conteudo)
        result = GenomicPipeline().run(caminho)
    except FastaError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    finally:
        os.unlink(caminho)

    return result_to_dict(result)


def _img_suffix(filename: str | None) -> str:
    ext = os.path.splitext(filename or "")[1]
    return ext or ".img"


@app.post("/analyze-image")
def analyze_image(
    gram: str | None = Form(default=None),
    morfo: str | None = Form(default=None),
    arranjo: str | None = Form(default=None),
    file: UploadFile | None = File(default=None),
) -> dict:
    """Triagem a partir de uma observação de Gram (imagem opcional, como anexo).

    A leitura do Gram vem dos campos do formulário; a imagem é guardada apenas
    como evidência. Nunca identifica espécie no grupo Gram-negativo nem R/S.
    """
    if gram is None and morfo is None:
        raise HTTPException(
            status_code=400,
            detail="informe a observação de Gram (campos 'gram' e/ou 'morfo')",
        )

    image_path: str | None = None
    tmp: str | None = None
    if file is not None:
        conteudo = file.file.read()
        if conteudo:
            fd, tmp = tempfile.mkstemp(suffix=_img_suffix(file.filename))
            with os.fdopen(fd, "wb") as f:
                f.write(conteudo)
            image_path = tmp
    try:
        observation, image_warnings = build_observation(
            gram, morfo, arranjo, image_path
        )
        tr = ImagePipeline().triage(observation, extra_warnings=image_warnings)
    finally:
        if tmp is not None:
            os.unlink(tmp)
    return image_result_to_dict(tr)


@app.post("/analyze-hybrid")
def analyze_hybrid(
    file: UploadFile = File(...),
    gram: str | None = Form(default=None),
    morfo: str | None = Form(default=None),
    arranjo: str | None = Form(default=None),
) -> dict:
    """Genoma (FASTA) + observação de Gram opcional, com cross-check de coerência."""
    conteudo = file.file.read()
    if not conteudo:
        raise HTTPException(status_code=400, detail="arquivo FASTA vazio")

    observation = None
    image_warnings: list[str] = []
    if gram is not None or morfo is not None:
        observation, image_warnings = build_observation(gram, morfo, arranjo, None)

    fd, caminho = tempfile.mkstemp(suffix=".fasta")
    try:
        with os.fdopen(fd, "wb") as tmp_f:
            tmp_f.write(conteudo)
        result = HybridPipeline().run(caminho, observation, image_warnings)
    except FastaError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    finally:
        os.unlink(caminho)
    return result_to_dict(result)  # type: ignore[arg-type]

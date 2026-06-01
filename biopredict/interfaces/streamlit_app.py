"""Interface Streamlit do BioPredict AI.

Três abas: análise genômica (FASTA), triagem por observação de Gram (modo
empírico, educacional) e comparação genoma×imagem. A triagem só revela a
orientação após reconhecimento explícito do disclaimer (gate ativo) — não é
prescrição e não substitui antibiograma.
Rodar: streamlit run biopredict/interfaces/streamlit_app.py
"""

from __future__ import annotations

import os
import tempfile

import streamlit as st

from biopredict.core.config import DISCLAIMER, IMAGE_DISCLAIMER, NEXT_STEP_REQUIRED
from biopredict.domain.models import Phenotype

st.set_page_config(page_title="BioPredict AI")

st.title("BioPredict AI")
st.caption(
    "Pipeline genômico de resistência antimicrobiana + triagem por Gram. "
    "Protótipo acadêmico — ferramenta de apoio, não validada clinicamente."
)

_GRAM_OPCOES = {"Gram-negativa": "neg", "Gram-positiva": "pos"}
_MORFO_OPCOES = ["Bacilo", "Coco", "Cocobacilo"]
_ARRANJO_OPCOES = ["(não informado)", "Cacho", "Cadeia", "Diplococo", "Isolado"]


def _render_genome(result) -> None:
    c1, c2 = st.columns(2)
    c1.metric("Contigs", result.genome.n_contigs)
    c2.metric("Comprimento total (bp)", result.genome.total_length)

    st.subheader("1. Espécie")
    sp = result.species
    if sp.species is None:
        st.write("Espécie **não identificada**.")
    else:
        rotulo = "confiante" if sp.is_confident else "baixa confiança"
        st.write(f"**{sp.species}** — confiança {sp.confidence:.0%} ({rotulo})")

    st.subheader("2. Morfologia e Gram")
    m = result.morphology
    c3, c4 = st.columns(2)
    c3.write(f"**Morfologia:** {m.morphology.value}")
    c4.write(f"**Coloração de Gram:** {m.gram.value}")
    st.caption(f"Fonte: {m.source}")

    st.subheader("3. Resistência")
    if result.amr_hits:
        st.write("**Genes de resistência detectados:**")
        st.dataframe(
            [
                {
                    "Gene": h.gene_family,
                    "Containment": f"{h.containment:.0%}",
                    "Afeta": ", ".join(h.affects),
                }
                for h in result.amr_hits
            ],
            hide_index=True,
        )
    else:
        st.write("**Genes de resistência detectados:** nenhum.")

    if result.chromosomal_mutations:
        st.write("**Mutações cromossômicas detectadas:**")
        st.dataframe(
            [
                {
                    "Gene": mut.gene,
                    "Mutação": mut.change,
                    "Espécie": mut.species,
                    "Evidência": f"{mut.evidence_score:.0%}",
                    "Afeta": ", ".join(mut.affects),
                }
                for mut in result.chromosomal_mutations
            ],
            hide_index=True,
        )

    st.write("**Predição por antibiótico:**")
    st.dataframe(
        [
            {
                "Antibiótico": r.antibiotic,
                "Veredito": (
                    "Indeterminado"
                    if r.phenotype is Phenotype.UNKNOWN
                    else r.phenotype.value
                ),
                "Confiança": (
                    f"{r.probability:.0%}"
                    if r.phenotype is Phenotype.RESISTANT
                    else "—"
                ),
                "Genes": ", ".join(r.supporting_genes) or "—",
                "Mutações": ", ".join(r.supporting_mutations) or "—",
            }
            for r in result.resistance
        ],
        hide_index=True,
    )
    st.caption(
        "“Sensível” = ausência de mecanismo de resistência conhecido detectado "
        "no genoma — não é garantia de eficácia in vivo."
    )

    if result.warnings:
        with st.expander(f"Avisos [genoma] ({len(result.warnings)})", expanded=False):
            for w in result.warnings:
                st.warning(w)


def _render_triage(tr) -> None:
    """Renderiza a triagem APÓS o gate de reconhecimento já ter passado."""
    t = tr.triage
    c1, c2 = st.columns(2)
    c1.metric("Coloração de Gram", t.gram.value)
    c2.metric("Morfologia", t.morphology.value)
    if t.compatible_species:
        st.write(
            f"**Patógenos NÃO descartados por este Gram "
            f"({len(t.compatible_species)}):** " + ", ".join(t.compatible_species)
        )
    else:
        st.info("Observação fora do escopo de triagem deste protótipo.")

    for g in tr.empirical_guidance:
        with st.container(border=True):
            st.write(f"**Orientação empírica** _[{g.tier}]_")
            st.write(f"**Espectro:** {g.spectrum_class}")
            st.write(g.rationale)
            st.caption(f"Fonte: {g.source_citation}")
            if g.not_considered:
                st.caption("NÃO considera: " + ", ".join(g.not_considered))
            st.warning(IMAGE_DISCLAIMER)

    if tr.next_step_required:
        st.error(tr.next_step_required)

    if tr.warnings:
        with st.expander(f"Avisos [imagem] ({len(tr.warnings)})", expanded=True):
            for w in tr.warnings:
                st.warning(w)


def _observation_inputs(key: str):
    """Widgets compartilhados de observação de Gram. Devolve (gram, morfo, arranjo)."""
    gram_label = st.selectbox("Reação de Gram", list(_GRAM_OPCOES), key=f"{key}_gram")
    morfo = st.selectbox("Morfologia", _MORFO_OPCOES, key=f"{key}_morfo")
    arranjo = st.selectbox("Arranjo", _ARRANJO_OPCOES, key=f"{key}_arr")
    arranjo_val = None if arranjo == "(não informado)" else arranjo
    return _GRAM_OPCOES[gram_label], morfo, arranjo_val


tab_genoma, tab_triagem, tab_comp = st.tabs(
    ["Genoma", "Triagem por Gram", "Comparação"]
)

# --- Aba Genoma ------------------------------------------------------------
with tab_genoma:
    uploaded = st.file_uploader(
        "Genoma da cepa em FASTA de nucleotídeos",
        type=["fasta", "fa", "fna"],
        key="genoma_fasta",
    )
    if uploaded is None:
        st.info("Envie um arquivo FASTA para iniciar a análise.")
    else:
        from biopredict.core.pipeline import GenomicPipeline
        from biopredict.genomics.fasta_io import FastaError

        fd, caminho = tempfile.mkstemp(suffix=".fasta")
        result = None
        try:
            with os.fdopen(fd, "wb") as tmp:
                tmp.write(uploaded.getvalue())
            result = GenomicPipeline().run(caminho)
        except FastaError as exc:
            st.error(f"Erro no arquivo FASTA: {exc}")
        finally:
            os.unlink(caminho)
        if result is not None:
            _render_genome(result)

# --- Aba Triagem por Gram --------------------------------------------------
with tab_triagem:
    st.warning(IMAGE_DISCLAIMER)
    gram, morfo, arranjo = _observation_inputs("triagem")
    st.file_uploader(
        "Imagem do esfregaço (anexo de evidência; a leitura do Gram é sua)",
        type=["png", "jpg", "jpeg", "tif", "tiff"],
        key="triagem_img",
    )
    ok = st.checkbox(
        "Entendo que esta triagem é EDUCACIONAL, NÃO é prescrição e NÃO "
        "substitui avaliação médica nem antibiograma.",
        key="triagem_gate",
    )
    if not ok:
        st.info("Marque o reconhecimento acima para ver a orientação.")
    else:
        from biopredict.core.image_pipeline import ImagePipeline
        from biopredict.stage0_imaging.observation import build_observation

        observation, image_warnings = build_observation(gram, morfo, arranjo)
        tr = ImagePipeline().triage(observation, extra_warnings=image_warnings)
        _render_triage(tr)

# --- Aba Comparação --------------------------------------------------------
with tab_comp:
    st.caption(
        "Compara APENAS Gram/morfologia entre genoma e imagem. A morfologia do "
        "genoma é a ESPERADA por lookup da espécie (não observação de lâmina)."
    )
    comp_fasta = st.file_uploader(
        "FASTA do genoma", type=["fasta", "fa", "fna"], key="comp_fasta"
    )
    gram_c, morfo_c, arranjo_c = _observation_inputs("comp")
    ok_c = st.checkbox(
        "Entendo que a comparação é educacional e não valida terapia.",
        key="comp_gate",
    )
    if comp_fasta is None or not ok_c:
        st.info("Envie o FASTA e marque o reconhecimento para comparar.")
    else:
        from biopredict.core.hybrid_pipeline import HybridPipeline
        from biopredict.genomics.fasta_io import FastaError
        from biopredict.stage0_imaging.observation import build_observation

        observation, image_warnings = build_observation(gram_c, morfo_c, arranjo_c)
        fd, caminho = tempfile.mkstemp(suffix=".fasta")
        result = None
        try:
            with os.fdopen(fd, "wb") as tmp:
                tmp.write(comp_fasta.getvalue())
            result = HybridPipeline().run(caminho, observation, image_warnings)
        except FastaError as exc:
            st.error(f"Erro no arquivo FASTA: {exc}")
        finally:
            os.unlink(caminho)
        if result is not None and result.triage_result is not None:
            notes = result.triage_result.coherence
            if notes:
                st.dataframe(
                    [
                        {
                            "Dimensão": n.dimension,
                            "Genoma (esperado)": n.genome_expected,
                            "Imagem (observado)": n.image_observed,
                            "Concorda?": "sim" if n.agree else "não",
                        }
                        for n in notes
                    ],
                    hide_index=True,
                )
                for n in notes:
                    if n.note:
                        st.caption(f"{n.dimension}: {n.note}")
            st.caption(
                "A concordância NÃO valida terapia. Resistência só por "
                "cultura + antibiograma ou genoma."
            )

st.divider()
st.caption(DISCLAIMER)
st.caption(IMAGE_DISCLAIMER)
st.caption(NEXT_STEP_REQUIRED)

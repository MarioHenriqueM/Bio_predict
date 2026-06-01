"""CLI do BioPredict AI — caminho genômico (FASTA) e/ou triagem por Gram.

Uso:
    # genômico (atual)
    python -m biopredict.interfaces.cli CAMINHO/genoma.fasta
    # triagem por observação de Gram (sem ML, sem Biopython)
    python -m biopredict.interfaces.cli --gram neg --morfo bacilo
    # híbrido (genoma + observação, com cross-check)
    python -m biopredict.interfaces.cli genoma.fasta --gram pos --morfo coco --arranjo cacho

Interface fina: faz o parsing, escolhe o pipeline e formata o resultado. Zero
lógica de domínio. O import do caminho genômico (que puxa Biopython) é tardio,
para a triagem por imagem rodar mesmo onde o Biopython está bloqueado.
"""

from __future__ import annotations

import argparse
import sys
import textwrap

from biopredict.domain.models import (
    Arrangement,
    Phenotype,
    PipelineResult,
    TriageResult,
)

_WIDTH = 70


def _wrap(text: str, indent: str = "  ", sub: str | None = None) -> str:
    return textwrap.fill(
        text, width=_WIDTH, initial_indent=indent, subsequent_indent=sub or indent
    )


def _triage_lines(tr: TriageResult) -> list[str]:
    """Bloco de texto da triagem por imagem (usado isolado e no híbrido)."""
    t = tr.triage
    out: list[str] = [
        "[TRIAGEM por observação de Gram] — NÃO é predição de resistência",
        f"    {'Gram':<12}: {t.gram.value}",
        f"    {'Morfologia':<12}: {t.morphology.value}",
    ]
    if t.arrangement is not Arrangement.UNKNOWN:
        out.append(f"    {'Arranjo':<12}: {t.arrangement.value}")
    if t.compatible_species:
        out.append(
            f"    Patógenos NÃO descartados por este Gram "
            f"({len(t.compatible_species)}): {', '.join(t.compatible_species)}"
        )
    else:
        out.append("    Patógenos compatíveis: (observação fora do escopo de triagem)")
    for g in tr.empirical_guidance:
        out.append("")
        out.append(f"    Orientação empírica [{g.tier}]:")
        out.append(_wrap(g.spectrum_class, "      "))
        out.append(_wrap(g.rationale, "      "))
        out.append(_wrap(f"fonte: {g.source_citation}", "      "))
        if g.not_considered:
            out.append(_wrap("NÃO considera: " + ", ".join(g.not_considered), "      "))
    if tr.coherence:
        out.append("")
        out.append("    Coerência genoma × imagem (apenas Gram/morfologia):")
        for n in tr.coherence:
            marca = "concorda" if n.agree else "diverge"
            out.append(
                f"      - {n.dimension}: genoma={n.genome_expected} | "
                f"imagem={n.image_observed}  [{marca}]"
            )
            if n.note:
                out.append(_wrap(n.note, "        "))
    if tr.next_step_required:
        out.append("")
        out.append(_wrap(tr.next_step_required, "    "))
    return out


def _format_result(result: PipelineResult) -> str:
    """Formata o PipelineResult como texto legível, expondo a evidência."""
    sep = "=" * _WIDTH
    out: list[str] = [
        sep,
        "  BioPredict AI - Análise Genômica de Resistência",
        sep,
    ]

    g = result.genome
    out.append(f"{'Genoma':<18}: {g.source_path}")
    out.append(f"{'':<18}  {g.n_contigs} contig(s), {g.total_length} bp")
    out.append("")

    sp = result.species
    if sp.species is None:
        especie = "não identificada"
    else:
        nota = "" if sp.is_confident else "  (baixa confiança)"
        especie = f"{sp.species}  [confiança {sp.confidence:.0%}]{nota}"
    out.append(f"{'[1] Espécie':<18}: {especie}")

    m = result.morphology
    out.append(f"{'[2] Morfologia':<18}: {m.morphology.value}")
    out.append(f"{'    Coloração Gram':<18}: {m.gram.value}")
    out.append(f"{'':<18}  fonte: {m.source}")
    out.append("")

    out.append("[3] Genes de resistência detectados:")
    if result.amr_hits:
        for hit in result.amr_hits:
            afeta = ", ".join(hit.affects)
            out.append(
                f"      - {hit.gene_family} "
                f"(containment {hit.containment:.0%}) -> {afeta}"
            )
    else:
        out.append("      (nenhum)")
    out.append("")

    out.append("[3c] Mutações cromossômicas detectadas:")
    if result.chromosomal_mutations:
        for mut in result.chromosomal_mutations:
            afeta = ", ".join(mut.affects)
            out.append(
                f"      - {mut.gene}:{mut.change} "
                f"(evidência {mut.evidence_score:.0%}) -> {afeta}"
            )
    else:
        out.append("      (nenhuma)")
    out.append("")

    out.append("    Resistência por antibiótico:")
    if result.resistance:
        largura = max(len(r.antibiotic) for r in result.resistance)
        for r in result.resistance:
            if r.phenotype is Phenotype.RESISTANT:
                veredito = f"{r.phenotype.value} [confiança {r.probability:.0%}]"
            elif r.phenotype is Phenotype.SUSCEPTIBLE:
                veredito = r.phenotype.value
            else:
                veredito = "Indeterminado"
            evid_parts: list[str] = []
            if r.supporting_genes:
                evid_parts.append(f"genes: {', '.join(r.supporting_genes)}")
            if r.supporting_mutations:
                evid_parts.append(f"mutações: {', '.join(r.supporting_mutations)}")
            evid = f"  (evidência: {'; '.join(evid_parts)})" if evid_parts else ""
            out.append(f"      - {r.antibiotic:<{largura}} : {veredito}{evid}")
    else:
        out.append("      (catálogo de antibióticos vazio)")
    out.append("")

    # Triagem por imagem (modo híbrido) — bloco separado do genômico.
    tr = result.triage_result
    if tr is not None:
        out.append("-" * _WIDTH)
        out.extend(_triage_lines(tr))
        out.append("")

    # Avisos — rotulados por origem quando há triagem.
    rotulo_genoma = "AVISOS [GENOMA]:" if tr is not None else "AVISOS:"
    if result.warnings:
        out.append("-" * _WIDTH)
        out.append(rotulo_genoma)
        for w in result.warnings:
            out.append(_wrap(w, "  - ", "    "))
        out.append("")
    if tr is not None and tr.warnings:
        out.append("AVISOS [IMAGEM]:")
        for w in tr.warnings:
            out.append(_wrap(w, "  - ", "    "))
        out.append("")

    out.append(sep)
    out.append(_wrap(result.disclaimer))
    if tr is not None:
        out.append(_wrap(tr.disclaimer))
    out.append(sep)
    return "\n".join(out)


def _format_triage_result(tr: TriageResult) -> str:
    """Formata o modo só-triagem (imagem/observação, sem genoma)."""
    sep = "=" * _WIDTH
    out: list[str] = [
        sep,
        "  BioPredict AI - Triagem por Observação de Gram (modo empírico)",
        sep,
        "",
    ]
    out.extend(_triage_lines(tr))
    out.append("")
    if tr.warnings:
        out.append("-" * _WIDTH)
        out.append("AVISOS [IMAGEM]:")
        for w in tr.warnings:
            out.append(_wrap(w, "  - ", "    "))
        out.append("")
    out.append(sep)
    out.append(_wrap(tr.disclaimer))
    out.append(sep)
    return "\n".join(out)


def main(argv: list[str] | None = None) -> int:
    """Ponto de entrada da CLI. Retorna o código de saída do processo."""
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except (AttributeError, ValueError):
        pass

    parser = argparse.ArgumentParser(
        prog="biopredict",
        description="Pipeline genômico de resistência + triagem por Gram.",
    )
    parser.add_argument(
        "fasta", nargs="?", help="caminho para o FASTA de nucleotídeos (opcional)"
    )
    parser.add_argument(
        "--gram", choices=["pos", "neg"], help="reação de Gram observada"
    )
    parser.add_argument(
        "--morfo", help="morfologia observada: coco, bacilo, cocobacilo..."
    )
    parser.add_argument(
        "--arranjo", help="arranjo observado: cacho, cadeia, diplo, isolado"
    )
    parser.add_argument(
        "--image", help="imagem de esfregaço (anexo de evidência; leitura é sua)"
    )
    args = parser.parse_args(argv)

    has_obs = args.gram is not None or args.morfo is not None
    if args.fasta is None and not has_obs:
        parser.error("forneça um FASTA e/ou uma observação de Gram (--gram/--morfo).")

    observation = None
    image_warnings: list[str] = []
    if has_obs:
        from biopredict.stage0_imaging.observation import build_observation

        observation, image_warnings = build_observation(
            args.gram, args.morfo, args.arranjo, args.image
        )

    if args.fasta is not None:
        from biopredict.core.hybrid_pipeline import HybridPipeline
        from biopredict.genomics.fasta_io import FastaError

        try:
            out = HybridPipeline().run(args.fasta, observation, image_warnings)
        except FastaError as exc:
            print(f"ERRO: {exc}", file=sys.stderr)
            return 1
    else:
        from biopredict.core.image_pipeline import ImagePipeline

        out = ImagePipeline().triage(observation, extra_warnings=image_warnings)

    if isinstance(out, PipelineResult):
        print(_format_result(out))
    else:
        print(_format_triage_result(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())

"""Entrada da triagem por imagem — parsing da observação e do anexo.

Converte os termos informados pelo usuário (CLI/API/UI) nos enums do domínio e
carrega a imagem de esfregaço como ANEXO de evidência (a inferência vem da
observação, não da imagem). Tudo aqui é Python puro (Pillow já disponível) —
não importa Biopython, então roda no host.
"""

from __future__ import annotations

import os

from biopredict.core.logger import get_logger
from biopredict.domain.models import (
    Arrangement,
    GramObservation,
    GramStain,
    ImageAttachment,
    Morphology,
)

_log = get_logger("stage0.observation")

# Sinônimos aceitos -> enum. Tolerante a abreviações comuns em pt-BR/inglês.
_GRAM = {
    "pos": GramStain.POSITIVE,
    "positiva": GramStain.POSITIVE,
    "gram-positiva": GramStain.POSITIVE,
    "+": GramStain.POSITIVE,
    "neg": GramStain.NEGATIVE,
    "negativa": GramStain.NEGATIVE,
    "gram-negativa": GramStain.NEGATIVE,
    "-": GramStain.NEGATIVE,
}
_MORPH = {
    "coco": Morphology.COCCUS,
    "coccus": Morphology.COCCUS,
    "bacilo": Morphology.BACILLUS,
    "bacillus": Morphology.BACILLUS,
    "bastonete": Morphology.BACILLUS,
    "cocobacilo": Morphology.COCCOBACILLUS,
    "coccobacillus": Morphology.COCCOBACILLUS,
    "espirilo": Morphology.SPIRILLUM,
    "vibrio": Morphology.VIBRIO,
    "víbrio": Morphology.VIBRIO,
}
_ARRANGE = {
    "cacho": Arrangement.CLUSTER,
    "cluster": Arrangement.CLUSTER,
    "cadeia": Arrangement.CHAIN,
    "chain": Arrangement.CHAIN,
    "diplo": Arrangement.DIPLO,
    "diplococo": Arrangement.DIPLO,
    "isolado": Arrangement.SINGLE,
    "single": Arrangement.SINGLE,
}
_MIME_BY_FORMAT = {
    "PNG": "image/png",
    "JPEG": "image/jpeg",
    "JPG": "image/jpeg",
    "TIFF": "image/tiff",
    "BMP": "image/bmp",
}


def parse_gram(value: str | None) -> GramStain:
    return _GRAM.get((value or "").strip().lower(), GramStain.UNKNOWN)


def parse_morphology(value: str | None) -> Morphology:
    return _MORPH.get((value or "").strip().lower(), Morphology.UNKNOWN)


def parse_arrangement(value: str | None) -> Arrangement:
    return _ARRANGE.get((value or "").strip().lower(), Arrangement.UNKNOWN)


def load_image_attachment(path: str | None) -> tuple[ImageAttachment | None, list[str]]:
    """Carrega a imagem de esfregaço como anexo. Falha honesta: erro -> aviso.

    Devolve (anexo, warnings). Nunca levanta — uma imagem ruim vira aviso e o
    anexo fica None; a triagem continua a partir da observação textual.
    """
    if not path:
        return None, []
    if not os.path.isfile(path):
        return None, [f"Estágio 0: imagem não encontrada ({path}); ignorada."]
    try:
        from PIL import Image

        with Image.open(path) as im:
            width, height = im.size
            fmt = (im.format or "").upper()
    except Exception as exc:  # noqa: BLE001 — qualquer falha vira aviso honesto
        return None, [f"Estágio 0: imagem inválida ({path}): {exc}; ignorada."]

    warnings: list[str] = []
    mime = _MIME_BY_FORMAT.get(fmt, f"image/{fmt.lower()}" if fmt else "image/unknown")
    if fmt not in _MIME_BY_FORMAT:
        warnings.append(
            f"Estágio 0: formato de imagem não usual ({fmt or 'desconhecido'}); "
            "anexada como evidência mesmo assim."
        )
    return ImageAttachment(path=path, mime=mime, width=width, height=height), warnings


def build_observation(
    gram: str | None,
    morphology: str | None,
    arrangement: str | None = None,
    image_path: str | None = None,
) -> tuple[GramObservation, list[str]]:
    """Monta uma GramObservation a partir de termos do usuário + anexo opcional."""
    image, warnings = load_image_attachment(image_path)
    observation = GramObservation(
        gram=parse_gram(gram),
        morphology=parse_morphology(morphology),
        arrangement=parse_arrangement(arrangement),
        image=image,
    )
    _log.info(
        "observação de Gram: %s / %s / %s",
        observation.gram.value,
        observation.morphology.value,
        observation.arrangement.value,
    )
    return observation, warnings

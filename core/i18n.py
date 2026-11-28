"""Lingua dei messaggi (italiano di default, inglese a richiesta).

Ogni testo rivolto all'utente è scritto nelle due lingue nel punto in cui nasce: ``tr(it, en)``
restituisce quello della lingua attiva. La lingua si sceglie con ``set_language`` (la CLI lo fa con
``--lang``) o con la variabile d'ambiente ``GENOMIC_AUDIT_LANG``. La lingua cambia solo le stringhe:
numeri, file e colonne prodotti sono gli stessi.

Language of the messages (Italian by default, English on request): ``tr(it, en)`` returns the text in
the active language; choose it with ``set_language`` (CLI: ``--lang``) or ``GENOMIC_AUDIT_LANG``.
"""

from __future__ import annotations

import os

LANGUAGES = ("it", "en")
_lang = os.environ.get("GENOMIC_AUDIT_LANG", "it").lower()
if _lang not in LANGUAGES:
    _lang = "it"


def set_language(lang: str) -> None:
    """Imposta la lingua dei messaggi: 'it' o 'en'."""
    global _lang
    lang = lang.lower()
    if lang not in LANGUAGES:
        raise ValueError(f"lingua '{lang}' non supportata; ammesse: {', '.join(LANGUAGES)}")
    _lang = lang


def language() -> str:
    """Lingua attiva."""
    return _lang


def tr(it: str, en: str) -> str:
    """Il testo nella lingua attiva."""
    return en if _lang == "en" else it


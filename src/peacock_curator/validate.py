"""Verify paper excerpts and resolve published identifiers for PEACOCK."""

from __future__ import annotations

import re
import unicodedata
from pathlib import Path

from .mapping import PeacockMappings
from .papers import Snippet

DASHES = str.maketrans("‐‑‒–—−", "------")
INTERVAL = re.compile(
    r"((?:chr)?(?:[0-9]{1,2}|X|Y|M|MT))\s*(?::\s*|\s+)"
    r"(\d[\d,]*)\s*(?:-\s*|\s+)(\d[\d,]*)",
    re.IGNORECASE,
)
ASSAY = re.compile(
    r"\b(?:crispr\w*|d?cas9|talens?|zinc[ -]finger|delet\w*|excis\w*|"
    r"perturb\w*|silenc\w*|repress\w*|edit\w*|disrupt\w*|"
    r"knock[ -]?(?:out|down)|targeted[ -]inhib\w*)\b",
    re.IGNORECASE,
)
NEGATIVE = re.compile(
    r"\b(?:no (?:significant |detectable |measurable |appreciable )?(?:change|effect|reduction|increase)|"
    r"did not (?:change|alter|affect|reduce|increase)|unchanged|failed to (?:change|alter|affect))\b",
    re.IGNORECASE,
)
READOUT = re.compile(
    r"\b(?:express\w*|transcript\w*|mRNA\w*|RNA\s+(?:level|abundance)\w*|"
    r"transcription\w*|protein\s+(?:level|abundance)\w*|upregulat\w*|downregulat\w*)\b",
    re.IGNORECASE,
)
CHANGE = re.compile(
    r"\b(?:increas\w*|decreas\w*|reduc\w*|enhanc(?:ed|ing)|diminish\w*|"
    r"drop\w*|lower\w*|higher|rais\w*|elevat\w*|alter\w*|activat\w*|"
    r"chang(?:ed|es)|suppress\w*|repress\w*|loss|up[ -]?regulat\w*|down[ -]?regulat\w*)\b",
    re.IGNORECASE,
)
NONHUMAN = re.compile(
    r"\b(?:murine|mouse|mice|rat|rats|zebrafish|drosophila|mus musculus|"
    r"rat\s+model|chicken|yeast|bovine|macaque|xenopus)\b",
    re.IGNORECASE,
)
REPORTER = re.compile(
    r"\b(?:luciferase|reporter(?:s)?|plasmid(?:s)?|mpra|starr[ -]?seq)\b", re.IGNORECASE
)
HUMAN = {"human", "humans", "homo sapiens"}
CELL_NAMES = {
    "k562": "K562", "hepg2": "HepG2", "hct116": "HCT116", "mcf7": "MCF7",
    "gm12878": "GM12878", "hek293": "HEK293", "hek293t": "HEK293T",
    "hela": "HeLa", "a549": "A549", "jurkat": "Jurkat", "u2os": "U2OS",
    "hl60": "HL-60", "t47d": "T47D", "u937": "U937",
}
GENERIC_CELL = {"cell", "cells", "human", "human cell", "human cells", "tissue", "human tissue",
                "unknown", "n/a", "na", "none", "in vivo", "in vitro", "cell line"}
UNKNOWN = {"", "unknown", "not reported", "unspecified", "n/a", "na", "none"}


def normalize(text: str) -> str:
    return " ".join(unicodedata.normalize("NFKC", text).translate(DASHES).split())


def source_term(term: str, text: str) -> bool:
    if not term:
        return False
    normalized = re.escape(normalize(term))
    return bool(re.search(r"(?<!\w)" + normalized + r"(?!\w)", text, re.IGNORECASE))


def _literal_quote(value: str, source: str) -> str:
    """Return source characters, allowing only whitespace normalization."""
    phrase = " ".join(value.split())
    if len(phrase) < 12 or len(phrase) > 1800:
        return ""
    parts = [re.escape(word) for word in phrase.split()]
    match = re.search(r"\s+".join(parts), source)
    return match.group(0) if match else ""


def validate_item(
    item: dict, batch: list[Snippet], mappings: PeacockMappings, pdf: Path, source_name: str
) -> tuple[dict, bool]:
    """Return the audit record and whether it can enter the training export."""
    evidence_index = item["evidence"]
    cited = batch[evidence_index - 1] if 1 <= evidence_index <= len(batch) else None
    support = sorted(set(item["supports"]) - {evidence_index})
    valid_support = len(support) <= 6 and all(1 <= index <= len(batch) for index in support)
    anchors = [batch[index - 1] for index in support] if valid_support else []
    trusted_quote = _literal_quote(item["quote"], cited.text) if cited else ""
    quote_text = normalize(trusted_quote)
    context = [normalize(snippet.text) for snippet in ([cited] if cited else []) + anchors]
    reasons = []
    row = {
        "source_pdf": source_name,
        "pdf_page": cited.page if trusted_quote else None,
        "page_label": cited.label if trusted_quote else "",
        "support_pdf_pages": ", ".join(
            str(page) for page in sorted({entry.page for entry in anchors} - {cited.page})
        ) if cited and trusted_quote else "",
        "source_link": f"{pdf.resolve().as_uri()}#page={cited.page}" if trusted_quote else "",
        "evidence_quote": trusted_quote,
        "effect": item["effect"],
    }
    if not trusted_quote:
        reasons.append("Model quote could not be verified on the specified PDF page")
    if not valid_support:
        reasons.append("Invalid supporting excerpt IDs")
    if item["classification"] != "direct":
        reasons.append("Direct experimental linkage was uncertain")
    if (
        item["effect"] == "unknown" or NEGATIVE.search(quote_text)
        or not READOUT.search(quote_text) or not CHANGE.search(quote_text)
    ):
        reasons.append("Outcome quote must state a measured change in target gene expression")
    if REPORTER.search(quote_text):
        reasons.append("Select an endogenous expression result outside the reporter assay")
    if NONHUMAN.search(quote_text) or NONHUMAN.search(item["species"]):
        reasons.append("Evidence excerpt or species field mentions a nonhuman system")

    def sourced(field: str) -> str:
        value = item[field].strip()
        if value.casefold() in UNKNOWN:
            return ""
        if len(value) <= 220 and any(source_term(value, excerpt) for excerpt in context):
            return value
        if field != "locator":
            reasons.append(f"{field} was not found verbatim in the cited excerpts")
        return ""

    gene = sourced("gene")
    enhancer = sourced("enhancer")
    cell = sourced("cell")
    species = sourced("species")
    assay = sourced("assay")
    interval = sourced("interval")
    assembly = sourced("assembly")
    convention = sourced("coordinate_system")
    row.update({
        "gene_as_reported": gene, "enhancer_as_reported": enhancer, "cell_as_reported": cell,
        "assay": assay, "coordinate_as_reported": interval,
        "assembly": assembly, "coordinate_system": convention, "source_locator": sourced("locator"),
    })
    if not source_term(gene, quote_text) or not (
        source_term(enhancer, quote_text) or source_term(interval, quote_text)
    ):
        reasons.append("Outcome quote must identify both the measured gene and the tested enhancer")
    if not assay or not ASSAY.search(assay):
        reasons.append("No source-grounded endogenous perturbation method")
    cell_key = re.sub(r"[\s-]+", "", cell).casefold()
    if species.casefold() not in HUMAN and cell_key not in CELL_NAMES:
        reasons.append("Human origin could not be confirmed from the cited text")
    if (
        not cell or cell.casefold() in GENERIC_CELL or len(cell) > 120
        or cell.startswith(("=", "+", "-", "@")) or re.search(r"[\n\r\t;,/]", cell)
    ):
        canonical_cell = ""
        reasons.append("A single named cell or tissue context was not established")
    else:
        canonical_cell = CELL_NAMES.get(cell_key, normalize(cell))
    row["cell"] = canonical_cell

    coordinates = {}
    match = INTERVAL.fullmatch(normalize(interval))
    if match:
        chrom, start, end = match.groups()
        coordinates = {"chromosome": chrom, "start": int(start.replace(",", "")),
                       "end": int(end.replace(",", "")), "assembly": assembly,
                       "convention": convention}
    gene_id, gene_reason = mappings.gene(gene)
    enhancer_id, enhancer_reason = mappings.enhancer(enhancer, **coordinates)
    if gene_id is None:
        reasons.append({
            "gene_missing": "No target gene was identified",
            "ambiguous_panther_gene": "Gene name matches multiple PANTHER identifiers",
            "gene_not_in_panther_reference": "Gene name is absent from the PANTHER reference",
        }.get(gene_reason, "Gene could not be mapped to the PEACOCK PANTHER reference"))
    if enhancer_id is None:
        reasons.append({
            "enhancer_id_or_exact_coordinates_required": "No known PEACOCK enhancer ID or exact interval",
            "enhancer_id_not_in_peacock_reference": "Reported enhancer ID is absent from the PEACOCK reference",
            "coordinate_assembly_convention_or_interval_unresolved": "Enhancer assembly or coordinate convention is missing or unresolved",
            "grch38_requires_external_coordinate_catalog": "GRCh38 enhancer interval requires a verified coordinate crosswalk",
            "enhancer_interval_not_in_peacock_reference": "Enhancer interval has no exact catalog match",
            "ambiguous_peacock_enhancer_interval": "Enhancer interval maps to multiple PEACOCK IDs",
            "enhancer_id_and_coordinates_conflict": "Reported enhancer ID and catalog interval conflict",
        }.get(enhancer_reason, "Enhancer could not be mapped to the PEACOCK reference"))
    row["gene"] = gene_id
    row["enhancer"] = enhancer_id
    if not reasons:
        row["truelink"] = 1
        row["mapping_detail"] = "Explicit PEACOCK ID" if not coordinates else (
            "Explicit PEACOCK ID and/or exact catalog interval"
        )
    else:
        row["reason"] = "; ".join(dict.fromkeys(reasons))
    return row, not reasons

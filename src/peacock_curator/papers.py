"""Extract page text and select local evidence for review."""

import re
from dataclasses import dataclass
from pathlib import Path

import pymupdf


@dataclass(frozen=True)
class Page:
    number: int
    label: str
    text: str


@dataclass(frozen=True)
class Snippet:
    page: int
    label: str
    text: str


_ENHANCER = re.compile(
    r"\b(?:enhancers?|enhanc\s*-\s*ers?|eRNAs?|cCREs?|DHSs?|"
    r"locus[\s-]+control[\s-]+regions?|"
    r"cis[\s\u2010-\u2013-]*regulatory[\s-]+(?:elements?|modules?|regions?|sequences?)|"
    r"distal[\s-]+(?:regulatory[\s-]+)?(?:elements?|regions?))\b",
    re.IGNORECASE,
)
_ASSAY = re.compile(
    r"\b(?:CRISPR(?:i|a)?|d?Cas9|(?:s|g|sg)RNAs?|STARR[\s-]*seq|"
    r"MPRAs?|reporter|luciferase|perturb\w*|knock[\s-]*(?:out|down)|"
    r"delet(?:ion\w*|ed|ing)|excis\w*|repress\w*|silenc\w*|"
    r"edit(?:ed|ing)|targeted[\s-]+(?:disruption|inhibition))\b",
    re.IGNORECASE,
)
_READOUT = re.compile(
    r"\b(?:express(?:ion|ed)|transcri(?:ption|pts?)|target[\s-]+genes?|"
    r"promoters?|qPCR|mRNAs?|(?:up|down)[\s-]*regulat\w*|"
    r"(?:regulatory|functional)[\s-]+(?:elements?|sequences?|regions?)|"
    r"allele[\s-]+specific)\b",
    re.IGNORECASE,
)
_LOCUS = re.compile(
    r"\bchr(?:[0-9]{1,2}|X|Y|M|MT)\s*(?::\s*\d[\d,]*|\s+\d[\d,]*\s+\d[\d,]*)",
    re.IGNORECASE,
)
_ASSEMBLY = re.compile(r"\b(?:GRCh\s*(?:37|38)|hg\s*(?:18|19|38)|NCBI\s*36)\b", re.IGNORECASE)
_DOI = re.compile(r"\b10\.\d{4,9}/[^\s]+", re.IGNORECASE)
_CHUNK_SIZE = 3500
_CHUNK_OVERLAP = 260


def discover_pdfs(root: Path) -> list[Path]:
    """Return a PDF or recursively discover PDFs in a directory, in path order."""
    if root.is_file():
        if root.suffix.lower() != ".pdf":
            raise ValueError(f"Expected a PDF file: {root}")
        return [root]
    if not root.is_dir():
        raise FileNotFoundError(f"PDF input does not exist: {root}")
    return sorted(
        path for path in root.rglob("*")
        if path.suffix.lower() == ".pdf" and path.is_file()
    )


def read_pdf(path: Path, *, ocr: bool = False) -> list[Page]:
    """Return physical PDF pages numbered from 1 and any embedded PDF labels.

    With OCR enabled, try English Tesseract OCR on pages with almost no text.
    PDFs with unreadable files and failed OCR attempts raise a contextual error.
    """
    pages = []
    with pymupdf.open(path) as document:
        if not document.is_pdf:
            raise ValueError(f"Expected a PDF file: {path}")
        if document.is_encrypted or document.needs_pass:
            raise ValueError(f"PDF requires a password: {path}")

        for page in document:
            number = page.number + 1
            text = page.get_text("text")
            if ocr and sum(character.isalnum() for character in text) < 30:
                try:
                    text_page = page.get_textpage_ocr(language="eng", dpi=180, full=True)
                    ocr_text = page.get_text("text", textpage=text_page)
                except Exception as error:
                    raise RuntimeError(
                        f"OCR failed for {path}, PDF page {number}. "
                        "Check the Tesseract English language data (TESSDATA_PREFIX)."
                    ) from error
                if ocr_text.strip():
                    text = ocr_text
            pages.append(Page(number, page.get_label(), text))
    return pages


def select_evidence(pages: list[Page], mode: str = "focused") -> list[Snippet]:
    """Return contiguous page excerpts suitable for verbatim quote verification."""
    if mode == "all":
        return [
            snippet
            for page in pages
            for snippet in _split_excerpt(page, 0, len(page.text))
        ]
    if mode != "focused":
        raise ValueError(f"Unknown evidence mode: {mode}")

    focus_ranges = [_focus_ranges(page.text) for page in pages]
    if not any(focus_ranges):
        return []
    ranges = [candidates.copy() for candidates in focus_ranges]

    for index, (page, candidates) in enumerate(zip(pages, focus_ranges, strict=True)):
        if index == 0:
            doi = _DOI.search(page.text)
            if doi:
                ranges[index].append((max(0, doi.start() - 350), doi.end() + 150))
        for assembly in _ASSEMBLY.finditer(page.text):
            ranges[index].append((max(0, assembly.start() - 125), assembly.end() + 125))

        # Allow a claim split across a physical page boundary to retain context.
        if index > 0 and any(start == 0 for start, _ in candidates):
            previous = pages[index - 1].text
            ranges[index - 1].append((max(0, len(previous) - 625), len(previous)))
        if index + 1 < len(pages) and any(end == len(page.text) for _, end in candidates):
            ranges[index + 1].append((0, min(625, len(pages[index + 1].text))))

    snippets = []
    for page, candidates in zip(pages, ranges, strict=True):
        for start, end in _merge_ranges(candidates, len(page.text)):
            snippets.extend(_split_excerpt(page, start, end))
    return snippets


def _focus_ranges(text: str) -> list[tuple[int, int]]:
    anchors = [(match.start(), match.end()) for match in _ENHANCER.finditer(text)]
    anchors.extend((match.start(), match.end()) for match in _LOCUS.finditer(text))
    for assay in _ASSAY.finditer(text):
        nearby_start = max(0, assay.start() - 420)
        nearby_end = min(len(text), assay.end() + 420)
        if _READOUT.search(text, nearby_start, nearby_end):
            anchors.append((assay.start(), assay.end()))
    return [
        (max(0, start - 460), min(len(text), end + 650))
        for start, end in anchors
    ]


def _merge_ranges(ranges: list[tuple[int, int]], length: int) -> list[tuple[int, int]]:
    merged: list[tuple[int, int]] = []
    for start, end in sorted(ranges):
        end = min(length, end)
        if merged and start <= merged[-1][1] + 130:
            merged[-1] = merged[-1][0], max(merged[-1][1], end)
        elif end > start:
            merged.append((start, end))
    return merged


def _split_excerpt(page: Page, start: int, end: int) -> list[Snippet]:
    snippets = []
    while start < end:
        cutoff = min(start + _CHUNK_SIZE, end)
        if cutoff < end:
            boundary = page.text.rfind("\n", cutoff - 350, cutoff)
            if boundary > 0:
                cutoff = boundary + 1
        excerpt = page.text[start:cutoff].strip()
        if excerpt:
            snippets.append(Snippet(page.number, page.label, excerpt))
        if cutoff == end:
            break
        start = cutoff - _CHUNK_OVERLAP
    return snippets

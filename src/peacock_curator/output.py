"""Write PEACOCK-compatible data and its evidence audit trail."""

from __future__ import annotations

import csv
import json
import tempfile
from contextlib import contextmanager
from pathlib import Path

from openpyxl import Workbook
from openpyxl.cell.cell import ILLEGAL_CHARACTERS_RE
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.worksheet.hyperlink import Hyperlink


CORE = ("enhancer", "gene", "truelink", "cell")
PROVENANCE = (
    "source_pdf", "pdf_page", "page_label", "support_pdf_pages", "source_locator",
    "evidence_quote", "assay", "effect", "gene_as_reported", "enhancer_as_reported",
    "coordinate_as_reported", "assembly", "coordinate_system", "cell_as_reported",
    "mapping_detail",
)
PAPERS = (
    "source_pdf", "status", "total_pages", "text_pages", "selected_pages", "snippets",
    "requests", "cache_hits", "selected_pdf_pages", "pages_without_text", "detail",
)


def _pair_key(record: dict) -> tuple[str, str, str]:
    cell = str(record["cell"]).strip().casefold()
    if cell in {"k562_1", "k562_2"}:
        cell = "k562"
    return str(record["enhancer"]).strip(), str(record["gene"]).strip(), cell


def _evidence_order(record: dict) -> tuple:
    return (
        _pair_key(record),
        str(record.get("source_pdf") or ""),
        int(record.get("pdf_page") or 0),
        tuple(str(record.get(column) or "") for column in PROVENANCE),
    )


@contextmanager
def _atomic_output(path: Path):
    with tempfile.NamedTemporaryFile(
        dir=path.parent, prefix=f".{path.stem}-", suffix=path.suffix, delete=False
    ) as file:
        temporary = Path(file.name)
    try:
        yield temporary
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _write_tsv(path: Path, records: list[dict]) -> None:
    with _atomic_output(path) as target, target.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=CORE, extrasaction="ignore", delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def _write_sheet(book: Workbook, name: str, columns: tuple[str, ...], records: list[dict]):
    sheet = book.create_sheet(name)
    sheet.append(columns)
    for cell in sheet[1]:
        cell.font = Font(color="FFFFFF", bold=True)
        cell.fill = PatternFill("solid", fgColor="254A65")
        cell.alignment = Alignment(vertical="center")
    sheet.row_dimensions[1].height = 21
    sheet.freeze_panes = "A2"

    for row_number, record in enumerate(records, start=2):
        for column_number, column in enumerate(columns, start=1):
            value = record.get(column)
            if isinstance(value, (list, tuple)):
                value = ", ".join(map(str, value))
            if column in {"enhancer", "gene", "cell"} and value is not None:
                value = str(value)
            if column == "truelink" and str(value) in {"0", "1"}:
                value = int(value)
            if isinstance(value, str):
                value = ILLEGAL_CHARACTERS_RE.sub(lambda match: ascii(match.group())[1:-1], value)
            cell = sheet.cell(row_number, column_number, value)
            if isinstance(value, str):
                cell.data_type = "s"
            if column in {"evidence_quote", "reason", "mapping_detail", "detail"}:
                cell.alignment = Alignment(vertical="top", wrap_text=True)
            if column == "pdf_page" and value and record.get("source_link"):
                cell.hyperlink = record["source_link"]
                cell.style = "Hyperlink"

    for cell in sheet[1]:
        width = {
            "source_pdf": 44, "gene": 43, "evidence_quote": 90,
            "coordinate_as_reported": 32, "reason": 53, "mapping_detail": 46, "detail": 65,
        }.get(cell.value, max(14, len(cell.value) + 3))
        sheet.column_dimensions[cell.column_letter].width = width
    sheet.auto_filter.ref = sheet.dimensions
    return sheet


def write_outputs(
    out_dir: Path,
    rows: list[dict],
    review: list[dict],
    papers: list[dict],
    baseline: list[dict] | None,
    summary: dict,
) -> None:
    """Preserve source evidence, excluding existing and conflicting training keys."""
    out_dir.mkdir(parents=True, exist_ok=True)
    baseline_labels: dict[tuple[str, str, str], set[str]] = {}
    for record in baseline or []:
        baseline_labels.setdefault(_pair_key(record), set()).add(str(record["truelink"]).strip())

    evidence = []
    conflicts = []
    new_evidence: dict[tuple[str, str, str], list[tuple[int, dict]]] = {}
    for record in sorted(rows, key=_evidence_order):
        key = _pair_key(record)
        labels = baseline_labels.get(key)
        if labels and labels != {"1"}:
            baseline_status = "Conflict with baseline label"
            conflicts.append({**record, "reason": baseline_status})
        elif labels:
            baseline_status = "Existing positive"
        else:
            baseline_status = "New positive"
            new_evidence.setdefault(key, []).append((len(evidence) + 2, record))
        evidence.append({**record, "baseline_status": baseline_status})

    new_links = []
    evidence_rows = []
    for group in new_evidence.values():
        row_number, primary = group[0]
        new_links.append({**primary, "evidence_records": len(group)})
        evidence_rows.append(row_number)

    book = Workbook()
    book.remove(book.active)
    links = _write_sheet(book, "New Links", CORE + PROVENANCE + ("evidence_records",), new_links)
    _write_sheet(book, "Evidence", CORE + PROVENANCE + ("baseline_status",), evidence)
    _write_sheet(book, "Review", CORE + PROVENANCE + ("reason",), [*review, *conflicts])
    _write_sheet(book, "Papers", PAPERS, papers)
    for row_number, evidence_row in enumerate(evidence_rows, start=2):
        cell = links.cell(row_number, len(CORE + PROVENANCE) + 1)
        cell.hyperlink = Hyperlink(ref=cell.coordinate, location=f"'Evidence'!A{evidence_row}")
        cell.style = "Hyperlink"

    with _atomic_output(out_dir / "annotations.xlsx") as target:
        book.save(target)
    _write_tsv(out_dir / "new_links.tsv", new_links)
    if baseline is not None:
        _write_tsv(out_dir / "traintestsets.tsv", [*baseline, *new_links])
    report = {
        **summary,
        "annotation_counts": {
            "new_links": len(new_links),
            "mapped_evidence": len(evidence),
            "review_records": len(review) + len(conflicts),
            "baseline_conflicts": len(conflicts),
        },
    }
    with _atomic_output(out_dir / "run_summary.json") as target:
        target.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

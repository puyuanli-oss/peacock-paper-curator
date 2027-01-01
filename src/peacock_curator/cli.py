"""Run an offline corpus scan or extract candidate links with page citations."""

from __future__ import annotations

import argparse
import json
import os
import sqlite3
import sys
import zipfile
from pathlib import Path
from typing import Iterator

from .extract import (
    DEFAULT_MODEL, ExtractionError, Extractor, OutputLimit, chunk_snippets, request_body,
)
from .mapping import PeacockMappings
from .output import write_outputs
from .papers import Snippet, discover_pdfs, read_pdf, select_evidence
from .validate import validate_item

DEFAULT_REFERENCE = Path(__file__).parent / "data" / "peacock_reference.zip"


def parser() -> argparse.ArgumentParser:
    root = argparse.ArgumentParser(prog="peacock-curate", description=__doc__)
    commands = root.add_subparsers(dest="command", required=True)
    local = argparse.ArgumentParser(add_help=False)
    local.add_argument("--papers", type=Path, default=Path("papers"), help="A PDF or folder of PDFs")
    local.add_argument("--mode", choices=("focused", "all"), default="focused",
                       help="Use locally selected passages or every text-bearing PDF page")
    local.add_argument("--ocr", action="store_true", help="Use local English Tesseract on near-empty pages")
    local.add_argument("--model", default=os.getenv("PEACOCK_OPENAI_MODEL") or DEFAULT_MODEL)
    local.add_argument("--batch-chars", type=int, default=16000, help="Max excerpt characters per request")
    local.add_argument("--output-tokens", type=int, default=3500, help="Max output tokens per request")
    commands.add_parser("scan", parents=[local], help="Preview coverage and planned API calls offline")
    run = commands.add_parser("run", parents=[local], help="Extract and export positive links")
    run.add_argument("--out", type=Path, default=Path("output"))
    run.add_argument("--peacock", type=Path, default=DEFAULT_REFERENCE,
                     help="Override the bundled PEACOCK reference with the original ZIP or extracted folder")
    run.add_argument("--catalog", type=Path, help="Optional curated GRCh37/GRCh38 identifier-backmapping TSV")
    run.add_argument("--max-requests", type=int, help="Limit outbound API attempts, including retries")
    run.add_argument("--no-cache", action="store_true", help="Skip the local model response cache")
    return root


def _batches_with_results(
    batch: list[Snippet], extractor: Extractor
) -> Iterator[tuple[list[Snippet], list[dict] | ExtractionError]]:
    try:
        records = extractor.extract(batch)
    except OutputLimit:
        if len(batch) == 1:
            yield batch, ExtractionError("Output cap hit on one excerpt. Raise --output-tokens and rerun.")
        else:
            middle = len(batch) // 2
            yield from _batches_with_results(batch[:middle], extractor)
            yield from _batches_with_results(batch[middle:], extractor)
    except ExtractionError as error:
        yield batch, error
    else:
        yield batch, records


def _add_record(destination: list[dict], seen: set[tuple], row: dict) -> None:
    identity = tuple(row.get(key) for key in (
        "source_pdf", "pdf_page", "evidence_quote", "gene", "enhancer", "cell",
        "gene_as_reported", "enhancer_as_reported", "coordinate_as_reported", "effect", "reason",
    ))
    if identity not in seen:
        seen.add(identity)
        destination.append(row)


def _process(args: argparse.Namespace, pdfs: list[Path], extractor: Extractor | None,
             mappings: PeacockMappings | None) -> tuple[list[dict], list[dict], list[dict]]:
    papers = []
    mapped = []
    review = []
    seen: set[tuple] = set()
    for position, pdf in enumerate(pdfs, 1):
        source_name = pdf.name if args.papers.is_file() else pdf.relative_to(args.papers).as_posix()
        row = {"source_pdf": source_name, "status": "read_error", "requests": 0, "cache_hits": 0}
        papers.append(row)
        if extractor is not None:
            print(f"[{position}/{len(pdfs)}] {source_name}", file=sys.stderr, flush=True)
        try:
            pages = read_pdf(pdf, ocr=args.ocr)
        except (OSError, ValueError, RuntimeError) as error:
            row["detail"] = str(error)
            continue

        snippets = select_evidence(pages, mode=args.mode)
        available = {page.number for page in pages if page.text.strip()}
        selected = {snippet.page for snippet in snippets}
        batches = chunk_snippets(snippets, args.batch_chars)
        row.update({
            "total_pages": len(pages), "text_pages": len(available), "selected_pages": len(selected),
            "selected_pdf_pages": sorted(selected), "pages_without_text": sorted(
                page.number for page in pages if page.number not in available
            ),
            "snippets": len(snippets), "planned_requests": len(batches),
            "excerpt_chars": sum(len(snippet.text) for snippet in snippets),
            "source_text_chars": sum(len(page.text) for page in pages),
            "planned_request_bytes": sum(len(request_body(args.model, batch, args.output_tokens))
                                         for batch in batches),
            "detail": "",
        })
        if not available:
            row.update(status="no_text", detail="Try --ocr for a scanned PDF.")
            continue
        if not snippets:
            row.update(status="no_passages", detail="Focused scan found no passages. Try --mode all.")
            continue
        if extractor is None or mappings is None:
            row["status"] = "scanned"
            continue

        row["status"] = "processed"
        requests_before = extractor.requests
        cache_before = extractor.cache_hits
        for batch_index, batch in enumerate(batches, 1):
            for sent, candidates in _batches_with_results(batch, extractor):
                if isinstance(candidates, ExtractionError):
                    message = f"Batch {batch_index}/{len(batches)}: {candidates}"
                    row.update(status="incomplete", detail="; ".join(filter(None, (row["detail"], message))))
                    continue
                for candidate in candidates:
                    record, accepted = validate_item(candidate, sent, mappings, pdf, source_name)
                    _add_record(mapped if accepted else review, seen, record)
        row["requests"] = extractor.requests - requests_before
        row["cache_hits"] = extractor.cache_hits - cache_before
    return papers, mapped, review


def main(argv: list[str] | None = None) -> int:
    arguments = parser()
    args = arguments.parse_args(argv)
    if not 3500 <= args.batch_chars <= 100000:
        arguments.error("--batch-chars must be between 3500 and 100000")
    if not 500 <= args.output_tokens <= 16000:
        arguments.error("--output-tokens must be between 500 and 16000")
    if getattr(args, "max_requests", None) is not None and args.max_requests < 0:
        arguments.error("--max-requests must be at least 0")
    try:
        pdfs = discover_pdfs(args.papers)
    except (OSError, ValueError) as error:
        arguments.error(str(error))
    if not pdfs:
        arguments.error(f"No PDFs found in {args.papers}")

    extractor = None
    mappings = None
    try:
        if args.command == "run":
            mappings = PeacockMappings(args.peacock, args.catalog)
            baseline = mappings.baseline
            if args.catalog:
                mappings.check_catalog()
            extractor = Extractor(
                os.getenv("OPENAI_API_KEY", "").strip(), args.model, args.output_tokens, args.max_requests,
                None if args.no_cache else args.out / ".cache" / "responses.sqlite3",
            )
        papers, mapped, review = _process(args, pdfs, extractor, mappings)
        incomplete = sum(row["status"] in {"read_error", "no_text", "incomplete"} for row in papers)
        summary = {
            "mode": args.mode,
            "model": args.model,
            "ocr": args.ocr,
            "pdfs": len(papers),
            "incomplete_pdfs": incomplete,
            "planned_requests_before_cache": sum(row.get("planned_requests", 0) for row in papers),
            "source_text_chars": sum(row.get("source_text_chars", 0) for row in papers),
            "excerpt_chars": sum(row.get("excerpt_chars", 0) for row in papers),
            "papers": papers,
        }
        if extractor is None:
            print(json.dumps(summary, ensure_ascii=False, indent=2))
        else:
            summary["api"] = {
                "requests": extractor.requests,
                "local_cache_hits": extractor.cache_hits,
                "reported_input_tokens": extractor.input_tokens,
                "reported_cached_input_tokens": extractor.cached_input_tokens,
                "reported_output_tokens": extractor.output_used,
            }
            if args.model == DEFAULT_MODEL:
                cached = extractor.cached_input_tokens
                summary["api"]["estimated_standard_cost_usd"] = round(
                    ((extractor.input_tokens - cached) * 0.10 + cached * 0.01
                     + extractor.output_used * 0.50) / 1_000_000, 8
                )
            write_outputs(args.out, mapped, review, papers, baseline, summary)
            print(f"Wrote {args.out / 'annotations.xlsx'} for {len(papers)} PDFs "
                  f"({incomplete} incomplete, {extractor.requests} API attempts).")
    except (OSError, TypeError, ValueError, sqlite3.Error, zipfile.BadZipFile) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 2
    finally:
        if extractor is not None:
            extractor.close()
        if mappings is not None:
            mappings.close()
    return 2 if incomplete else 0

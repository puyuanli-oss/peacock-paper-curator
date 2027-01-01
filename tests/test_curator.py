import contextlib
import csv
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import pymupdf
from openpyxl import load_workbook

from peacock_curator.cli import DEFAULT_REFERENCE, main
from peacock_curator.extract import (
    DEFAULT_MODEL, ConfigurationError, Extractor, OutputLimit, decode_items, request_body,
)
from peacock_curator.mapping import PeacockMappings
from peacock_curator.papers import Snippet, discover_pdfs, read_pdf, select_evidence
from peacock_curator.validate import validate_item

QUOTE = "CRISPRi of EH37E0064100 reduced LDLR expression in K562 cells."
RESULT = {
    "classification": "direct", "evidence": 1, "supports": [], "quote": QUOTE,
    "enhancer": "EH37E0064100", "gene": "LDLR", "cell": "K562", "species": "",
    "assay": "CRISPRi", "effect": "decreased", "interval": "", "assembly": "",
    "coordinate_system": "", "locator": "",
}


def model_response(items):
    return {
        "status": "completed",
        "output": [{
            "type": "message",
            "content": [{"type": "output_text", "text": json.dumps({"items": items})}],
        }],
        "usage": {"input_tokens": 205, "input_tokens_details": {"cached_tokens": 0}, "output_tokens": 95},
    }


def make_pdf(path):
    path.parent.mkdir(exist_ok=True, parents=True)
    with pymupdf.open() as doc:
        doc.new_page().insert_text((50, 80), "Synthetic test paper title")
        doc.new_page().insert_text((50, 80), QUOTE)
        doc.set_page_labels([
            {"startpage": 0, "prefix": "cover", "style": "", "firstpagenum": 1},
            {"startpage": 1, "prefix": "S", "style": "D", "firstpagenum": 7},
        ])
        doc.save(path)


class CuratorTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.mappings = PeacockMappings(DEFAULT_REFERENCE)

    @classmethod
    def tearDownClass(cls):
        cls.mappings.close()

    def test_local_discovery_and_pdf_page_number(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pdf = root / "paper" / "Supplement.PDF"
            make_pdf(pdf)
            self.assertEqual(discover_pdfs(root), [pdf])
            pages = read_pdf(pdf)
            snippets = select_evidence(pages, "all")
            self.assertEqual([(item.page, item.label) for item in snippets], [(1, "cover"), (2, "S7")])
            self.assertTrue(any(QUOTE in item.text for item in select_evidence(pages, "focused")))

    def test_reference_and_exact_coordinate_mapping(self):
        self.assertEqual(len(self.mappings.baseline), 2942)
        self.assertEqual(self.mappings.gene("LDLR"), ("HUMAN|HGNC=6547|UniProtKB=P01130", ""))
        self.assertEqual(self.mappings.gene("AIP")[0], None)
        self.assertEqual(self.mappings.enhancer("28137")[0], None)
        known = {
            "chromosome": "chr1", "start": 79034, "end": 79138,
            "assembly": "GRCh37", "convention": "1-based closed",
        }
        self.assertEqual(self.mappings.enhancer("E1", **known), ("EH37E0064100", ""))
        self.assertIsNone(self.mappings.enhancer("E1", **{**known, "convention": ""})[0])
        self.assertIsNone(self.mappings.enhancer("E1", **{**known, "assembly": "GRCh38"})[0])
        self.assertEqual(
            self.mappings.enhancer("EH37E0064100", **{**known, "end": 79139}),
            (None, "enhancer_id_and_coordinates_conflict"),
        )

    def test_validation_requires_quote_and_measured_effect(self):
        snippet = Snippet(15, "S7", QUOTE + "\nEH37E0064100 was tested using CRISPRi near LDLR in K562.")
        record, accepted = validate_item(RESULT, [snippet], self.mappings, Path("doc.pdf"), "doc.pdf")
        self.assertTrue(accepted, record)
        self.assertEqual(record["pdf_page"], 15)
        wrong = {**RESULT, "quote": QUOTE.replace("reduced", "increased")}
        record, accepted = validate_item(wrong, [snippet], self.mappings, Path("doc.pdf"), "doc.pdf")
        self.assertFalse(accepted)
        self.assertIsNone(record["pdf_page"])
        no_outcome = {**RESULT, "quote": snippet.text.splitlines()[1]}
        _, accepted = validate_item(no_outcome, [snippet], self.mappings, Path("doc.pdf"), "doc.pdf")
        self.assertFalse(accepted)

        reporter_quote = QUOTE.replace("expression in", "expression from a reporter plasmid in")
        _, accepted = validate_item({**RESULT, "quote": reporter_quote}, [Snippet(15, "", reporter_quote)],
                                    self.mappings, Path("doc.pdf"), "doc.pdf")
        self.assertFalse(accepted)

    def test_incomplete_model_response_and_request_format(self):
        with self.assertRaises(OutputLimit):
            decode_items({"status": "incomplete", "incomplete_details": {"reason": "max_output_tokens"}})
        body = json.loads(request_body(DEFAULT_MODEL, [Snippet(15, "S7", QUOTE)], 3500))
        self.assertFalse(body["store"])
        self.assertEqual(body["reasoning"], {"effort": "none"})
        self.assertEqual(body["text"]["format"]["type"], "json_schema")
        self.assertEqual(json.loads(body["input"]), [{"id": 1, "text": QUOTE}])

    def test_scan_run_export_and_cache(self):
        def fake_open_ai(extractor, body):
            extractor.requests += 1
            records = json.loads(json.loads(body)["input"])
            evidence = next(record["id"] for record in records if QUOTE in record["text"])
            return model_response([
                {**RESULT, "evidence": evidence},
                {**RESULT, "evidence": evidence, "gene": "FAKE_NAME"},
            ])

        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            make_pdf(root / "papers" / "study" / "supplement.pdf")
            out = root / "output"
            source = ["--papers", str(root / "papers")]
            run = ["run", *source, "--out", str(out)]
            with (
                contextlib.redirect_stdout(io.StringIO()) as stdout,
                contextlib.redirect_stderr(io.StringIO()),
                patch.dict(os.environ, {"OPENAI_API_KEY": "test-only"}),
                patch.object(Extractor, "_request", autospec=True, side_effect=fake_open_ai) as api,
            ):
                self.assertEqual(main(["scan", *source]), 0)
                api.assert_not_called()
                scanned = json.loads(stdout.getvalue())
                self.assertIn(2, scanned["papers"][0]["selected_pdf_pages"])
                self.assertEqual(main(run), 0)
                self.assertEqual(main(run), 0)
                api.assert_called_once()

            with (out / "new_links.tsv").open(newline="") as stream:
                rows = list(csv.reader(stream, delimiter="\t"))
            self.assertEqual(rows, [
                ["enhancer", "gene", "truelink", "cell"],
                ["EH37E0064100", "HUMAN|HGNC=6547|UniProtKB=P01130", "1", "K562"],
            ])
            with (out / "traintestsets.tsv").open() as stream:
                self.assertEqual(sum(1 for _ in stream), 2944)
            workbook = load_workbook(out / "annotations.xlsx")
            try:
                links = workbook["New Links"]
                self.assertEqual(links["E2"].value, "study/supplement.pdf")
                self.assertEqual(links["F2"].value, 2)
                self.assertEqual(links["G2"].value, "S7")
                self.assertTrue(links["F2"].hyperlink.target.endswith("#page=2"))
                self.assertEqual(workbook["Review"].max_row, 2)
            finally:
                workbook.close()
            summary = json.loads((out / "run_summary.json").read_text())
            self.assertEqual(summary["api"]["local_cache_hits"], 1)
            self.assertEqual(summary["api"]["requests"], 0)

    def test_cached_batch_can_run_after_uncached_failure(self):
        with tempfile.TemporaryDirectory() as temp:
            cache = Path(temp) / "sqlite"
            good = [Snippet(1, "", QUOTE)]
            cold = [Snippet(2, "", "This passage has never been extracted.")]
            first = Extractor("test-key", DEFAULT_MODEL, 3500, None, cache)
            try:
                with patch.object(first, "_request", return_value=model_response([RESULT])):
                    self.assertEqual(first.extract(good), [RESULT])
            finally:
                first.close()
            second = Extractor("", DEFAULT_MODEL, 3500, None, cache)
            try:
                with self.assertRaises(ConfigurationError):
                    second.extract(cold)
                self.assertEqual(second.extract(good), [RESULT])
                self.assertEqual(second.cache_hits, 1)
            finally:
                second.close()

    def test_missing_api_key_is_explicit_and_writes_coverage(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            pdf = root / "paper.pdf"
            make_pdf(pdf)
            out = root / "output"
            with (
                contextlib.redirect_stderr(io.StringIO()),
                contextlib.redirect_stdout(io.StringIO()),
                patch.dict(os.environ, {"OPENAI_API_KEY": ""}),
            ):
                self.assertEqual(main(["run", "--papers", str(pdf), "--out", str(out)]), 2)
            report = json.loads((out / "run_summary.json").read_text())
            self.assertEqual(report["incomplete_pdfs"], 1)
            self.assertIn("OPENAI_API_KEY", report["papers"][0]["detail"])


if __name__ == "__main__":
    unittest.main()

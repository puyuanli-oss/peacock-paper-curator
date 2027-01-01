# PEACOCK paper curator

Find primary experimental evidence for human enhancer–gene links across downloaded PDFs and prepare additions in the format of Caitlin’s PEACOCK `traintestsets`. This repository adapts the page tracking, local retrieval and quote validation workflow in `Clinical_R-ag-main.zip` to batch literature curation. The original PEACOCK scoring model is a separate pipeline.

## Run locally

Install Python 3.10 or later, unzip this repository and open a terminal in its root.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -e .
```

Put the downloaded PDFs in `papers/` or pass an external folder. Keep downloaded PDF supplements with their corresponding papers. Subdirectories are searched automatically. The following command reads the PDFs locally and reports selected pages, excerpt size and planned requests. It makes zero API calls.

```bash
peacock-curate scan --papers papers
```

Set `OPENAI_API_KEY` in your shell using your OpenAI API project credentials, then run:

```bash
peacock-curate run --papers papers --out output
```

Use `--max-requests 10` for a limited pilot. Rerun in the same output folder to reuse completed extraction requests and regenerate the workbook. Use a separate output folder to retain a previous run for comparison. Put custom output folders outside the repository or add their paths to `.gitignore` before committing. The command uses excerpts with the official OpenAI Responses API and sets `store=false`. The API key must have model access and billing enabled.

```bash
peacock-curate run --papers papers --out output-full --mode all
```

The default `focused` mode reads every PDF page locally and sends selected passages. `--mode all` submits the full extracted text, including results in tables or captions where the PDF exposes that text. Focused selection can miss experiments. Full-text mode can still miss figure-only or poorly extracted results, evidence in unattached supplementary files, and results whose identities are spread across distant passages. A single PDF can also be passed to `--papers` for follow-up.

For scanned pages, install Tesseract and its English language data, then add `--ocr`. This is local and runs on near-empty pages. If PyMuPDF cannot locate the data, set `TESSDATA_PREFIX` to the installed tessdata directory. Image-only figures on otherwise text-bearing pages need visual review. A supplement available only as an XLSX or CSV must be exported to PDF if you need physical page citations from this workflow.

## Outputs

| File | Contents |
| --- | --- |
| `annotations.xlsx` | **New Links** contains deduplicated new positives with the four original fields first. **Evidence** retains all mapped sources, including supporting sources for existing entries and conflicts. **Review** contains missing identifiers, ambiguous or weak evidence, and conflicts with existing labels. **Papers** reports coverage and failures. |
| `new_links.tsv` | Header and columns in Caitlin’s exact order `enhancer`, `gene`, `truelink`, `cell`. Each accepted new row has `truelink=1`. |
| `traintestsets.tsv` | The original 2,942 labels in their original order followed by the new TSV rows. |
| `run_summary.json` | Per-paper processing status, selected pages, pages without extractable text, API attempts, cache hits and reported API token usage. |

`pdf_page` counts physical pages from 1, including cover pages. `page_label` contains the embedded label when the PDF supplies one. Source columns identify the relative PDF path, any text-grounded figure or table locator, a verbatim outcome excerpt and any additional pages cited for context. The page cell links to the local PDF. The relative filename and page number remain readable if the local link breaks after moving files. When multiple papers support a row, **Evidence** preserves the separate source locations.

An exit code of 2 indicates an error or incomplete processing. Where possible the workbook and summary are still written. Inspect the **Papers** tab before using any partial result. A PDF with no passages selected in focused mode is marked `no_passages` and can be checked in full-text mode. A run with zero accepted links writes a header-only new-links TSV.

## Evidence and mapping

A new row requires primary human evidence that perturbing an endogenous enhancer changed a named target gene’s expression in a named biological context. The pipeline verifies the outcome quote against text on the reported PDF page and checks the source terms locally before mapping identifiers. Reporter activity alone, contact assays alone, eQTL associations, predictions and tests with no detected effect do not qualify. Review the page and experimental design before adopting machine-extracted rows as gold-standard training labels. In particular, an exact quote and matching registry IDs cannot establish that the model interpreted the experiment correctly.

The shipped reference uses `traintestsets`, `pantherGeneList2020.txt`, `PEREGRINEenhancers_pt1` and `PEREGRINEenhancers_pt2` copied from the supplied PEACOCK archive. They are packaged in `src/peacock_curator/data/peacock_reference.zip`. They provide the original labels, gene aliases and GRCh37/hg19 enhancer intervals. The supplied archive had no included license file. Confirm redistribution terms for the reference data before publishing the repository publicly. `--peacock` can point to the original reference ZIP or extracted directory.

- Gene symbols and supported identifiers must resolve to one exact PANTHER composite ID. Ambiguous aliases go to **Review**.
- A reported catalog enhancer ID must be present in the reference. Bare numeric paper labels do not count as PEACOCK IDs unless the paper identifies them as PEREGRINE IDs. Coordinates must identify the enhancer itself, with the assembly and convention given explicitly. Exact BED intervals are used for matching, including conversion from explicit one-based closed intervals. Coordinate overlaps and nearest neighbors are insufficient.
- For a paper reporting only GRCh38 coordinates, provide a verified crosswalk with `--catalog verified_crosswalk.tsv`. It takes tab-separated headers in this order `assembly`, `chromosome`, `start`, `end`, `enhancer`. Coordinates in this file are BED-style, zero-based and half-open. The enhancer value must be an existing PEACOCK catalog ID. The curator does not perform liftover. Unmapped links retain their source and reported coordinates for review.
- The importer preserves the original `K562_1` and `K562_2` labels and exports newly extracted K562 as `K562`. Either baseline subgroup counts as the same cell for duplicate/conflict checking. A baseline negative in a matching cell goes to **Review**.

## API usage and cost

The default official model is `gpt-6-luna` with reasoning effort set to `none`. It uses structured output, groups excerpts from one PDF per request, and caches completed requests locally in `output/.cache/`. The cache contains extraction results including quotes. `--no-cache` disables it. Request size and the output cap are configurable with `--batch-chars` and `--output-tokens`. Use `--model` or `PEACOCK_OPENAI_MODEL` to choose another official model with Responses API Structured Outputs support.

At the documented standard rates for GPT-6 Luna, 100,000 input and 10,000 output tokens cost about US$0.015 before cache discounts. The summary reports usage returned by the API and an estimated standard cost for the default model. See [OpenAI’s GPT-6 Luna model page](https://developers.openai.com/api/docs/models/gpt-6-luna).

## Verify the repository

```bash
python -m unittest discover -s tests -v
```

Tests use generated PDFs and mocked Responses API calls. They do not consume API tokens.

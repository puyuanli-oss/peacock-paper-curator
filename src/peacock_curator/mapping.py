"""Exact mappings to the original PEACOCK enhancer and PANTHER gene identifiers."""

from __future__ import annotations

import csv
import io
import re
import sqlite3
import zipfile
from collections import defaultdict
from contextlib import contextmanager
from pathlib import Path, PurePosixPath
from typing import Iterator, TextIO


BASELINE_FIELDS = ("enhancer", "gene", "truelink", "cell")
CATALOG_FIELDS = ("assembly", "chromosome", "start", "end", "enhancer")
_REFERENCE_FILES = (
    "traintestsets",
    "pantherGeneList2020.txt",
    "PEREGRINEenhancers_pt1",
    "PEREGRINEenhancers_pt2",
)
_ENHANCER_ID = re.compile(r"(?:EH37E[0-9]+|PEREGRINE(?: enhancer)?[ :]+([0-9]+))", re.I)


def _assembly(value: str) -> str:
    value = value.strip().casefold()
    if value == "hg19" or re.fullmatch(r"grch37(?:\.p[0-9]+)?", value):
        return "GRCh37"
    if value == "hg38" or re.fullmatch(r"grch38(?:\.p[0-9]+)?", value):
        return "GRCh38"
    return ""


def _chromosome(value: str) -> str:
    value = re.sub(r"^chr", "", value.strip(), flags=re.I)
    if value.upper() in {"M", "MT", "X", "Y"}:
        value = {"MT": "M"}.get(value.upper(), value.upper())
    return f"chr{value}"


def _bed_interval(start: int, end: int, convention: str) -> tuple[int, int] | None:
    kind = " ".join(re.sub(r"[-_,]", " ", convention.casefold()).split())
    if kind in {"bed", "0 based half open", "zero based half open"}:
        return (start, end) if 0 <= start < end else None
    if kind in {"1 based closed", "one based closed", "1 based inclusive", "one based inclusive"}:
        return (start - 1, end) if 1 <= start <= end else None
    return None


class PeacockMappings:
    """Resolve paper identifiers and explicitly located intervals against PEACOCK reference files."""

    def __init__(self, source: Path | None, catalog: Path | None = None):
        self.source = Path(source) if source is not None else None
        self.catalog = Path(catalog) if catalog is not None else None
        if self.catalog is not None and self.source is None:
            raise ValueError("A supplemental coordinate catalog requires the PEACOCK reference")
        self._members = self._locate_reference() if self.source is not None else {}
        self._genes: dict[str, set[str]] | None = None
        self._db: sqlite3.Connection | None = None
        self._catalog_coordinates: dict[tuple[str, str, int, int], set[str]] = {}

    def _locate_reference(self) -> dict[str, str]:
        assert self.source is not None
        if self.source.is_dir():
            roots = [self.source, *(entry for entry in self.source.iterdir() if entry.is_dir())]
            matches = [root for root in roots if all((root / name).is_file() for name in _REFERENCE_FILES)]
            if len(matches) == 1:
                return {name: str(matches[0] / name) for name in _REFERENCE_FILES}
        elif self.source.is_file():
            with zipfile.ZipFile(self.source) as archive:
                files = [PurePosixPath(item.filename) for item in archive.infolist() if not item.is_dir()]
            by_root: dict[PurePosixPath, dict[str, str]] = defaultdict(dict)
            for entry in files:
                if entry.name in _REFERENCE_FILES:
                    if entry.name in by_root[entry.parent]:
                        raise ValueError(f"Duplicate PEACOCK reference entry: {entry}")
                    by_root[entry.parent][entry.name] = str(entry)
            matches = [root for root in by_root.values() if root.keys() == set(_REFERENCE_FILES)]
            if len(matches) == 1:
                return matches[0]
        raise ValueError(f"Expected one complete PEACOCK reference directory or ZIP at {self.source}")

    @contextmanager
    def _open_reference(self, name: str) -> Iterator[TextIO]:
        assert self.source is not None
        entry = self._members[name]
        if self.source.is_dir():
            with Path(entry).open(encoding="utf-8-sig", newline="") as stream:
                yield stream
            return
        with zipfile.ZipFile(self.source) as archive:
            with io.TextIOWrapper(archive.open(entry), encoding="utf-8-sig", newline="") as stream:
                yield stream

    @property
    def baseline(self) -> list[dict[str, str]]:
        """Return the original four-column labels, in archive order."""
        if self.source is None:
            return []
        with self._open_reference("traintestsets") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if tuple(reader.fieldnames or ()) != BASELINE_FIELDS:
                raise ValueError("Unexpected PEACOCK traintestsets column names")
            rows = list(reader)
        if any(
            None in row or not all(row.values()) or row["truelink"] not in {"0", "1"}
            for row in rows
        ):
            raise ValueError("Unexpected PEACOCK traintestsets data")
        return rows

    def _gene_aliases(self) -> dict[str, set[str]]:
        aliases: dict[str, set[str]] = defaultdict(set)
        with self._open_reference("pantherGeneList2020.txt") as stream:
            for panther_id, source_aliases, _, species in csv.reader(stream, delimiter="\t"):
                if species != "Homo sapiens":
                    continue
                names = {panther_id, *source_aliases.split(",")}
                for component in panther_id.split("|")[1:]:
                    namespace, _, value = component.partition("=")
                    if namespace == "HGNC":
                        names.add(f"HGNC:{value}")
                    elif namespace in {"Ensembl", "UniProtKB"}:
                        names.add(value)
                for name in names - {""}:
                    aliases[name].add(panther_id)
        return aliases

    def gene(self, raw: str) -> tuple[str | None, str]:
        raw = raw.strip()
        if not raw:
            return None, "gene_missing"
        if self.source is None:
            return None, "peacock_reference_required"
        if self._genes is None:
            self._genes = self._gene_aliases()
        matches = self._genes.get(raw, set())
        if len(matches) == 1:
            return next(iter(matches)), ""
        if matches:
            return None, "ambiguous_panther_gene"
        return None, "gene_not_in_panther_reference"

    def _original_intervals(self) -> Iterator[tuple[str, int, int, str]]:
        for name in _REFERENCE_FILES[2:]:
            with self._open_reference(name) as stream:
                for chromosome, start, end, enhancer in csv.reader(stream, delimiter="\t"):
                    yield chromosome, int(start), int(end), enhancer

    def _coordinate_catalog(
        self, db: sqlite3.Connection,
    ) -> dict[tuple[str, str, int, int], set[str]]:
        result: dict[tuple[str, str, int, int], set[str]] = defaultdict(set)
        if self.catalog is None:
            return result
        with self.catalog.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.DictReader(stream, delimiter="\t")
            if tuple(reader.fieldnames or ()) != CATALOG_FIELDS:
                raise ValueError(f"Coordinate catalog requires these columns in order: {', '.join(CATALOG_FIELDS)}")
            for row in reader:
                try:
                    assembly = _assembly(row["assembly"])
                    chromosome = _chromosome(row["chromosome"])
                    enhancer = row["enhancer"].strip()
                    start, end = int(row["start"]), int(row["end"])
                except (AttributeError, TypeError, ValueError) as error:
                    raise ValueError(f"Invalid coordinate catalog row {reader.line_num}") from error
                if None in row or not assembly or chromosome == "chr" or not 0 <= start < end:
                    raise ValueError(f"Invalid coordinate catalog row {reader.line_num}")
                if db.execute("SELECT 1 FROM enhancer WHERE id = ?", (enhancer,)).fetchone() is None:
                    raise ValueError(f"Unknown PEACOCK enhancer {enhancer!r} on catalog row {reader.line_num}")
                result[assembly, chromosome, start, end].add(enhancer)
        return result

    def _enhancer_index(self) -> sqlite3.Connection:
        if self._db is not None:
            return self._db
        db = sqlite3.connect(":memory:")
        try:
            db.execute(
                "CREATE TABLE enhancer (chromosome TEXT, start INTEGER, end INTEGER, id TEXT PRIMARY KEY)"
            )
            db.executemany("INSERT INTO enhancer VALUES (?, ?, ?, ?)", self._original_intervals())
            db.execute("CREATE INDEX enhancer_interval ON enhancer (chromosome, start, end)")
            self._catalog_coordinates = self._coordinate_catalog(db)
        except Exception:
            db.close()
            raise
        self._db = db
        return db

    def check_catalog(self) -> None:
        """Validate the supplemental catalog before sending any API request."""
        if self.catalog is not None:
            self._enhancer_index()

    def close(self) -> None:
        if self._db is not None:
            self._db.close()
            self._db = None

    def enhancer(
        self,
        raw: str,
        *,
        chromosome: str = "",
        start: int | None = None,
        end: int | None = None,
        assembly: str = "",
        convention: str = "",
    ) -> tuple[str | None, str]:
        """Accept a catalog ID or exact, explicitly specified interval. No overlap inference."""
        if self.source is None:
            return None, "peacock_reference_required"
        reported = _ENHANCER_ID.fullmatch(raw.strip())
        mapped_id = (reported.group(1) or reported.group(0).upper()) if reported else None
        build = _assembly(assembly)
        interval = _bed_interval(start, end, convention) if start is not None and end is not None else None
        has_interval = bool(chromosome.strip() and interval is not None and build)
        if not mapped_id and not has_interval:
            if chromosome or start is not None or end is not None:
                return None, "coordinate_assembly_convention_or_interval_unresolved"
            return None, "enhancer_id_or_exact_coordinates_required"

        db = self._enhancer_index()
        id_found = mapped_id is not None and db.execute(
            "SELECT 1 FROM enhancer WHERE id = ?", (mapped_id,)
        ).fetchone() is not None
        if not has_interval:
            return (mapped_id, "") if id_found else (None, "enhancer_id_not_in_peacock_reference")

        assert interval is not None
        chrom = _chromosome(chromosome)
        matches = set(self._catalog_coordinates.get((build, chrom, *interval), ()))
        if build == "GRCh37":
            matches.update(
                row[0] for row in db.execute(
                    "SELECT id FROM enhancer WHERE chromosome = ? AND start = ? AND end = ?",
                    (chrom, *interval),
                )
            )
        if id_found:
            if (build == "GRCh37" or matches) and mapped_id not in matches:
                return None, "enhancer_id_and_coordinates_conflict"
            return mapped_id, ""
        if mapped_id and matches:
            return None, "enhancer_id_not_in_peacock_reference"
        if len(matches) == 1:
            return next(iter(matches)), ""
        if matches:
            return None, "ambiguous_peacock_enhancer_interval"
        if build == "GRCh38" and self.catalog is None:
            return None, "grch38_requires_external_coordinate_catalog"
        return None, "enhancer_interval_not_in_peacock_reference"

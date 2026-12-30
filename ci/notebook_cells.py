"""Structured Jupyter notebook maintenance with nbformat and stable cell IDs.

Use this module instead of applying raw text replacements to ``*.ipynb`` files.
It preserves existing cells, outputs, and metadata while providing exact cell-ID
lookup, insertion, and source replacement. Older notebooks receive cell IDs the
first time they are saved through :class:`NotebookEditor`.

Command-line inspection::

    python ci/notebook_cells.py list docs/tutorial/plotstyle.ipynb
    python ci/notebook_cells.py validate docs/tutorial/*.ipynb

Programmatic editing::

    from notebook_cells import NotebookEditor, code_cell, markdown_cell

    editor = NotebookEditor("docs/tutorial/example.ipynb")
    editor.insert_before("summary", [markdown_cell("new-section", "## New")])
    editor.replace_source("summary", "old text", "new text")
    editor.save()
"""
from __future__ import annotations

import argparse
import hashlib
import os
from pathlib import Path
import stat
import tempfile
from typing import Iterable, Sequence

import nbformat
from nbformat import NotebookNode


def _source_text(cell: NotebookNode) -> str:
    source = cell.get("source", "")
    return "".join(source) if isinstance(source, list) else source


def _set_source(cell: NotebookNode, source: str) -> None:
    cell["source"] = source


def markdown_cell(cell_id: str, source: str) -> NotebookNode:
    cell = nbformat.v4.new_markdown_cell(source)
    cell["id"] = cell_id
    return cell


def code_cell(cell_id: str, source: str) -> NotebookNode:
    cell = nbformat.v4.new_code_cell(source)
    cell["id"] = cell_id
    return cell


class NotebookEditor:
    """Load, edit, validate, and atomically save one notebook."""

    def __init__(self, path: os.PathLike[str] | str):
        self.path = Path(path)
        with self.path.open("r", encoding="utf-8") as handle:
            self.notebook = nbformat.read(handle, as_version=4)
        self._ensure_cell_ids()

    @property
    def cells(self) -> list[NotebookNode]:
        return self.notebook.cells

    def _ensure_cell_ids(self) -> None:
        used: set[str] = set()
        changed = False
        for index, cell in enumerate(self.cells):
            cell_id = cell.get("id")
            if isinstance(cell_id, str) and cell_id and cell_id not in used:
                used.add(cell_id)
                continue

            digest = hashlib.sha1(
                (cell.cell_type + "\0" + _source_text(cell)).encode("utf-8")
            ).hexdigest()[:10]
            base = f"cell-{index:03d}-{digest}"
            cell_id = base
            suffix = 2
            while cell_id in used:
                cell_id = f"{base}-{suffix}"
                suffix += 1
            cell["id"] = cell_id
            used.add(cell_id)
            changed = True

        if changed or self.notebook.nbformat_minor < 5:
            self.notebook.nbformat_minor = 5

    def index(self, cell_id: str) -> int:
        matches = [i for i, cell in enumerate(self.cells) if cell.get("id") == cell_id]
        if not matches:
            raise KeyError(f"Cell ID {cell_id!r} was not found in {self.path}")
        if len(matches) > 1:
            raise ValueError(f"Cell ID {cell_id!r} is duplicated in {self.path}")
        return matches[0]

    def cell(self, cell_id: str) -> NotebookNode:
        return self.cells[self.index(cell_id)]

    def source(self, cell_id: str) -> str:
        return _source_text(self.cell(cell_id))

    def has(self, cell_id: str) -> bool:
        return any(cell.get("id") == cell_id for cell in self.cells)

    def find_id(self, *, cell_type: str | None = None, prefix: str = "") -> str:
        """Resolve one existing cell ID from its current content for discovery."""
        matches = [
            cell for cell in self.cells
            if (cell_type is None or cell.cell_type == cell_type)
            and _source_text(cell).startswith(prefix)
        ]
        if len(matches) != 1:
            raise ValueError(
                f"Expected one {cell_type or 'cell'} starting with {prefix!r} "
                f"in {self.path}, found {len(matches)}"
            )
        return matches[0].id

    def _check_new_ids(self, cells: Sequence[NotebookNode]) -> None:
        ids = [cell.id for cell in cells]
        if len(ids) != len(set(ids)):
            raise ValueError("New cells contain duplicate IDs")
        existing = {cell.id for cell in self.cells}
        duplicates = existing.intersection(ids)
        if duplicates:
            raise ValueError(f"Cell IDs already exist in {self.path}: {sorted(duplicates)}")

    def insert_before(self, cell_id: str, cells: Sequence[NotebookNode]) -> None:
        self._check_new_ids(cells)
        position = self.index(cell_id)
        self.cells[position:position] = cells

    def insert_after(self, cell_id: str, cells: Sequence[NotebookNode]) -> None:
        self._check_new_ids(cells)
        position = self.index(cell_id) + 1
        self.cells[position:position] = cells

    def replace_source(self, cell_id: str, old: str, new: str) -> None:
        """Replace exactly one occurrence inside one existing cell."""
        if old == new:
            raise ValueError("old and new source must differ")
        cell = self.cell(cell_id)
        source = _source_text(cell)
        count = source.count(old)
        if count != 1:
            raise ValueError(
                f"Expected one occurrence of {old!r} in cell {cell_id!r}, found {count}"
            )
        _set_source(cell, source.replace(old, new, 1))

    def validate(self) -> None:
        nbformat.validate(self.notebook)

    def save(self) -> None:
        """Validate and atomically replace the file without changing its mode."""
        self.validate()
        original_mode = stat.S_IMODE(self.path.stat().st_mode)
        temporary_name = None
        try:
            with tempfile.NamedTemporaryFile(
                "w",
                encoding="utf-8",
                dir=self.path.parent,
                prefix=self.path.name + ".",
                suffix=".tmp",
                delete=False,
            ) as handle:
                temporary_name = handle.name
                nbformat.write(self.notebook, handle)
            os.chmod(temporary_name, original_mode)
            os.replace(temporary_name, self.path)
        finally:
            if temporary_name is not None and os.path.exists(temporary_name):
                os.unlink(temporary_name)


def validate_paths(paths: Iterable[os.PathLike[str] | str]) -> int:
    count = 0
    for path in paths:
        with Path(path).open("r", encoding="utf-8") as handle:
            notebook = nbformat.read(handle, as_version=4)
        nbformat.validate(notebook)
        print(f"valid: {path} ({len(notebook.cells)} cells)")
        count += 1
    return count


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)

    list_parser = subparsers.add_parser("list", help="List cell IDs and source previews")
    list_parser.add_argument("notebook")

    validate_parser = subparsers.add_parser("validate", help="Validate notebook structure")
    validate_parser.add_argument("notebooks", nargs="+")

    normalize_parser = subparsers.add_parser(
        "normalize", help="Persist cell IDs and upgrade legacy notebook metadata"
    )
    normalize_parser.add_argument("notebooks", nargs="+")

    args = parser.parse_args(argv)
    if args.command == "list":
        editor = NotebookEditor(args.notebook)
        for index, cell in enumerate(editor.cells):
            first_line = _source_text(cell).splitlines()[0] if _source_text(cell) else ""
            print(f"{index:03d}  {cell.id}  {cell.cell_type:8s}  {first_line[:90]}")
        return 0

    if args.command == "normalize":
        for path in args.notebooks:
            editor = NotebookEditor(path)
            editor.save()
            print(f"normalized: {path} ({len(editor.cells)} cells)")
        return 0

    validate_paths(args.notebooks)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

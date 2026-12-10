#!/usr/bin/env python3
"""validate-library.py — schema validation + policy lint for the ESD standard library.

Checks every library file (grids/, regridding/, reprojection/, problems/) against:
  - the ESS JSON schema ($ESS_ROOT/esm-schema.json), and
  - the repo's policy lint (AGENTS.md "Metadata and tags contract"):

    L001  exactly one `esd:` kind tag (grid|stencil|rule|regrid|reproject|problem)
    L002  required prefix tags present for the kind
    L003  name agreement: filename stem == metadata.name == sole operators
          key (esd:grid: file is grid.<ext> and metadata.name == parent directory name).
          esd:regrid / esd:reproject files factor one operation into several
          templates (weight/normalize/apply stages; forward/inverse pairs plus
          helper fragments), so they may declare multiple templates: every key
          must be the stem or prefixed "<stem>_"
    L004  every `grid:` tag resolves to grids/<name>/grid.<ext> with matching metadata.name
    L005  stencils/rules live under the grid directory their `grid:` tag names
    L006  a rule's makearray regions tile the axes named by its `axes:` tag exactly
          (`axes:none` declares a rank-0 output, which must not be a makearray)
          (checked by folding metaparameter bounds at sampled sizes — no evaluation
          of any model math)
    L007  kind/payload agreement: grid|stencil|rule|regrid|reproject are pure
          template-library files; problem files carry models
    L008  esm version matches the ESS schema's $id (see esm_version())
    L009  each name is written in one document format: no two of foo.esm,
          foo.typ, foo.md side by side

A library file is any ESM document under the library directories: JSON
(`.esm`), Typst (`.typ`) or Markdown (`.md`), read in the format its extension
names (esm-spec §1.2.1; scripts/esd_documents.py). Typst and Markdown files are
decoded by EarthSciAST's own readers (from $ESS_ROOT, like the runners), so
every check below sees the same JSON document whatever the source format.

Usage:
  validate-library.py               validate + lint the library (exit 1 on findings)
  validate-library.py --invalid     check tests/invalid/lint/ fixtures against
                                    tests/invalid/lint/expected_errors.json

Requires: jsonschema, plus EarthSciAST's Python dependencies when the library
holds Typst or Markdown documents (pip install -e $ESS_ROOT/pkg/earthsci-ast-py
installs both; CI does that).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO / "scripts"))
from esd_documents import documents, duplicate_stems, read_document  # noqa: E402

LIBRARY_DIRS = ("grids", "regridding", "reprojection", "problems")
KINDS = ("grid", "stencil", "rule", "regrid", "reproject", "problem")
REQUIRED_TAGS = {
    "grid": ["family:"],
    "stencil": ["family:", "grid:", "op:"],
    "rule": ["family:", "grid:", "op:", "order:", "bc:", "axes:"],
    "regrid": ["method:"],
    "reproject": ["crs:"],
    "problem": ["grid:"],
}
COMPONENT_KEYS = ("models", "reaction_systems", "data_sources", "coupling", "domain")
# Sampled sizes for L006 metaparameter folding. Rules must tile for every size at or
# above the smallest stencil-supporting grid; one even and one odd sample catches
# parity mistakes in region arithmetic.
SAMPLE_SIZES = (16, 17)
MAX_COVERAGE_CELLS = 1_000_000


def esm_version() -> str:
    """The `esm` version every library file must declare (L008).

    Read from the ESS schema's `$id` rather than hardcoded here: the previous
    hardcode ("0.8.0") silently outlived four spec revisions and only surfaced
    when 1.0.0 rejected the whole corpus. Deriving it means an ESS bump shows
    up as a lint finding on the FILES, not as a stale constant in this script.
    """
    schema_id = load_json(ess_root() / "esm-schema.json")["$id"]
    # https://earthsciml.org/schemas/esm/<version>/esm.schema.json
    return schema_id.rstrip("/").split("/")[-2]



_ESS_ROOT: Path | None = None


def ess_root() -> Path:
    global _ESS_ROOT
    if _ESS_ROOT is not None:
        return _ESS_ROOT
    out = subprocess.run(
        [str(REPO / "scripts" / "ess-locate.sh")], capture_output=True, text=True
    )
    if out.returncode != 0:
        sys.stderr.write(out.stderr)
        sys.exit(2)
    _ESS_ROOT = Path(out.stdout.strip())
    # Typst / Markdown documents are read by EarthSciAST's own readers, taken
    # from this checkout rather than whatever earthsci_ast is installed.
    sys.path.insert(0, str(_ESS_ROOT / "pkg" / "earthsci-ast-py" / "src"))
    return _ESS_ROOT


def load_json(path: Path):
    with open(path) as f:
        return json.load(f)


def load_document(path: Path) -> dict:
    """The document at `path` in whichever format it is written, or a
    {"__parse_error__": …} stand-in the lint reports as PARSE."""
    if path.suffix != ".esm":
        ess_root()  # puts EarthSciAST's readers on sys.path
    try:
        return read_document(path)
    except ValueError as e:  # JSONDecodeError, or EarthSciAST's ParseError
        return {"__parse_error__": f"{type(e).__name__}: {e}"}


class Findings:
    def __init__(self) -> None:
        self.items: list[tuple[str, str, str]] = []  # (relpath, code, message)

    def add(self, path: Path, code: str, message: str) -> None:
        self.items.append((str(path.relative_to(REPO)), code, message))

    def report(self) -> int:
        for relpath, code, message in self.items:
            print(f"{relpath}: {code}: {message}")
        print(f"{len(self.items)} finding(s)")
        return 1 if self.items else 0


def prefix_tags(doc: dict) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for tag in doc.get("metadata", {}).get("tags", []):
        if ":" in tag:
            prefix, value = tag.split(":", 1)
            out.setdefault(prefix, []).append(value)
    return out


def fold(expr, bindings: dict[str, int]) -> int:
    """Fold a metaparameter expression to an int (spec §9.7.6 grammar)."""
    if isinstance(expr, bool) or not isinstance(expr, (int, str, dict)):
        raise ValueError(f"not a metaparameter expression: {expr!r}")
    if isinstance(expr, int):
        return expr
    if isinstance(expr, str):
        if expr not in bindings:
            raise ValueError(f"unbound metaparameter {expr!r}")
        return bindings[expr]
    op, args = expr.get("op"), [fold(a, bindings) for a in expr.get("args", [])]
    if op == "+":
        return sum(args)
    if op == "-":
        return -args[0] if len(args) == 1 else args[0] - sum(args[1:])
    if op == "*":
        r = 1
        for a in args:
            r *= a
        return r
    if op == "/":
        r = args[0]
        for a in args[1:]:
            if a == 0 or r % a != 0:
                raise ValueError(f"inexact division {r}/{a}")
            r //= a
        return r
    raise ValueError(f"bad metaparameter op {op!r}")


def find_makearray_bodies(doc: dict):
    """Yield (template_name, makearray_node) for every rule template whose body is a makearray.

    Match-less rule templates count too: a boundary frame shared by several
    match rules (applied from their bodies, e.g. cartesian_uniform_2d's
    weno5_eno1_D1x_extrapolate_frame) carries the regions those rules tile
    with, so it is where the tiling must be checked."""
    for name, entry in (doc.get("operators") or {}).items():
        if isinstance(entry.get("body"), dict):
            body = entry["body"]
            if body.get("op") == "makearray":
                yield name, body


class Library:
    """The discovered library: files, parsed docs, and the grid registry."""

    def __init__(self) -> None:
        self.files: list[Path] = []
        for d in LIBRARY_DIRS:
            base = REPO / d
            self.files.extend(documents(base, recursive=True))
        # Mesh-data files (grids/*/mesh/) are fixture data, not lintable library
        # entries; they are schema-validated only. The exclusion is scoped to a
        # mesh SUBDIRECTORY of a grid: the segment before the `mesh` part is a
        # grid directory, so a grid whose own directory is named `mesh`
        # (grids/mesh/grid.esm, the CMEPS mediator budget grid) is a library
        # entry like any other.
        self.entries = [
            p for p in self.files
            if "mesh" not in p.parts
            or p.parts[p.parts.index("mesh") - 1] == "grids"
        ]
        self.docs: dict[Path, dict] = {}
        for p in self.files:
            self.docs[p] = load_document(p)
        self.grids: dict[str, Path] = {}
        for p in self.entries:
            doc = self.docs[p]
            if p.stem == "grid" and "__parse_error__" not in doc:
                name = doc.get("metadata", {}).get("name", "")
                self.grids[name] = p


def lint_file(path: Path, lib: Library, findings: Findings) -> None:
    doc = lib.docs[path]
    if "__parse_error__" in doc:
        findings.add(path, "PARSE", doc["__parse_error__"])
        return
    meta = doc.get("metadata", {})
    tags = prefix_tags(doc)
    stem = path.stem

    expected_esm = esm_version()
    if doc.get("esm") != expected_esm:
        findings.add(path, "L008", f"esm version {doc.get('esm')!r}, expected {expected_esm!r}")

    kinds = tags.get("esd", [])
    if len(kinds) != 1 or kinds[0] not in KINDS:
        findings.add(path, "L001", f"expected exactly one esd: kind tag, got {kinds}")
        return
    kind = kinds[0]

    for req in REQUIRED_TAGS[kind]:
        if req.rstrip(":") not in tags:
            findings.add(path, "L002", f"esd:{kind} requires a `{req}` tag")

    # L003 — name agreement.
    name = meta.get("name", "")
    templates = doc.get("operators") or {}
    if kind == "grid":
        if stem != "grid":
            findings.add(path, "L003", "esd:grid files must be named grid.<ext>")
        if name != path.parent.name:
            findings.add(
                path, "L003",
                f"metadata.name {name!r} != grid directory {path.parent.name!r}",
            )
    elif kind == "problem":
        if name != stem:
            findings.add(path, "L003", f"metadata.name {name!r} != filename stem {stem!r}")
    else:
        if name != stem:
            findings.add(path, "L003", f"metadata.name {name!r} != filename stem {stem!r}")
        if kind in ("regrid", "reproject"):
            # Multi-template libraries: a regrid factors into weight/normalize/
            # apply stage templates and a reprojection carries forward/inverse
            # component pairs (plus helper fragments), so these kinds may declare
            # several templates — every key must be the stem or stem-prefixed.
            bad = [t for t in templates if t != name and not t.startswith(name + "_")]
            if not templates or bad:
                findings.add(
                    path, "L003",
                    f"expected operators keys equal to {name!r} or prefixed "
                    f"'{name}_', got {bad or list(templates)}",
                )
        elif list(templates) != [name]:
            findings.add(
                path, "L003",
                f"expected sole operators key {name!r}, got {list(templates)}",
            )

    # L007 — kind/payload agreement.
    present = [k for k in COMPONENT_KEYS if k in doc]
    if kind == "problem":
        if "models" not in doc:
            findings.add(path, "L007", "esd:problem files must carry models")
    else:
        if present:
            findings.add(path, "L007", f"esd:{kind} must be a pure library file; found {present}")
        if not templates:
            findings.add(path, "L007", f"esd:{kind} must declare operators")

    # L004 / L005 — grid resolution and placement.
    for grid_name in tags.get("grid", []):
        grid_path = lib.grids.get(grid_name)
        if grid_path is None:
            findings.add(path, "L004", f"grid:{grid_name} does not resolve to a grids/*/grid.<ext>")
        elif kind in ("stencil", "rule") and grid_path.parent not in path.parents:
            findings.add(
                path, "L005",
                f"esd:{kind} tagged grid:{grid_name} must live under {grid_path.parent.relative_to(REPO)}/",
            )

    if kind == "rule":
        lint_rule_regions(path, doc, tags, lib, findings)


def lint_rule_regions(path: Path, doc: dict, tags, lib: Library, findings: Findings) -> None:
    """L006 — makearray regions tile the axes named by the rule's axes: tag."""
    grid_names = tags.get("grid", [])
    axes_decl = tags.get("axes", [])
    if not grid_names or not axes_decl:
        return  # L002 already fired
    if axes_decl[0] == "none":
        # A rank-0 rule (a full reduction such as a whole-column integral) has
        # no output axes to tile, so it declares `axes:none` instead of
        # misnaming the reduced axis. It must then not assemble a makearray.
        for tmpl_name, _ in find_makearray_bodies(doc):
            findings.add(
                path, "L006",
                f"{tmpl_name}: axes:none (rank-0 output) but the body is a makearray",
            )
        return
    grid_path = lib.grids.get(grid_names[0])
    if grid_path is None:
        return  # L004 already fired
    grid = lib.docs[grid_path]
    axes = axes_decl[0].split(",") if axes_decl else []
    # An axis may be declared by the rule itself rather than the grid: a passive
    # operand axis the grid geometry knows nothing about (e.g. cice_bgrid's
    # `layer`), exported by the rule file so a consumer can bind its size and
    # rename it at the import edge (esm-spec 9.7.7). Rule-local declarations
    # shadow the grid's, mirroring the rule's own resolution scope.
    index_sets = {**(grid.get("index_sets") or {}), **(doc.get("index_sets") or {})}
    sizes_expr = {}
    for ax in axes:
        decl = index_sets.get(ax)
        if not isinstance(decl, dict) or decl.get("kind") != "interval":
            findings.add(
                path, "L006",
                f"axes:{ax} is not an interval index set of grid {grid_names[0]} or of the rule",
            )
            return
        sizes_expr[ax] = decl.get("size")
    metaparams = list(
        dict.fromkeys([*(grid.get("metaparameters") or {}), *(doc.get("metaparameters") or {})])
    )

    for tmpl_name, makearray in find_makearray_bodies(doc):
        regions = makearray.get("regions", [])
        if any(len(region) != len(axes) for region in regions):
            findings.add(
                path, "L006",
                f"{tmpl_name}: region rank != len(axes:{','.join(axes)})",
            )
            continue
        for sample in SAMPLE_SIZES:
            bindings = {m: sample for m in metaparams}
            try:
                sizes = [fold(sizes_expr[ax], bindings) for ax in axes]
                boxes = [
                    [(fold(lo, bindings), fold(hi, bindings)) for lo, hi in region]
                    for region in regions
                ]
            except ValueError as e:
                findings.add(path, "L006", f"{tmpl_name}: fold failed at size {sample}: {e}")
                break
            cells = 1
            for s in sizes:
                cells *= s
            if cells > MAX_COVERAGE_CELLS:
                continue
            covered = bytearray(cells)
            ok = True
            for box in boxes:
                idxs = [range(lo, hi + 1) for lo, hi in box]
                if any((lo < 1 or hi > size or lo > hi) for (lo, hi), size in zip(box, sizes)):
                    findings.add(
                        path, "L006",
                        f"{tmpl_name}: region {box} exceeds axis extents {sizes} at size {sample}",
                    )
                    ok = False
                    break
                # Mark coverage.
                def mark(dim: int, flat: int) -> None:
                    if dim == len(idxs):
                        covered[flat] = 1
                        return
                    stride = 1
                    for s in sizes[dim + 1:]:
                        stride *= s
                    for i in idxs[dim]:
                        mark(dim + 1, flat + (i - 1) * stride)
                mark(0, 0)
            if ok and not all(covered):
                gaps = covered.count(0)
                findings.add(
                    path, "L006",
                    f"{tmpl_name}: regions leave {gaps} uncovered cell(s) at size {sample} "
                    f"(axes {axes}, sizes {sizes})",
                )
                break


def validate_schema(files: dict[Path, dict], findings: Findings) -> None:
    try:
        import jsonschema
    except ImportError:
        sys.stderr.write(
            "error: jsonschema not importable; pip install jsonschema "
            "(or run with the EarthSciAST venv python)\n"
        )
        sys.exit(2)
    schema = load_json(ess_root() / "esm-schema.json")
    validator = jsonschema.Draft202012Validator(schema)
    for path, doc in files.items():
        if "__parse_error__" in doc:
            continue  # PARSE finding handled by lint
        for err in validator.iter_errors(doc):
            findings.add(path, "SCHEMA", f"{'/'.join(map(str, err.path))}: {err.message[:200]}")


def run_validate() -> int:
    lib = Library()
    findings = Findings()
    validate_schema(lib.docs, findings)
    for stem, paths in duplicate_stems(lib.files).items():
        for p in paths:
            findings.add(
                p, "L009",
                f"{stem.name} is written in several formats: "
                + ", ".join(q.name for q in paths),
            )
    for path in lib.entries:
        lint_file(path, lib, findings)
    print(f"validated {len(lib.files)} file(s) ({len(lib.entries)} library entries)")
    return findings.report()


def run_invalid() -> int:
    base = REPO / "tests" / "invalid" / "lint"
    expected = load_json(base / "expected_errors.json")
    lib = Library()
    failures = 0
    for rel, spec in sorted(expected.items()):
        path = base / rel
        findings = Findings()
        if not path.exists():
            print(f"MISSING fixture {rel}")
            failures += 1
            continue
        lib.docs[path] = load_document(path)
        lint_file(path, lib, findings)
        got = {code for _, code, _ in findings.items}
        want = set(spec["codes"])
        if not want <= got:
            print(f"FAIL {rel}: expected codes {sorted(want)}, got {sorted(got)}")
            failures += 1
        else:
            print(f"ok   {rel}: {sorted(want)}")
    print(f"{len(expected)} fixture(s), {failures} failure(s)")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(run_invalid() if "--invalid" in sys.argv else run_validate())

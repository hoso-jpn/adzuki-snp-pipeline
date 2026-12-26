#!/usr/bin/env python3
"""Issue #75: build and check the Apptainer/Singularity images a run needs.

A host-side helper for `-profile apptainer` / `-profile singularity`; no
pipeline process calls it. Every container this pipeline runs is pinned by
digest, either as a literal `container '<image>@sha256:<64 hex>'` directive
or through `params.containers` in `conf/containers.config`. This script reads
those references from the repository itself, so the list cannot drift from
what the processes declare, and:

- `list`   prints each reference with the file name Nextflow looks for in its
           image cache directory;
- `build`  runs `apptainer build <cache>/<file> docker://<reference>` for each
           missing image (on a host with registry access) and records the
           SIF's SHA-256 next to its reference in `apptainer_images.tsv`;
- `verify` checks, without network access, that the cache directory holds
           every image and that each file still has the recorded SHA-256.

Nextflow's cache file name is the reference with every ':' and '/' replaced
by '-', plus '.img' -- the name Nextflow 26.04.6 printed for, and then used
without pulling from, a pre-placed file in `apptainer.cacheDir` (docs/apptainer.md).

Run with: python3 bin/apptainer_images.py {list,build,verify} --help
"""

from __future__ import annotations

import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[1]
CONTAINERS_CONFIG = Path("conf/containers.config")
PROCESS_SOURCES = ("main.nf", "modules", "subworkflows", "workflows")
MANIFEST_NAME = "apptainer_images.tsv"
MANIFEST_HEADER = ("image_reference", "cache_file", "sif_sha256")

PINNED_REFERENCE_RE = re.compile(r"^[a-z0-9][a-z0-9._/-]*:[A-Za-z0-9._-]+@sha256:[0-9a-f]{64}$")
CONTAINER_DIRECTIVE_RE = re.compile(r"^\s*container\s+(.+?)\s*$", re.MULTILINE)
LITERAL_RE = re.compile(r"^'([^']*)'$")
PARAMS_RE = re.compile(r"^params\.containers\.([A-Za-z_][A-Za-z0-9_]*)$")
CONFIG_ENTRY_RE = re.compile(r"^\s*([A-Za-z_][A-Za-z0-9_]*)\s*:\s*'([^']*)'\s*,?\s*$", re.MULTILINE)


class ImageListError(ValueError):
    """A container directive is not a digest-pinned reference this tool can build."""


def cache_file_name(reference: str) -> str:
    """File name Nextflow expects in its Apptainer/Singularity cache directory."""
    name = reference.removeprefix("docker://")
    return name.replace(":", "-").replace("/", "-") + ".img"


def _require_pinned(reference: str, where: str) -> str:
    if not PINNED_REFERENCE_RE.match(reference):
        raise ImageListError(f"{where}: container is not pinned by @sha256 digest: {reference!r}")
    return reference


def configured_containers(root: Path = REPO_ROOT) -> dict[str, str]:
    """`params.containers` from conf/containers.config, by key."""
    text = (root / CONTAINERS_CONFIG).read_text(encoding="utf-8")
    block = re.search(r"containers\s*=\s*\[(.*?)\]", text, re.DOTALL)
    if block is None:
        raise ImageListError(f"{CONTAINERS_CONFIG}: no `containers = [...]` map")
    entries = dict(CONFIG_ENTRY_RE.findall(block.group(1)))
    if not entries:
        raise ImageListError(f"{CONTAINERS_CONFIG}: the containers map is empty")
    return {
        key: _require_pinned(value, f"{CONTAINERS_CONFIG} containers.{key}")
        for key, value in entries.items()
    }


def _process_source_files(root: Path) -> list[Path]:
    files: list[Path] = []
    for source in PROCESS_SOURCES:
        path = root / source
        files.extend(sorted(path.rglob("*.nf")) if path.is_dir() else [path])
    return [path for path in files if path.is_file()]


def required_images(root: Path = REPO_ROOT) -> list[str]:
    """Every distinct container reference the pipeline's processes declare."""
    configured = configured_containers(root)
    references: set[str] = set()
    for path in _process_source_files(root):
        text = path.read_text(encoding="utf-8")
        for match in CONTAINER_DIRECTIVE_RE.finditer(text):
            expression = match.group(1)
            where = f"{path.relative_to(root)}:{text.count(chr(10), 0, match.start()) + 1}"
            literal = LITERAL_RE.match(expression)
            parameter = PARAMS_RE.match(expression)
            if literal:
                references.add(_require_pinned(literal.group(1), where))
            elif parameter:
                key = parameter.group(1)
                if key not in configured:
                    raise ImageListError(f"{where}: params.containers.{key} is not configured")
                references.add(configured[key])
            else:
                raise ImageListError(f"{where}: unsupported container expression {expression!r}")
    if not references:
        raise ImageListError("no container directives found")
    return sorted(references)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return f"sha256:{digest.hexdigest()}"


def read_manifest(cache_dir: Path) -> dict[str, tuple[str, str]]:
    path = cache_dir / MANIFEST_NAME
    if not path.is_file():
        return {}
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or tuple(lines[0].split("\t")) != MANIFEST_HEADER:
        raise ImageListError(f"{path}: unexpected header")
    records: dict[str, tuple[str, str]] = {}
    for number, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != len(MANIFEST_HEADER) or fields[0] in records:
            raise ImageListError(f"{path}:{number}: malformed or duplicated row")
        records[fields[0]] = (fields[1], fields[2])
    return records


def write_manifest(cache_dir: Path, records: dict[str, tuple[str, str]]) -> None:
    rows = ["\t".join(MANIFEST_HEADER)]
    rows.extend("\t".join((reference, *records[reference])) for reference in sorted(records))
    temporary = cache_dir / f".{MANIFEST_NAME}.tmp"
    temporary.write_text("\n".join(rows) + "\n", encoding="utf-8")
    os.replace(temporary, cache_dir / MANIFEST_NAME)


def verify(cache_dir: Path, references: list[str]) -> list[str]:
    """Problems that would make an offline run pull or use an unrecorded image."""
    recorded = read_manifest(cache_dir)
    problems = []
    for reference in references:
        name = cache_file_name(reference)
        path = cache_dir / name
        if not path.is_file():
            problems.append(f"missing {name} (for {reference})")
            continue
        entry = recorded.get(reference)
        if entry is None:
            problems.append(f"{name} has no recorded SHA-256 in {MANIFEST_NAME}")
        elif entry[0] != name or entry[1] != sha256_file(path):
            problems.append(f"{name} does not match its recorded SHA-256")
    return problems


def build(cache_dir: Path, references: list[str], *, executable: str, rebuild: bool) -> None:
    if shutil.which(executable) is None:
        raise SystemExit(f"error: {executable!r} not found on PATH")
    cache_dir.mkdir(parents=True, exist_ok=True)
    records = read_manifest(cache_dir)
    for reference in references:
        target = cache_dir / cache_file_name(reference)
        if target.exists() and not rebuild:
            print(f"keep  {target.name}")
        else:
            partial = target.with_name(target.name + ".building")
            partial.unlink(missing_ok=True)
            print(f"build {target.name}", flush=True)
            subprocess.run(
                [executable, "build", str(partial), f"docker://{reference}"],
                check=True,
            )
            os.replace(partial, target)
        records[reference] = (target.name, sha256_file(target))
        write_manifest(cache_dir, records)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("list", help="print each image reference and its cache file name")
    build_parser = commands.add_parser("build", help="build missing SIF images into a cache")
    verify_parser = commands.add_parser("verify", help="check a cache offline")
    for command in (build_parser, verify_parser):
        command.add_argument("--cache-dir", type=Path, required=True)
    build_parser.add_argument(
        "--executable",
        default="apptainer",
        help="apptainer (default) or singularity",
    )
    build_parser.add_argument(
        "--rebuild", action="store_true", help="rebuild images that already exist"
    )
    args = parser.parse_args(argv)

    try:
        references = required_images()
        if args.command == "list":
            print("image_reference\tcache_file")
            for reference in references:
                print(f"{reference}\t{cache_file_name(reference)}")
            return 0
        if args.command == "build":
            build(args.cache_dir, references, executable=args.executable, rebuild=args.rebuild)
        problems = verify(args.cache_dir, references)
    except ImageListError as error:
        print(f"error: {error}", file=sys.stderr)
        return 1
    for problem in problems:
        print(f"error: {problem}", file=sys.stderr)
    if not problems:
        print(f"ok: {len(references)} images present and matching {MANIFEST_NAME}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())

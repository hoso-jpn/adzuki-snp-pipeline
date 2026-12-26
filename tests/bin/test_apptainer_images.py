"""Issue #75: Apptainer/Singularity profile and the offline image cache helper.

`bin/apptainer_images.py` derives the image list from the repository's own
container directives, so these tests pin three things: every process image is
digest-pinned and listed, the cache file names are the ones Nextflow looks
for, and `build`/`verify` agree on what an offline run needs. The profile
itself is plain Groovy config; `tests/scripts/check_apptainer_profile.py`
checks what Nextflow resolves from it.

Run with: python3 -m unittest discover -s tests/bin -v
"""

from __future__ import annotations

import contextlib
import importlib.util
import io
import os
import re
import shutil
import stat
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
BIN_DIR = REPO_ROOT / "bin"

spec = importlib.util.spec_from_file_location("apptainer_images", BIN_DIR / "apptainer_images.py")
assert spec is not None and spec.loader is not None
images = importlib.util.module_from_spec(spec)
sys.modules["apptainer_images"] = images
spec.loader.exec_module(images)

BCFTOOLS = (
    "quay.io/biocontainers/bcftools:1.24--h118bc1c_2"
    "@sha256:a3e0d3007ffe325c409b398f660840a3e7574d076219c6e82fc994ced87d47c3"
)
# Printed by Nextflow 26.04.6 ("Pulling Apptainer image ... [cache <dir>/<name>]")
# for the reference above, and then used without a pull once the file existed.
BCFTOOLS_CACHE_FILE = (
    "quay.io-biocontainers-bcftools-1.24--h118bc1c_2"
    "@sha256-a3e0d3007ffe325c409b398f660840a3e7574d076219c6e82fc994ced87d47c3.img"
)


def _write_repo(root: Path, module_directive: str, *, config_key: str = "python") -> None:
    (root / "conf").mkdir(parents=True)
    (root / "modules").mkdir()
    (root / "conf" / "containers.config").write_text(
        "params {\n    containers = [\n"
        f"        {config_key}: 'python:3.12@sha256:{'a' * 64}',\n"
        "    ]\n}\n",
        encoding="utf-8",
    )
    (root / "modules" / "one.nf").write_text(
        f"process ONE {{\n    {module_directive}\n    script:\n    'true'\n}}\n",
        encoding="utf-8",
    )


class RequiredImagesTests(unittest.TestCase):
    def test_every_repository_image_is_pinned_and_listed(self) -> None:
        references = images.required_images()
        self.assertEqual(references, sorted(set(references)))
        for reference in references:
            self.assertRegex(reference, r"@sha256:[0-9a-f]{64}$")
        configured = images.configured_containers()
        self.assertEqual(set(configured), {"bcftools", "gatk", "python"})
        self.assertTrue(set(configured.values()) <= set(references))
        self.assertIn(BCFTOOLS, references)

    def test_list_covers_every_container_directive_literal(self) -> None:
        literals = set()
        for source in images.PROCESS_SOURCES:
            path = REPO_ROOT / source
            files = path.rglob("*.nf") if path.is_dir() else [path]
            for file in files:
                text = file.read_text(encoding="utf-8")
                literals.update(re.findall(r"^\s*container\s+'([^']+)'", text, re.MULTILINE))
        self.assertTrue(literals)
        self.assertTrue(literals <= set(images.required_images()))

    def test_cache_file_name_matches_nextflow(self) -> None:
        self.assertEqual(images.cache_file_name(BCFTOOLS), BCFTOOLS_CACHE_FILE)
        self.assertEqual(images.cache_file_name("docker://" + BCFTOOLS), BCFTOOLS_CACHE_FILE)

    def test_unpinned_or_unknown_container_is_refused(self) -> None:
        cases = {
            "container 'python:3.12'": "not pinned",
            "container params.containers.samtools": "not configured",
            'container "${params.image}"': "unsupported container expression",
        }
        for directive, message in cases.items():
            with self.subTest(directive=directive), tempfile.TemporaryDirectory() as scratch:
                root = Path(scratch)
                _write_repo(root, directive)
                with self.assertRaisesRegex(images.ImageListError, message):
                    images.required_images(root)


class CacheTests(unittest.TestCase):
    def setUp(self) -> None:
        self.cache = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, self.cache)
        self.references = [BCFTOOLS, f"python:3.12@sha256:{'b' * 64}"]

    def _fake_executable(self) -> Path:
        """Stand-in for `apptainer build <file> docker://<ref>`: writes the reference."""
        directory = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, directory)
        script = directory / "fake-apptainer"
        script.write_text(
            f"#!{sys.executable}\n"
            "import sys\n"
            "assert sys.argv[1] == 'build' and sys.argv[3].startswith('docker://')\n"
            "open(sys.argv[2], 'w').write(sys.argv[3])\n",
            encoding="utf-8",
        )
        script.chmod(script.stat().st_mode | stat.S_IXUSR)
        return script

    def test_build_then_verify_offline(self) -> None:
        executable = self._fake_executable()
        with contextlib.redirect_stdout(io.StringIO()):
            images.build(self.cache, self.references, executable=str(executable), rebuild=False)
        self.assertEqual(images.verify(self.cache, self.references), [])
        recorded = images.read_manifest(self.cache)
        self.assertEqual(recorded[BCFTOOLS][0], BCFTOOLS_CACHE_FILE)
        self.assertEqual(
            (self.cache / BCFTOOLS_CACHE_FILE).read_text(encoding="utf-8"),
            "docker://" + BCFTOOLS,
        )
        self.assertFalse(list(self.cache.glob("*.building")))

        # An existing image is kept, not rebuilt, unless asked.
        (self.cache / BCFTOOLS_CACHE_FILE).write_text("kept", encoding="utf-8")
        with contextlib.redirect_stdout(io.StringIO()):
            images.build(self.cache, self.references, executable=str(executable), rebuild=False)
        self.assertEqual((self.cache / BCFTOOLS_CACHE_FILE).read_text(), "kept")
        self.assertEqual(images.verify(self.cache, self.references), [])

    def test_verify_reports_missing_unrecorded_and_changed_images(self) -> None:
        self.assertEqual(len(images.verify(self.cache, self.references)), 2)
        for reference in self.references:
            (self.cache / images.cache_file_name(reference)).write_text("x")
        problems = images.verify(self.cache, self.references)
        self.assertTrue(all("no recorded SHA-256" in problem for problem in problems))
        images.write_manifest(
            self.cache,
            {
                reference: (
                    images.cache_file_name(reference),
                    images.sha256_file(self.cache / images.cache_file_name(reference)),
                )
                for reference in self.references
            },
        )
        self.assertEqual(images.verify(self.cache, self.references), [])
        (self.cache / BCFTOOLS_CACHE_FILE).write_text("changed")
        self.assertEqual(
            images.verify(self.cache, self.references),
            [f"{BCFTOOLS_CACHE_FILE} does not match its recorded SHA-256"],
        )

    def test_cli_verify_exit_status(self) -> None:
        with contextlib.redirect_stderr(io.StringIO()) as errors:
            status = images.main(["verify", "--cache-dir", str(self.cache)])
        self.assertEqual(status, 1)
        self.assertIn("missing", errors.getvalue())

    def test_build_requires_the_executable(self) -> None:
        with self.assertRaises(SystemExit):
            images.build(
                self.cache,
                self.references,
                executable=os.path.join(str(self.cache), "absent-apptainer"),
                rebuild=False,
            )


class DocumentationTests(unittest.TestCase):
    def test_docs_table_matches_the_repository_images(self) -> None:
        text = (REPO_ROOT / "docs" / "apptainer.md").read_text(encoding="utf-8")
        rows = dict(
            re.findall(
                r"^\| `([^`]+@sha256:[0-9a-f]{64})` \| `([^`]+\.img)` \|$", text, re.MULTILINE
            )
        )
        self.assertEqual(
            rows,
            {
                reference: images.cache_file_name(reference)
                for reference in images.required_images()
            },
        )


class ProfileTextTests(unittest.TestCase):
    """The profiles enable one engine each and switch Docker off."""

    def _profile(self, name: str) -> str:
        text = (REPO_ROOT / "nextflow.config").read_text(encoding="utf-8")
        match = re.search(rf"^    {name} \{{\n(.*?)^    \}}", text, re.MULTILINE | re.DOTALL)
        self.assertIsNotNone(match, name)
        assert match is not None
        return match.group(1)

    def test_apptainer_and_singularity_profiles(self) -> None:
        for engine, other in (("apptainer", "singularity"), ("singularity", "apptainer")):
            with self.subTest(engine=engine):
                body = self._profile(engine)
                self.assertRegex(body, rf"{engine}\.enabled\s*=\s*true")
                self.assertRegex(body, rf"{engine}\.autoMounts\s*=\s*true")
                self.assertRegex(body, r"docker\.enabled\s*=\s*false")
                self.assertRegex(body, rf"{other}\.enabled\s*=\s*false")
                # Container references stay registry digests: no profile-level
                # override that would put a host path into task.container.
                self.assertNotIn("container", body.replace(f"{engine}.", ""))


if __name__ == "__main__":
    unittest.main()

"""Each resume assertion must read that invocation's trace, preserving history."""

import importlib.util
import subprocess
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

SCRIPT = Path(__file__).resolve().parents[1] / "scripts/check_issue69_resume.py"
SPEC = importlib.util.spec_from_file_location("resume_regression", SCRIPT)
resume_regression = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(resume_regression)


class ResumeInvocationTests(unittest.TestCase):
    def test_changed_input_check_cannot_read_the_previous_cached_trace(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            statuses = iter(["CACHED", "COMPLETED"])
            log_names = []

            def nextflow(command, **kwargs):
                trace = Path(command[command.index("-with-trace") + 1])
                # Reproduce Nextflow's refusal to overwrite an existing trace.
                if not trace.exists():
                    trace.write_text(
                        "name\tstatus\nADZUKI_SNP_PIPELINE:FASTP (sample:group)\t"
                        + next(statuses)
                        + "\n"
                    )
                log_names.append(kwargs["stdout"].name)
                return subprocess.CompletedProcess(command, 0)

            with patch.object(resume_regression.subprocess, "run", side_effect=nextflow):
                first = resume_regression.run_pipeline(
                    root, "interrupted", root / "samples.csv", resume=True
                )[2]
                second = resume_regression.run_pipeline(
                    root, "interrupted", root / "samples.csv", resume=True
                )[2]
            self.assertNotEqual(first, second)
            self.assertIn("\tCACHED\n", first.read_text())
            self.assertIn("\tCOMPLETED\n", second.read_text())
            self.assertNotEqual(log_names[0], log_names[1])
            self.assertTrue(all(Path(name).is_file() for name in log_names))


class MissingOutputReexecutionTests(unittest.TestCase):
    HEADER = "task_id\thash\tname\tstatus\n"
    PANEL = "ADZUKI_SNP_PIPELINE:BUILD_GS_PANEL (cohort)"

    def write(self, path, rows):
        path.write_text(self.HEADER + "".join("\t".join(row) + "\n" for row in rows))
        return path

    def test_removed_output_is_bound_to_its_task_by_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            trace = self.write(
                root / "resume-001.trace.txt",
                [
                    ("1", "3f/0a1b2c", "ADZUKI_SNP_PIPELINE:FASTP (s:g)", "CACHED"),
                    ("2", "ab/cdef12", self.PANEL, "COMPLETED"),
                ],
            )
            task = root / "work/ab/cdef1234567890abcdef1234567890"
            self.assertEqual(resume_regression.task_name_for_directory(trace, task), self.PANEL)
            with self.assertRaises(ValueError):
                resume_regression.task_name_for_directory(trace, root / "work/ff/000000")

    def test_cached_task_is_not_counted_as_reexecuted(self):
        # The published results/ copy survives deletion of the work output, so
        # only the invocation's own trace can show that the task really ran.
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cached = self.write(
                root / "resume-002.trace.txt", [("2", "ab/cdef12", self.PANEL, "CACHED")]
            )
            self.assertFalse(resume_regression.reexecuted_in_trace(cached, self.PANEL))
            absent = self.write(
                root / "resume-003.trace.txt",
                [("1", "3f/0a1b2c", "ADZUKI_SNP_PIPELINE:FASTP (s:g)", "CACHED")],
            )
            self.assertFalse(resume_regression.reexecuted_in_trace(absent, self.PANEL))
            rerun = self.write(
                root / "resume-004.trace.txt", [("9", "77/aa00bb", self.PANEL, "COMPLETED")]
            )
            self.assertTrue(resume_regression.reexecuted_in_trace(rerun, self.PANEL))


if __name__ == "__main__":
    unittest.main()

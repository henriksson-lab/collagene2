"""Release gates never publish a failed, foreign or corrupted CI artifact."""
import importlib.util
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

spec = importlib.util.spec_from_file_location("publish_release", Path(__file__).with_name("publish_release.py"))
release = importlib.util.module_from_spec(spec)
spec.loader.exec_module(release)


class ReleaseGuards(unittest.TestCase):
    def test_completed_failed_checks_are_not_release_authority(self):
        commit = "a" * 40
        runs = [{"name": name, "head_sha": commit, "event": "push", "status": "completed",
                 "conclusion": "failure", "id": index} for index, name in enumerate(("Check", "Desktop build"))]
        with patch.object(release, "api", return_value={"workflow_runs": runs}):
            with self.assertRaises(ValueError):
                release.successful_runs(commit, 0)

    def test_cancelled_duplicate_does_not_replace_successful_exact_commit(self):
        commit = "a" * 40
        runs = [{"name": name, "head_sha": commit, "event": "push", "status": "completed",
                 "conclusion": outcome, "id": index} for index, (name, outcome) in enumerate([
                     ("Check", "success"), ("Desktop build", "success"), ("Check", "cancelled")])]
        with patch.object(release, "api", return_value={"workflow_runs": runs}):
            self.assertEqual(len(release.successful_runs(commit, 0)), 2)

    def test_foreign_commit_success_cannot_satisfy_gate(self):
        runs = [{"name": name, "head_sha": "b" * 40, "event": "push", "status": "completed",
                 "conclusion": "success", "id": index} for index, name in enumerate(("Check", "Desktop build"))]
        with patch.object(release, "api", return_value={"workflow_runs": runs}):
            with self.assertRaises(TimeoutError):
                release.successful_runs("a" * 40, 0)

    def test_archive_path_traversal_is_rejected_before_extraction(self):
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w") as archive:
            archive.writestr("../escape", "bad")
        data = buffer.getvalue()
        artifact = {"id": 1, "expired": False, "size_in_bytes": len(data),
                    "digest": "sha256:" + release.hashlib.sha256(data).hexdigest()}
        def download(*args, **kwargs):
            kwargs["stdout"].write(data)
        with tempfile.TemporaryDirectory() as directory:
            with patch.object(release.subprocess, "run", side_effect=download):
                with self.assertRaises(ValueError):
                    release.extract_verified_artifact(artifact, Path(directory))
            self.assertFalse((Path(directory) / "escape").exists())

    def test_corrupted_download_is_rejected_before_zip_decode(self):
        artifact = {"id": 1, "expired": False, "size_in_bytes": 3, "digest": "sha256:" + "0" * 64}
        def download(*args, **kwargs):
            kwargs["stdout"].write(b"bad")
        with tempfile.TemporaryDirectory() as directory:
            with patch.object(release.subprocess, "run", side_effect=download):
                with self.assertRaises(ValueError):
                    release.extract_verified_artifact(artifact, Path(directory))


if __name__ == "__main__":
    unittest.main()

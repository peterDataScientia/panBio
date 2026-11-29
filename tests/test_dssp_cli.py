import os
from pathlib import Path
from subprocess import CompletedProcess
import unittest
from unittest.mock import patch
from panbio.analysis import run_dssp
from test_core import line

RAW = " #  RESIDUE AA STRUCTURE\n" + line(1, "H") + "\n"

class TestDsspCLI(unittest.TestCase):
    def exercise(self, version, help_text, *, force=False, reject_fmt=False, reject_ccd=False, missing=False):
        calls = []
        def fake_run(cmd, **kwargs):
            if cmd[1:] == ["--version"]:
                return CompletedProcess(cmd, 0, "mkdssp version " + version, "")
            if cmd[1:] == ["--help"]:
                return CompletedProcess(cmd, 0, help_text, "")
            calls.append((cmd, kwargs))
            if reject_fmt and "--output-format=dssp" in cmd:
                return CompletedProcess(cmd, 1, "", "unknown option")
            if reject_ccd and "--components" in cmd:
                return CompletedProcess(cmd, 1, "", "unknown option")
            if missing and not kwargs.get("env"):
                return CompletedProcess(cmd, 1, "", "missing compound information")
            Path(cmd[-1]).write_text(RAW)
            return CompletedProcess(cmd, 0, "", "")
        def fake_ccd(data, path):
            path.write_text("data_ALA\n")
        with patch("panbio.analysis.shutil.which", return_value="/usr/bin/mkdssp"), \
             patch("panbio.analysis.subprocess.run", side_effect=fake_run), \
             patch("panbio.ccd.write_components", side_effect=fake_ccd):
            rows, _, _, _ = run_dssp(b"HEADER test\n", force_ccd=force)
        self.assertEqual(rows[0]["code"], "H")
        return calls

    def test_old_dssp4_dictionary(self):
        calls = self.exercise("4.0.0", "--output-format", missing=True)
        self.assertEqual(len(calls), 2)
        cmd, kw = calls[-1]
        self.assertNotIn("--components", cmd)
        self.assertEqual(kw["env"]["LIBCIFPP_DATA_DIR"], kw["cwd"])

    def test_modern_dssp4_dictionary(self):
        calls = self.exercise("4.2.2", "--output-format --components", force=True)
        self.assertIn("--components", calls[-1][0])

    def test_reject_components(self):
        calls = self.exercise("4.2.2", "--output-format --components", force=True, reject_ccd=True)
        self.assertEqual(len(calls), 2)
        self.assertNotIn("--components", calls[-1][0])

    def test_reject_format(self):
        calls = self.exercise("4.0.0", "--output-format", reject_fmt=True)
        self.assertEqual(len(calls), 2)
        self.assertNotIn("--output-format=dssp", calls[-1][0])

    def test_legacy(self):
        calls = self.exercise("3.0.0", "-i -o")
        self.assertIn("-i", calls[-1][0])
        self.assertIn("-o", calls[-1][0])

if __name__ == "__main__":
    unittest.main()

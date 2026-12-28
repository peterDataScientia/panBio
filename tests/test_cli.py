import unittest
from unittest.mock import patch
from pathlib import Path
from tempfile import TemporaryDirectory
import json
from panbio.cli import main

class TestCLI(unittest.TestCase):
    def test_version(self):
        with self.assertRaises(SystemExit) as exc:
            main(["--version"])
        self.assertEqual(exc.exception.code, 0)

    def test_contacts(self):
        with TemporaryDirectory() as tmp:
            pdb = Path(tmp) / "input.pdb"
            pdb.write_bytes(b"END\n")
            output = Path(tmp) / "contacts.json"
            with patch("panbio.analysis.contact_screen", return_value=[]) as engine:
                self.assertEqual(main(["interactions", str(pdb), "-o", str(output)]), 0)
                engine.assert_called_once_with(b"END\n")
            self.assertEqual(json.loads(output.read_text()), [])

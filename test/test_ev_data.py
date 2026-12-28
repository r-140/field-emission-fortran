"""Exercise the EV-02 dependency on EV-01 in isolated directories."""
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"viz"))
import ev01
import ev02


class DataDependency(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.data = Path(tmp.name)/"data"
        self.old = Path(tmp.name)/"build"
        self.old.mkdir()
        for name, value in [("DATA", self.data), ("LEGACY", self.old)]:
            mock = patch.object(ev01, name, value)
            mock.start()
            self.addCleanup(mock.stop)

    def test_external_path(self):
        with patch.object(ev01, "import_points") as importer:
            with self.assertRaises(FileNotFoundError):
                ev02.prepare(self.old/"custom.csv")
            importer.assert_not_called()

    def test_reject_bad_download(self):
        with patch.object(ev01, "urlopen") as fetch:
            fetch.return_value.__enter__.return_value.read.return_value = b"invalid"
            with self.assertRaises(ValueError):
                ev02.prepare()
        self.assertFalse((self.data/"li.rar").exists())
        self.assertFalse((self.data/"points.csv").exists())

    @unittest.skipUnless(os.getenv("EV01_SOURCE"), "Set EV01_SOURCE to test real import")
    def test_offline_import_and_migration(self):
        source = Path(os.environ["EV01_SOURCE"]).read_bytes()
        archive = source.startswith(b"Rar!")
        name = "li.rar" if archive else "li.xlsx"
        self.data.mkdir()
        ((self.old if archive else self.data)/name).write_bytes(source)
        csv = self.data/"points.csv"
        with patch.object(ev01, "urlopen", side_effect=AssertionError("unexpected network")):
            self.assertEqual(len(ev02.prepare()), 8)
            self.assertEqual((self.data/name).read_bytes(), source)
            original = csv.read_bytes()
            csv.write_text("truncated")
            ev02.prepare()
            self.assertEqual(csv.read_bytes(), original)
            legacy = self.old/"points.csv"
            csv.rename(legacy)
            if archive:
                (self.data/name).unlink()
            with patch.object(ev01, "import_points", side_effect=AssertionError("unexpected import")):
                ev02.prepare(legacy)
                self.assertEqual(csv.read_bytes(), original)
                self.assertEqual((self.data/name).read_bytes(), source)
                legacy.unlink()
                ev02.prepare(legacy)

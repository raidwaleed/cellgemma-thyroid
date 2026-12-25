"""Negative controls for the metadata audit. All mutations are in memory."""
from contextlib import redirect_stdout
import io
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import audit

class Review(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.repo = Path(os.environ.get("THYROID_ARCHIVE", audit.DEFAULT)).resolve()
        with redirect_stdout(io.StringIO()):
            cls.candidates, cls.samples = audit.lock(cls.repo)

    def reject(self, file, change, chem=False):
        load = audit.data
        modified = load(file)
        change(modified)
        def read(name):
            return modified if name == file else load(name)
        with TemporaryDirectory() as d, patch.object(audit, "data", read), self.assertRaises(ValueError):
            if chem:
                audit.chemistry(self.repo, self.candidates, Path(d))
            else:
                audit.inventory(self.candidates, self.samples, Path(d))

    def test_wrong_label(self):
        self.reject("samples.json", lambda s: s[0].update(title="B_1"))

    def test_missing_archive(self):
        self.reject("samples.json", lambda s: s.pop())

    def test_lost_run(self):
        self.reject("runs.json", lambda s: s["records"].pop())

    def test_switched_biosample(self):
        self.reject("runs.json", lambda s: s["records"][0].update(sample_accession="wrong"))

    def test_duplicate_fastq(self):
        self.reject("runs.json", lambda s: s["records"][1].update(fastq_md5=s["records"][0]["fastq_md5"]))

    def test_changed_cal3_units(self):
        def change(s):
            r = next(m for m in s if m["identifier"] == "SRR28901346")
            r["attributes"] = ["treatment: Baicalin 50 uM"]
        self.reject("samples.json", change)

    def test_salt_stripping(self):
        self.reject("structure_records.json", lambda s: s["pubchem"]["KH3"].update(SMILES="[O-][Se](=O)[O-]"), True)

    def test_baicalein_substitution(self):
        self.reject("structure_records.json", lambda s: s["pubchem"]["CAL3"].update(s["caveats"]["cal3baie"]), True)

    def test_supplied_flat_structure(self):
        def change(s):
            s["pubchem"]["KH1"]["SMILES"] = audit.data("products.json")["KH1"]["smiles"]
        self.reject("structure_records.json", change, True)

    def test_rpi_geometry_change(self):
        def change(s):
            s["T3"]["smiles"] = audit.data("structure_records.json")["caveats"]["t3mol"]["SMILES"]
        self.reject("products.json", change, True)

if __name__ == "__main__":
    unittest.main(verbosity=2)

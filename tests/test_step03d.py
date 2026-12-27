import gzip
import pathlib
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "scripts"))
from step03d_ucsc import scan, identify, metadata


class TestUcsc(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.p = pathlib.Path(self.tmp.name) / "matrix.mtx.gz"

    def tearDown(self):
        self.tmp.cleanup()

    def make(self, records, declared=4):
        with gzip.open(self.p, "wt") as f:
            f.write("%%MatrixMarket matrix coordinate integer general\n% comment\n3 4 " +
                    str(declared) + "\n" + records)

    def test_unsorted_and_empty_cell(self):
        self.make("3 3 4\n1 1 2\n2 1 3\n1 4 0\n")
        totals, panel, qc = scan(self.p, (3, 4), 4, [1, 3], 2)
        np.testing.assert_array_equal(totals, [5, 0, 4, 0])
        np.testing.assert_array_equal(panel, [[2, 0, 0, 0], [0, 0, 4, 0]])
        self.assertEqual(qc["zero_total_nuclei"], 2)
        self.assertEqual(qc["explicit_zero_entries"], 1)

    def test_duplicate_cross_block(self):
        self.make("1 1 2\n2 1 3\n1 1 4\n1 4 0\n")
        with self.assertRaisesRegex(ValueError, "duplicate across"):
            scan(self.p, (3, 4), 4, [1], 2)

    def test_duplicate_same_block(self):
        self.make("1 1 2\n1 1 3\n")
        with self.assertRaisesRegex(ValueError, "duplicate within"):
            scan(self.p, (3, 4), 4, [1], 2)

    def test_invalid_records(self):
        for record in ("0 1 2", "1 5 3", "1 1 -1", "1 1 0.5", "1 1 NaN", "1 1 7 9"):
            with self.subTest(record=record):
                self.make(record + "\n", 1)
                with self.assertRaises((ValueError, Warning)):
                    scan(self.p, (3, 4), 1, [1], 2)

    def test_entry_count(self):
        self.make("1 1 2\n")
        with self.assertRaisesRegex(ValueError, "entry count"):
            scan(self.p, (3, 4), 4, [1], 2)

    def test_identity(self):
        self.assertEqual(identify(["A", "GATAD2B"], ["GATAD2B", "B"], "GATAD2B", 2),
                         ({"GATAD2B": 2}, ["B"]))
        with self.assertRaises(ValueError):
            identify(["GATAD2B", "GATAD2B"], ["GATAD2B"], "GATAD2B", 1)

    def test_metadata_order(self):
        fields = "Cell_ID Age Age_(days) Age_Range Chemistry Dataset Individual PMI Region Region_Broad Sample Seurat_clusters Sex Sex_Original Lineage".split()
        path = self.p.parent / "meta.tsv"
        path.write_text("\t".join(fields) + "\n" + "\t".join(["C1"] + ["A"] * 14) + "\n")
        self.assertEqual(metadata(path, ["C1"])["Individual"]["unique"], 1)
        with self.assertRaisesRegex(ValueError, "barcode order"):
            metadata(path, ["C2"])


if __name__ == "__main__":
    unittest.main()

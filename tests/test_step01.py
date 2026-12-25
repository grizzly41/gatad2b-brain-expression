import unittest, tempfile, pathlib, zipfile, sys, json, shutil
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step01_regions import extract, run, ROOT, sha256

class TestExtract(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.p=pathlib.Path(self.tmp.name)/"sample.zip"
        self.s={"id":"test","species":"human","gene":"ENSG00000143614","symbol":"GATAD2B","regions":2,"source_gene":"ENSG00000143614","source_symbol":"GATAD2B","source_gene_namespace":"human_ensembl"}
    def tearDown(self): self.tmp.cleanup()
    def write(self,body):
        with zipfile.ZipFile(self.p,"w") as z:z.writestr("sample.tsv",body)
    def test_valid(self):
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614.1\tGATAD2B\tcortex\t9.3\nENSG00000143614\tGATAD2B\tcerebellum\t17.9\nENSG00000000000\tOTHER\tother\t99\n")
        self.assertEqual([r["nTPM"] for r in extract(self.p,self.s)[0]],[9.3,17.9])
    def test_duplicate(self):
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614\tGATAD2B\tcortex\t9\nENSG00000143614\tGATAD2B\tCORTEX\t7\n")
        with self.assertRaises(ValueError):extract(self.p,self.s)
    def test_missing(self):
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614\tGATAD2B\tcortex\t9\n")
        with self.assertRaises(ValueError):extract(self.p,self.s)
    def test_missing_unit(self):
        self.write("Gene\tGene name\tBrain region\tTPM\nENSG00000143614\tGATAD2B\tcortex\t9\n")
        with self.assertRaises(ValueError):extract(self.p,self.s)
    def test_nan(self):
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614\tGATAD2B\tcortex\tNaN\n")
        with self.assertRaises(ValueError):extract(self.p,self.s)
    def test_mouse_ortholog_key(self):
        self.s.update(gene="ENSMUSG00000042390",symbol="Gatad2b",species="Mus musculus",
                      source_gene_namespace="human_ensembl_hpa_ortholog_key")
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614\tGATAD2B\tcortex\t9\nENSG00000143614\tGATAD2B\tpons\t7\n")
        rows=extract(self.p,self.s)[0]
        self.assertEqual(rows[0]["gene_id"], "ENSMUSG00000042390")
        self.assertEqual(rows[0]["source_gene_id"], "ENSG00000143614")
        self.assertEqual(rows[0]["species"], "Mus musculus")
    def test_symbol_conflict(self):
        self.write("Gene\tGene name\tBrain region\tnTPM\nENSG00000143614\tWRONG\tcortex\t9\n")
        with self.assertRaisesRegex(ValueError,"source symbol conflicts"):
            extract(self.p,self.s)
    def test_end_to_end(self):
        root=pathlib.Path(self.tmp.name)/"project"
        (root/"config").mkdir(parents=True)
        shutil.copy(ROOT/"config/sources.json",root/"config/sources.json")
        raw=root/"data/raw/hpa"; raw.mkdir(parents=True)
        sources=json.loads((root/"config/sources.json").read_text())
        for s in sources:
            with zipfile.ZipFile(raw/s["file"],"w") as z:
                data="Gene\tGene name\tBrain region\tnTPM\n"+"".join(f"{s['source_gene']}\t{s['source_symbol']}\tregion{i}\t{i+1}\n" for i in range(s["regions"]))
                z.writestr("data.tsv",data)
            s["sha256"]=sha256(raw/s["file"])
        (root/"config/sources.json").write_text(json.dumps(sources))
        dest=run(root)
        summary=json.loads((dest/"summary.json").read_text())
        self.assertEqual(summary["rows"],33)
        with zipfile.ZipFile(dest/"evidence.zip") as z:self.assertIsNone(z.testzip())
        sources[0]["sha256"]="0"*64
        (root/"config/sources.json").write_text(json.dumps(sources))
        with self.assertRaisesRegex(ValueError,"SHA256 mismatch"):run(root)

if __name__=="__main__":unittest.main()

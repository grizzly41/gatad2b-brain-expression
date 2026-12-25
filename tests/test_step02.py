import copy, json, pathlib, sys, tempfile, unittest, zipfile
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step02_brainspan import age_info, extract, collapse, summarize, contrasts, donor_sensitivity, run, sha256

class TestBrainspan(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory()
        self.root=pathlib.Path(self.tmp.name)
        (self.root/"config").mkdir()
        raw=self.root/"data/raw/brainspan";raw.mkdir(parents=True)
        self.p=raw/"sample.zip"
        self.cfg={"file":"sample.zip","url":"https://example.invalid/","dataset":"synthetic","unit":"RPKM",
                  "gene":"ENSG00000143614","symbol":"GATAD2B","entrez_id":"57459",
                  "expected":{"genes":2,"samples":3,"donors":2,"regions":1,"ages":2}}
        self.contents={
            "readme.txt":"RPKM",
            "rows_metadata.csv":"row_num,gene_id,ensembl_gene_id,gene_symbol,entrez_id\n1,1,ENSG00000143614,GATAD2B,57459\n2,2,ENSG00000000003,TSPAN6,7105\n",
            "columns_metadata.csv":"column_num,donor_id,donor_name,age,gender,structure_id,structure_acronym,structure_name\n1,1,D1,12 pcw,M,100,DFC,frontal\n2,1,D1,12 pcw,M,100,DFC,frontal\n3,2,D2,4 mos,F,100,DFC,frontal\n",
            "expression_matrix.csv":"1,2,4,8\n2,1,1,1\n"}
    def tearDown(self):self.tmp.cleanup()
    def make(self, changes=None):
        with zipfile.ZipFile(self.p,"w") as z:
            for name,value in (self.contents | (changes or {})).items():z.writestr(name,value)
        self.cfg["sha256"]=sha256(self.p)
        (self.root/"config/brainspan.json").write_text(json.dumps(self.cfg))
    def test_valid_and_donor_collapse(self):
        self.make()
        rows,gene,counts=extract(self.p,self.cfg)
        self.assertEqual(gene["gene_symbol"],"GATAD2B")
        self.assertEqual([r["RPKM"] for r in rows],[2,4,8])
        dr=collapse(rows)
        self.assertEqual([r["RPKM"] for r in dr],[3,8])
        self.assertEqual(dr[0]["n_samples"],2)
        self.assertEqual(contrasts(dr)[0]["status"],"INSUFFICIENT_DONORS")
        self.assertEqual(len(summarize(dr,("structure_acronym","stage"))),2)
    def test_sensitivity(self):
        rows=[{"structure_acronym":"DFC","period":period,"RPKM":v}
              for period,values in [("prenatal",[8,9,10]),("postnatal",[1,2,3])] for v in values]
        r=donor_sensitivity(rows)[0]
        self.assertEqual(r["deletion_pairs"],9)
        self.assertTrue(r["all_deletions_post_lower"])
        self.assertEqual(r["max_post_minus_pre"],-6)
    def test_age(self):
        self.assertEqual(age_info("12 pcw"),("prenatal",12.0,"8–13 pcw"))
        self.assertEqual(age_info("4 mos")[1],4/12)
        with self.assertRaises(ValueError):age_info("unknown")
    def test_wrong_matrix_width(self):
        self.make({"expression_matrix.csv":"1,2,4\n2,1,1,1\n"})
        with self.assertRaisesRegex(ValueError,"width"):extract(self.p,self.cfg)
    def test_wrong_row_order(self):
        self.make({"expression_matrix.csv":"2,2,4,8\n1,1,1,1\n"})
        with self.assertRaisesRegex(ValueError,"index"):extract(self.p,self.cfg)
    def test_nonfinite(self):
        self.make({"expression_matrix.csv":"1,2,4,NaN\n2,1,1,1\n"})
        with self.assertRaisesRegex(ValueError,"Nonfinite"):extract(self.p,self.cfg)
    def test_bad_symbol(self):
        self.make({"rows_metadata.csv":self.contents["rows_metadata.csv"].replace("GATAD2B","WRONG")})
        with self.assertRaisesRegex(ValueError,"identity conflict"):extract(self.p,self.cfg)
    def test_bad_column_order(self):
        self.make({"columns_metadata.csv":self.contents["columns_metadata.csv"].replace("\n2,1,D1","\n3,1,D1",1)})
        with self.assertRaisesRegex(ValueError,"column_num"):extract(self.p,self.cfg)
    def test_donor_conflict(self):
        self.make({"columns_metadata.csv":self.contents["columns_metadata.csv"].replace("2,1,D1,12 pcw","2,1,D1,13 pcw")})
        with self.assertRaisesRegex(ValueError,"Inconsistent"):extract(self.p,self.cfg)
    def test_evidence_and_pin(self):
        self.make()
        dest=run(self.root,plots=False)
        summary=json.loads((dest/"summary.json").read_text())
        self.assertEqual(summary["donor_region_rows"],2)
        with zipfile.ZipFile(dest/"evidence.zip") as z:self.assertIsNone(z.testzip())
        self.cfg["sha256"]="0"*64
        (self.root/"config/brainspan.json").write_text(json.dumps(self.cfg))
        with self.assertRaisesRegex(ValueError,"SHA256 mismatch"):run(self.root,plots=False)

if __name__=="__main__":unittest.main()

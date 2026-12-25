import pathlib,random,sys,unittest
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step02e2_statistics import ranks2,permutation,bootstrap,holm,analyze,group_data

class TestStats(unittest.TestCase):
    def test_ties(self):
        self.assertEqual(ranks2([3,1,1,2]),[8,3,3,6])
        self.assertEqual(permutation([1,1,1],[1,1,1],random.Random(1))[0],1)
    def test_exact(self):
        p,m,n=permutation([4,5,6],[1,2,3],random.Random(1))
        self.assertEqual(n,20)
        self.assertAlmostEqual(p,.1)
    def test_monte_carlo(self):
        p,m,n=permutation(list(range(12)),list(range(12,24)),random.Random(1),100)
        self.assertEqual(n,100)
        self.assertGreater(p,0)
    def test_holm(self):
        self.assertEqual(holm({"a":.01,"b":.04,"c":.02}),{"a":.03,"c":.04,"b":.04})
    def test_bootstrap(self):
        r=bootstrap([10,10,10],[2,2,2],random.Random(1),100)
        self.assertEqual((r["delta_ci95_low"],r["delta_ci95_high"]),(-8,-8))
        self.assertAlmostEqual(r["ratio_ci95_low"],.2)
    def test_zero_ratio(self):
        r=bootstrap([0,0,0],[1,1,1],random.Random(2),100)
        self.assertIsNone(r["ratio_ci95_low"])
    def test_analyze(self):
        g=[{"period":p,"RPKM":v,"age_value":12 if p=="prenatal" else 20,"gender":"M"}
           for p,vs in (("prenatal",[8,9,10]),("postnatal",[1,2,3])) for v in vs]
        r,s=analyze({"A":g,"B":g[:2]},100,100)
        self.assertEqual(r[0]["status"],"EXPLORATORY")
        self.assertEqual(r[1]["status"],"INSUFFICIENT_DONORS")
        self.assertEqual(len(s),6)
    def test_duplicate_donor_region(self):
        r={"donor_id":"1","structure_id":"1","ensembl_gene_id":"ENSG00000143614","age_value":"12",
           "RPKM":"10","gender":"M","period":"prenatal","age_unit":"pcw","age":"12 pcw",
           "stage":"8–13 pcw","structure_acronym":"DFC"}
        with self.assertRaisesRegex(ValueError,"Duplicate"):group_data([r,r],(2,1,1))
if __name__=="__main__":unittest.main()

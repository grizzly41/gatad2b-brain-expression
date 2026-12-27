import pathlib
import sys
import unittest
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1]/"scripts"))
from step03e_pseudobulk import accumulate, collapse, stage_rows

class TestPseudobulk(unittest.TestCase):
    def make(self):
        c = [{"Cell_ID":"a","total_umi":"100","G":"2"},
             {"Cell_ID":"b","total_umi":"300","G":"0"},
             {"Cell_ID":"c","total_umi":"200","G":"4"}]
        m = [{"Cell_ID":x["Cell_ID"],"Individual":"d","Sample":"s","Age_Range":"2nd trimester",
              "Sex":"Male","Age":"x","Age_(days)":"1","Lineage":"ExNeu","Region_Broad":"FC",
              "Dataset":"Velmeshev","Chemistry":"V2"} for x in c]
        m[2]["Dataset"]="Herring"
        return c,m
    def test_merge_donor_not_study(self):
        c,m=self.make()
        strata,t,d,s,source=accumulate(c,m,["G"])
        self.assertEqual(t,[3,600,6,2])
        self.assertEqual(len(strata),2)
        a=collapse(strata)
        self.assertEqual(a[("FC_all_sources","d","2nd trimester","Male","ExNeu")],[3,600,6,2])
        self.assertEqual(a[("FC_Velmeshev","d","2nd trimester","Male","ExNeu")],[2,400,2,1])
        self.assertEqual(source["Velmeshev"] & source["Herring"],{"d"})
    def test_threshold_and_equal_donor(self):
        d={("all_regions","d1","Adult","Male","AST"):[50,1000,1,1],
           ("all_regions","d2","Adult","Female","AST"):[100,100000,1000,100]}
        rows=list(stage_rows(d,["G"]))
        primary=next(r for r in rows if r[3]==50)
        self.assertEqual(primary[6],2)
        self.assertAlmostEqual(primary[9],5500)
        self.assertEqual(primary[-1],"SPARSE")
        self.assertEqual(next(r for r in rows if r[3]==100)[6],1)
    def test_donor_conflict(self):
        c,m=self.make(); m[1]["Age_Range"]="Adult"
        with self.assertRaisesRegex(ValueError,"conflict"): accumulate(c,m,["G"])
    def test_barcode_mismatch(self):
        c,m=self.make(); m[1]["Cell_ID"]="z"
        with self.assertRaisesRegex(ValueError,"identity"): accumulate(c,m,["G"])
    def test_invalid_counts(self):
        c,m=self.make(); c[0]["G"]="101"
        with self.assertRaisesRegex(ValueError,"invalid"): accumulate(c,m,["G"])
    def test_length(self):
        c,m=self.make()
        with self.assertRaisesRegex(ValueError,"length"): accumulate(c,m[:2],["G"])

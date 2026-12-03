import unittest
import json
from panbio.molprobity import composite_score

def result(kind,summary):
    return {"status":"Completed","stdout":json.dumps({"validation_type":kind,"summary_results":{"":summary}}),"files":{}}

class CompositeScoreTests(unittest.TestCase):
    def test_actual_model03_native_summary(self):
        inputs={"ramalyze":{"status":"Completed","stdout":"SUMMARY: 446 Favored, 23 Allowed, 5 Outlier out of 474 residues (altloc A where applicable)"},
                "rotalyze":result("rotalyze",dict(num_favored=396,num_allowed=10,num_outliers=4,num_residues=410)),
                "clashscore":result("clashscore",dict(clashscore=4.191224623444663,num_clashes=32))}
        self.assertAlmostEqual(composite_score(inputs)["molprobity_score"],1.5992835642113739,places=12)
        inputs["rotalyze"]["status"]="Failed"
        with self.assertRaises(ValueError): composite_score(inputs)
    def test_perfect_components(self):
        inputs={"ramalyze":{"status":"Completed","stdout":"SUMMARY: 10 Favored, 0 Allowed, 0 Outlier out of 10 residues"},
                "rotalyze":result("rotalyze",dict(num_favored=10,num_allowed=0,num_outliers=0,num_residues=10)),
                "clashscore":result("clashscore",dict(clashscore=0.0,num_clashes=0))}
        self.assertEqual(composite_score(inputs)["molprobity_score"],0.5)

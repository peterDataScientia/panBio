import unittest
from xml.etree import ElementTree as ET
from panbio.analysis import parse_dssp
from panbio.structure import classify_turn,elements,element_bridges,selection,structure_geometry
from panbio.plots import topology_svg,sheet_svg,rama_svg,xy_svg
from panbio.viewer import viewer_html
from test_core import line

class TestStructure(unittest.TestCase):
    def test_group_and_figures(self):
        rows,bridges,_=parse_dssp(" #  RESIDUE AA STRUCTURE\n"+"\n".join([line(1,"E",3,"a"),line(2,"E"),line(3,"B",1,"a"),line(4,"H")]))
        groups=elements(rows)
        self.assertEqual([g["length"] for g in groups],[2,1,1])
        pairs=element_bridges(groups,bridges)
        self.assertEqual(pairs[0]["orientation"],"parallel")
        self.assertEqual(pairs[0]["bridge_pairs"],1)
        for svg in (topology_svg(rows),sheet_svg(pairs),rama_svg([dict(phi_deg=-60,psi_deg=-45,residue="A:1")]),xy_svg([0,1],[1,2],"Plot","X","Y")):
            ET.fromstring(svg)
        html=viewer_html(b"HEADER </script>\n",rows,[1])
        self.assertNotIn("HEADER </script>",html)
        self.assertIn("3dmol@2.5.5",html)
        self.assertNotIn("const styles=STYLES",html)
    def test_turn(self):
        self.assertEqual(classify_turn((-60,-30,-90,0)),"I")
        self.assertEqual(classify_turn((60,-120,-80,0)),"II'")
        self.assertEqual(classify_turn((180,180,180,180)),"Unclassified")
        self.assertEqual(selection("B:42A"),dict(chain="B",resi=42,icode="A"))

if __name__=="__main__":unittest.main()

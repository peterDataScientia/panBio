import unittest
from xml.etree import ElementTree as ET
from panbio.figure_style import line_svg,rama_plot,configure_figures

class TestFigentraStyle(unittest.TestCase):
    def test_editable_and_canvas(self):
        configure_figures(130,100,1,"#184E77")
        svg=line_svg([0,1],[1,2],"Example","Time (ns)","RMSD (nm)")
        root=ET.fromstring(svg)
        self.assertAlmostEqual(float(root.attrib["width"].removesuffix("pt")),130/25.4*72,places=3)
        ns={"s":"http://www.w3.org/2000/svg"}
        labels=["".join(e.itertext()) for e in root.findall(".//s:text",ns)]
        self.assertIn("Time [ns]",labels)
        self.assertIn("RMSD [nm]",labels)
        self.assertIn("DejaVu Sans",svg)
    def test_rama(self):
        svg=rama_plot([dict(phi_deg=-60,psi_deg=-45)])
        self.assertTrue(svg.endswith("</svg>"))
        self.assertIn("Phi [°]",svg)

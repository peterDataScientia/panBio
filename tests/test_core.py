import unittest
from xml.etree import ElementTree as ET
from panbio.analysis import parse_dssp
from panbio.svg import sequence_svg,bridge_svg

def line(i,code,partner=0,bridge=" ",hb=None):
    s=list(" "*120)
    def put(a,b,v): s[a:b]=list(str(v).rjust(b-a))
    put(0,5,i);put(5,10,i);s[11]="A";s[13]="A";s[16]=code;s[23]=bridge
    put(25,29,partner);put(29,33,0);put(34,38,42)
    if hb: put(38,50,hb)
    return "".join(s)
class TestCore(unittest.TestCase):
    def test_orientation_and_svg(self):
        raw=" #  RESIDUE AA STRUCTURE\n"+"\n".join([line(1,"E",2,"a", "1,-1.2"),line(2,"E",1,"a"),line(3,"B",4,"B"),line(4,"B",3,"B"),line(5," ")])
        rows,bridges,hb=parse_dssp(raw)
        self.assertEqual([x["orientation"] for x in bridges],["parallel","antiparallel"])
        self.assertEqual(rows[-1]["code"],"-")
        self.assertEqual(hb[0]["acceptor"],"A:2")
        ET.fromstring(sequence_svg(rows)); ET.fromstring(bridge_svg(bridges))
    def test_no_data(self):
        with self.assertRaises(ValueError): parse_dssp("not DSSP")
if __name__=="__main__": unittest.main()

"""Exercise the same native validation entry point used by PanBio."""
import json
import sys
from pathlib import Path
from panbio.molprobity import validate, native_report, validation_zip

def main():
    pdb, out = map(Path,sys.argv[1:])
    out.mkdir(parents=True,exist_ok=True)
    data=pdb.read_bytes()
    results=validate(data,["rotalyze","clashscore"],timeout=900)
    (out/"native_validation.zip").write_bytes(validation_zip(pdb.name,data,results))
    errors=[]
    for engine,result in results.items():
        (out/(engine+".stderr.txt")).write_text(result["stderr"])
        (out/(engine+".stdout.txt")).write_text(result["stdout"])
        if result["status"]!="Completed":
            errors.append(engine+": "+result["status"])
            continue
        report=native_report(engine,result["stdout"],result["files"])
        (out/(engine+".json")).write_text(json.dumps(report,indent=2))
        print(engine,json.dumps(report["summary_results"]))
        if engine=="rotalyze":
            assert sum(r["num_residues"] for r in report["summary_results"].values())>40,"Incomplete ubiquitin coverage"
    if errors:
        raise RuntimeError("; ".join(errors))

if __name__=="__main__":
    main()

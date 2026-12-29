"""Native CCTBX validation; never substitute geometric estimates for engine results."""
import os
import shutil
import subprocess
import tempfile
import json
import math
import re
import sys
from pathlib import Path
from .archive import Archive

ENGINES = {"ramalyze":"mmtbx.ramalyze", "rotalyze":"mmtbx.rotalyze",
           "cbetadev":"mmtbx.cbetadev", "clashscore":"mmtbx.clashscore",
           "molprobity_score":"Composite score (native component reports)"}
SCORE_INPUTS=("ramalyze","rotalyze","clashscore")

def availability():
    prefix=os.environ.get("PANBIO_CCTBX_BIN","")
    # Prefer the app's own complete Conda installation over Debian dispatchers.
    if not prefix:
        from .packed_runtime import runtime_bin
        prefix=runtime_bin() or ""
    if not prefix and (Path(sys.prefix)/"conda-meta").is_dir():
        prefix=str(Path(sys.prefix)/"bin")
    paths={key: next((p for alias in (("mmtbx.clashscore2","molprobity.clashscore2","phenix.clashscore2") if key=="clashscore" else (cmd, "molprobity."+key, "phenix."+key))
                       if (p:=shutil.which(str(Path(prefix)/alias) if prefix else alias))),None)
            for key,cmd in ENGINES.items() if key!="molprobity_score"}
    paths["molprobity_score"]="Derived from native reports" if all(paths[k] for k in SCORE_INPUTS) else None
    return paths

def native_report(key, stdout, files):
    """Require actual CCTBX statistics, never a startup banner."""
    for raw in [stdout]+[v for k,v in files.items() if k.endswith("_result.json")]:
        try:
            report=json.loads(raw)
            summary=report["summary_results"]
            if report["validation_type"]!=key or not summary:
                continue
            for row in summary.values():
                if key=="rotalyze":
                    n=row["num_residues"]
                    if n<=0 or sum(row[k] for k in ("num_favored","num_allowed","num_outliers"))!=n:
                        raise ValueError("Inconsistent native rotamer counts")
                elif key=="clashscore":
                    if not math.isfinite(row["clashscore"]) or row["clashscore"]<0:
                        raise ValueError("Invalid native clashscore")
            return report
        except (ValueError,TypeError,KeyError,AttributeError):
            continue
    raise ValueError("No valid native "+key+" statistics returned")


def composite_score(results):
    """Official CCTBX v2025.11 score formula applied to native component results.
    This is a derived score using Clashscore2, not the legacy full MolProbity command.
    """
    for key in SCORE_INPUTS:
        if results.get(key,{}).get("status")!="Completed":
            raise ValueError("Required native component did not complete: "+key)
    m=re.search(r"SUMMARY:\s*(\d+) Favored,\s*(\d+) Allowed,\s*(\d+) Outlier out of (\d+) residues",results["ramalyze"]["stdout"])
    if not m:
        raise ValueError("Native Ramalyze summary missing")
    fav,allowed,out,n=map(int,m.groups())
    if n<=0 or fav+allowed+out!=n:
        raise ValueError("Invalid Ramalyze counts")
    def summary(key):
        r=results[key]
        report=native_report(key,r["stdout"],r["files"])
        if len(report["summary_results"])!=1:
            raise ValueError("Expected one native model summary: "+key)
        return next(iter(report["summary_results"].values()))
    rot=summary("rotalyze")
    clash=summary("clashscore")
    if rot["num_residues"]<=0 or not 0<=rot["num_outliers"]<=rot["num_residues"]:
        raise ValueError("Invalid native rotamer counts")
    c=float(clash["clashscore"])
    r=100*rot["num_outliers"]/rot["num_residues"]
    f=100*fav/n
    if not math.isfinite(c) or c<0 or not 0<=r<=100 or not 0<=f<=100:
        raise ValueError("Invalid native score components")
    # Source: cctbx_project v2025.11, mmtbx/validation/utils.py, molprobity_score.
    score=.426*math.log(1+c)+.33*math.log(1+max(0,r-1))+.25*math.log(1+max(0,100-f-2))+.5
    return {"molprobity_score":score,"clashscore":c,"clashscore_engine":"Clashscore2",
            "rotamer_outlier_pct":r,"ramachandran_favored_pct":f,
            "rotamer_assessed":rot["num_residues"],"ramachandran_assessed":n,
            "formula_reference":"https://github.com/cctbx/cctbx_project/blob/v2025.11/mmtbx/validation/utils.py",
            "scope":"Composite score derived from native components; not full legacy MolProbity validation or a measured resolution."}

def validate(data, selected, *, timeout=240):
    if not data or len(data)>15*1024*1024 or not any(l.startswith(b"ATOM  ") for l in data.splitlines()):
        raise ValueError("Provide a PDB coordinate file containing ATOM records (max 15 MB).")
    if sum(l.startswith(b"MODEL ") for l in data.splitlines())>1:
        raise ValueError("Upload a single coordinate model for comparable statistics.")
    if not selected or any(k not in ENGINES for k in selected):
        raise ValueError("Select supported validation engines.")
    paths=availability()
    requested=list(dict.fromkeys(selected))
    execution=[k for k in requested if k!="molprobity_score"]
    if "molprobity_score" in requested:
        execution=list(dict.fromkeys(execution+list(SCORE_INPUTS)))
    results={}
    with tempfile.TemporaryDirectory(prefix="panbio_mp_") as tmp:
        pdb=Path(tmp)/"input.pdb"
        pdb.write_bytes(data)
        for key in execution:
            executable=paths[key]
            if not executable:
                results[key]={"status":"Unavailable","stdout":"","stderr":"Native CCTBX dispatcher not installed.","files":{}}
                continue
            # Use native defaults; preserve exact outputs and report engine failures.
            args=[executable,str(pdb)]
            if key in ("rotalyze","clashscore","molprobity") and executable.startswith("/usr/") and Path("/usr/bin/python3").exists():
                args=["/usr/bin/python3",str(Path(__file__).with_name("cctbx_worker.py")),key,str(pdb)]
            elif key in ("rotalyze","clashscore"):
                if Path(executable).parent==Path(sys.prefix)/"bin" and not os.environ.get("PANBIO_CCTBX_BIN") and (Path(sys.prefix)/"conda-meta").is_dir():
                    args=[sys.executable,str(Path(__file__).with_name("conda_validation.py")),key,str(pdb)]
                else:
                    args.append("--json")
                if key=="clashscore" and "--json" in args:
                    args.extend(["keep_hydrogens=False","do_flips=False","ignore_missing_restraints=False"])
            with tempfile.TemporaryDirectory(dir=tmp) as work:
                try:
                    env=dict(os.environ,PATH=str(Path(executable).parent)+os.pathsep+os.environ.get("PATH",""))
                    env.pop("PYTHONHOME",None)
                    env.pop("PYTHONPATH",None)
                    proc=subprocess.run(args,cwd=work,env=env,capture_output=True,text=True,
                        errors="replace",timeout=max(timeout,900) if key in ("rotalyze","clashscore","molprobity") else timeout,check=False)
                    files={}
                    for p in Path(work).iterdir():
                        if p.is_file() and not p.is_symlink() and p.stat().st_size<=10*1024*1024:
                            files[p.name]=p.read_bytes()
                    status="Completed" if proc.returncode==0 and proc.stdout.strip() else "Failed"
                    stderr=proc.stderr
                    if key in ("rotalyze","clashscore") and proc.returncode==0:
                        try:
                            report=native_report(key,proc.stdout,files)
                            files["scientific_report.json"]=json.dumps(report,indent=2).encode()
                            status="Completed"
                        except ValueError as e:
                            status="Failed"
                            stderr+="\n"+str(e)
                    results[key]={"status":status,
                        "returncode":proc.returncode,"stdout":proc.stdout,"stderr":stderr,
                        "command":[Path(executable).name,"input.pdb"],"invocation":[str(x).replace(str(pdb),"input.pdb") for x in args],"files":files}
                except (OSError,subprocess.TimeoutExpired) as e:
                    results[key]={"status":"Failed","stdout":"","stderr":str(e),"files":{}}
    if "molprobity_score" in requested:
        try:
            report=composite_score(results)
            output=json.dumps(report,indent=2)
            results["molprobity_score"]={"status":"Completed","stdout":output,"stderr":"","files":{"scientific_report.json":output.encode()}}
        except (ValueError,KeyError,TypeError,ZeroDivisionError) as exc:
            results["molprobity_score"]={"status":"Unavailable","stdout":"","stderr":str(exc),"files":{}}
    return results

def validation_zip(name,data,results):
    a=Archive({"source":name,"engine":"Native CCTBX component reports and derived MolProbity score",
        "scope":"Single coordinate model; native engine defaults",
        "limitations":["No surrogate rotamer or clashscore values. Native reports retained verbatim.",
                       "Hydrogen handling and any warnings must be checked in native reports."]})
    a.put("input/original.pdb",data)
    for key,r in results.items():
        a.manifest["sections"][key]=r["status"]
        a.put(key+"/stdout.txt",r["stdout"])
        a.put(key+"/stderr.txt",r["stderr"])
        if "invocation" in r: a.put(key+"/invocation.json",json.dumps(r["invocation"]))
        for filename,content in r["files"].items():
            a.put(key+"/generated/"+filename,content)
    return a.finish()


MAX_BATCH_MODELS=20
MAX_BATCH_BYTES=60*1024*1024

def validate_batch(models, selected, *, progress=None, timeout=240):
    """Process independent PDB files sequentially; one bad input must not abort the batch."""
    models=list(models)
    if not 1<=len(models)<=MAX_BATCH_MODELS:
        raise ValueError(f"Upload 1–{MAX_BATCH_MODELS} single-model PDB files.")
    if sum(len(data) for _,data in models)>MAX_BATCH_BYTES:
        raise ValueError("Combined PDB upload must not exceed 60 MiB.")
    if not selected or any(k not in ENGINES for k in selected):
        raise ValueError("Select supported validation engines.")
    results=[]
    for index,(name,data) in enumerate(models,1):
        if progress:
            progress(index-1,len(models),name)
        try:
            report=validate(data,selected,timeout=timeout)
        except Exception as exc:
            report={k:{"status":"Failed","stdout":"","stderr":str(exc),"files":{}}
                    for k in dict.fromkeys(selected)}
        results.append((name,data,report))
        if progress:
            progress(index,len(models),name)
    return results

def batch_validation_zip(batch):
    """Include independent, uniquely indexed model ZIPs and an execution-status CSV."""
    from .archive import archive_name
    a=Archive({"engine":"Native CCTBX/MolProbity","scope":"Independent single-model PDB batch",
               "model_count":len(batch),"limitations":["Execution success is not a structural quality pass."]})
    rows=[]
    for i,(name,data,results) in enumerate(batch,1):
        folder=f"models/{i:03d}_"
        a.put(folder+archive_name(name+"_MolProbity"),validation_zip(name,data,results))
        for key,r in results.items():
            rows.append({"model_index":i,"structure":name,"engine":key,"status":r["status"]})
            a.manifest["sections"][f"{i:03d}/{key}"]=r["status"]
    a.table("batch_status.csv",rows)
    return a.finish()

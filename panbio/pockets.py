"""DoGSite3 remote API client. No local pocket prediction or synthetic fallback."""
import json
import re
from io import BytesIO
from urllib.parse import urljoin, urlsplit
import requests
from .archive import Archive

BASE="https://proteins.plus"
API=BASE+"/api"
LIMIT=30*1024*1024

def safe_url(value):
    if not isinstance(value,str) or not value: raise ValueError("Missing service URL")
    url=urljoin(BASE+"/",value)
    p=urlsplit(url)
    if p.scheme!="https" or p.netloc!="proteins.plus":
        raise ValueError("Unexpected external result host")
    return url

def request_json(method,url,**kwargs):
    r=requests.request(method,safe_url(url),headers={"Accept":"application/json"},
                       timeout=(10,60),allow_redirects=False,**kwargs)
    if r.status_code not in (200,202):
        raise RuntimeError(f"ProteinsPlus HTTP {r.status_code}: {r.text[:300]}")
    obj=r.json()
    if not isinstance(obj,dict):raise ValueError("Unexpected ProteinsPlus response")
    return r.status_code,obj

def upload_pdb(data):
    if len(data)>15*1024*1024 or not any(l.startswith(b"ATOM  ") for l in data.splitlines()):
        raise ValueError("Supply a PDB coordinate file with ATOM records, at most 15 MB")
    return request_json("POST",API+"/pdb_files_rest",files={"pdb_file[pathvar]":("structure.pdb",data,"chemical/x-pdb")})

def upload_id(obj):
    # The documented upload response contains an ID; accept explicit id fields.
    for key in ("id","pdbCode","pdb_id"):
        v=obj.get(key)
        if isinstance(v,str) and re.fullmatch(r"[A-Za-z0-9_-]{4,200}",v):return v
    raise ValueError("Upload response has no recognised identifier; inspect service response")

def submit(pdb_id,chain="",subpockets=False):
    if not re.fullmatch(r"[A-Za-z0-9_-]{4,200}",pdb_id):raise ValueError("Invalid PDB identifier")
    payload={"dogsite3":{"pdbCode":pdb_id,"analysisDetail":"1" if subpockets else "0",
        "bindingSitePredictionGranularity":"1","ligand":"","chain":chain,"ligandBias":"0"}}
    code,obj=request_json("POST",API+"/dogsite3_rest",json=payload)
    return safe_url(obj.get("location")),obj

def status(job):
    url=safe_url(job)
    if not urlsplit(url).path.startswith("/api/dogsite3_rest/"):raise ValueError("Invalid DoGSite3 job URL")
    return request_json("GET",url)

def fetch_file(url,limit=LIMIT):
    with requests.get(safe_url(url),stream=True,timeout=(10,60),allow_redirects=False) as r:
        if r.status_code!=200:raise RuntimeError(f"Result download HTTP {r.status_code}")
        data=bytearray()
        for chunk in r.iter_content(65536):
            data.extend(chunk)
            if len(data)>limit:raise ValueError("Result exceeds download limit")
    return bytes(data)

def pocket_table(raw):
    import pandas as pd
    df=pd.read_csv(BytesIO(raw),sep="\t")
    if len(df.columns)<2:raise ValueError("Unexpected descriptor table format; use raw results")
    return df

def residue_ids(raw):
    keys=set()
    for line in raw.decode("ascii",errors="replace").splitlines():
        if line.startswith(("ATOM  ","HETATM")) and len(line)>=27:
            try:keys.add(f"{line[21].strip() or '_'}:{int(line[22:26])}{line[26].strip()}")
            except ValueError:pass
    return sorted(keys)

def pocket_archive(source,job,meta,table,*,ranking=None):
    a=Archive({"source":source,"engine":"ProteinsPlus DoGSite3","job_url":job,
               "limitations":["Predicted cavities and druggability are not experimental binding evidence."]})
    a.put("api_response.json",json.dumps(meta,indent=2))
    a.put("descriptors.tsv",table)
    try:a.put("descriptors.csv",pocket_table(table).to_csv(index=False))
    except Exception as e:a.manifest["sections"]["CSV conversion"]="Incomplete: "+str(e)
    total=0
    for key,ext in (("residues","pdb"),("pockets","ccp4")):
        for i,url in enumerate(meta.get(key) or []):
            def download():
                nonlocal total
                content=fetch_file(url,limit=min(LIMIT,100*1024*1024-total))
                total+=len(content)
                name=urlsplit(safe_url(url)).path.rsplit("/",1)[-1]
                name=re.sub(r"[^A-Za-z0-9_.-]","_",name).strip(".") or f"pocket_{i+1}.{ext}"
                a.put(f"{key}/{i+1:03d}_{name}",content)
            a.section(f"{key} {i+1}",download)
    for key in ("descriptor_explanation","parameters"):
        value=meta.get(key)
        if isinstance(value,(dict,list)):
            a.put(key+".json",json.dumps(value,indent=2,ensure_ascii=False))
        elif isinstance(value,str) and value:
            a.section(key,lambda:a.put(key+".txt",fetch_file(value)))
    if ranking is not None:
        a.manifest["functional_ranking"]=ranking["selection"]
        a.table("functional/pocket_ranking.csv",ranking["rows"])
        a.table("functional/residue_membership.csv",ranking["membership"])
        a.manifest["limitations"].append("Functional ranks use selected residue membership only, not binding affinity or druggability.")
        a.manifest["sections"]["Functional ranking"]="Completed" if ranking["complete"] else "Incomplete: one or more pocket residue files unavailable"
        if ranking["errors"]: a.put("functional/errors.json",json.dumps(ranking["errors"],indent=2))
    return a.finish()


def parse_targets(text):
    """Explicit chain:residue identifiers prevent cross-chain ambiguity."""
    targets=list(dict.fromkeys(t for t in re.split(r"[,;\s]+",text.strip()) if t))
    if not targets or len(targets)>100: raise ValueError("Enter 1–100 unique residue IDs")
    if any(not re.fullmatch(r"[A-Za-z0-9_]:-?\d+[A-Za-z]?",t) for t in targets):
        raise ValueError("Use explicit chain:residue identifiers, e.g. A:198, A:413")
    return targets


def pocket_id(url):
    name=urlsplit(safe_url(url)).path.rsplit("/",1)[-1]
    match=re.search(r"_(P_\d+(?:_\d+)*)_res\.pdb$",name)
    if not match: raise ValueError("Cannot identify pocket from residue filename: "+name)
    return match.group(1)


def functional_ranking(meta,table,targets,essential=(),*,loader=fetch_file):
    """Rank by essential hits, then total target hits; equal scores share rank."""
    targets=list(dict.fromkeys(targets))
    essential=list(dict.fromkeys(essential))
    if not targets or not set(essential)<=set(targets):
        raise ValueError("Essential residues must be a subset of target residues")
    df=pocket_table(table)
    if "name" not in df or df["name"].duplicated().any():
        raise ValueError("Descriptor table must contain unique pocket names")
    names=list(df["name"].astype(str))
    urls={}; errors=[]
    for url in meta.get("residues") or []:
        try:
            key=pocket_id(url)
            if key in urls: raise ValueError("Duplicate pocket residue file: "+key)
            urls[key]=url
        except Exception as e:errors.append(str(e))
    rows=[]; membership=[]
    for name in names:
        base=dict(pocket=name,essential_total=len(essential),target_total=len(targets))
        try:
            if name not in urls:raise ValueError("No matching residue file")
            ids=set(residue_ids(loader(urls[name])))
            if not ids:raise ValueError("No parseable residues")
            hits=[k for k in targets if k in ids]
            eh=[k for k in essential if k in ids]
            rows.append(dict(base,status="Available",essential_hits=len(eh),target_hits=len(hits),
                coverage_pct=100*len(hits)/len(targets),matched=";".join(hits),missing=";".join(k for k in targets if k not in ids)))
            for k in targets:membership.append(dict(pocket=name,residue=k,essential=k in essential,present=k in ids))
        except Exception as e:
            errors.append(name+": "+str(e))
            rows.append(dict(base,status="Unavailable",essential_hits=None,target_hits=None,coverage_pct=None,matched=None,missing=None))
            for k in targets:membership.append(dict(pocket=name,residue=k,essential=k in essential,present=None))
    rows.sort(key=lambda r:(r["status"]!="Available",-(r["essential_hits"] or 0),-(r["target_hits"] or 0),r["pocket"]))
    prev=None; rank=0
    complete=not errors
    for i,r in enumerate(rows,1):
        if r["status"]!="Available":
            r["functional_rank"]=None
            continue
        score=(r["essential_hits"],r["target_hits"])
        if score!=prev:rank=i;prev=score
        r["functional_rank"]=rank if complete else None
    return dict(rows=rows,membership=membership,selection=dict(targets=targets,essential=essential),errors=errors,complete=complete)

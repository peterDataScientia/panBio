"""Retrieve only the official CCD definitions needed by a PDB input."""
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import re
import requests

def component_ids(pdb_bytes):
    ids = {line[17:20].decode("ascii").strip().upper()
           for line in pdb_bytes.splitlines()
           if line.startswith((b"ATOM  ", b"HETATM"))}
    if not ids or len(ids)>128 or any(not re.fullmatch(r"[A-Z0-9]{1,3}", x) for x in ids):
        raise ValueError("Unsupported or excessive PDB component IDs for CCD fallback.")
    return sorted(ids)

@lru_cache(maxsize=256)
def fetch_component(code):
    if not re.fullmatch(r"[A-Z0-9]{1,3}",code):
        raise ValueError("Invalid component ID")
    with requests.get(f"https://files.rcsb.org/ligands/download/{code}.cif",
                      timeout=(10,25),stream=True) as r:
        r.raise_for_status()
        data=bytearray()
        for chunk in r.iter_content(65536):
            data.extend(chunk)
            if len(data)>2*1024*1024:
                raise ValueError("CCD component exceeds size limit")
    if not re.match(rb"\s*data_"+code.encode()+rb"\s",data,re.I) or b"_chem_comp.id" not in data:
        raise ValueError("Invalid CCD response for "+code)
    return bytes(data)

def write_components(pdb_bytes,path):
    ids=component_ids(pdb_bytes)
    with ThreadPoolExecutor(max_workers=6) as pool:
        blocks=list(pool.map(fetch_component,ids))
    path.write_bytes(b"\n\n".join(blocks)+b"\n")

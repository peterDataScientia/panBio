"""Install a benchmarked Linux CCTBX runtime without solving dependencies."""
import hashlib
import json
import os
import platform
import shutil
import subprocess
import tarfile
import tempfile
from pathlib import Path
import requests

TAG="cctbx-runtime-2025.11-r1"
BASE="https://github.com/peterDataScientia/panBio/releases/download/"+TAG
ROOT=Path(os.environ.get("PANBIO_RUNTIME_CACHE",str(Path.home()/".cache"/"panbio"/"runtime"))).expanduser().resolve()

def runtime_bin():
    dest=ROOT/TAG
    return str(dest/"bin") if (dest/".verified").is_file() and (dest/"bin"/"mmtbx.rotalyze").is_file() else None

def install(progress=lambda message: None, *, local_assets=None):
    if platform.system()!="Linux" or platform.machine() not in ("x86_64","AMD64"):
        raise RuntimeError("Packed runtime requires Linux x86_64")
    import fcntl
    ROOT.mkdir(parents=True,exist_ok=True)
    with (ROOT/"install.lock").open("w") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        if runtime_bin():
            return runtime_bin()
        dest=ROOT/TAG
        # conda-unpack rewrites the final absolute path; do not move after unpacking.
        if dest.exists():
            shutil.rmtree(dest)
        dest.mkdir()
        try:
            progress("Reading verified release manifest")
            if local_assets:
                manifest=json.loads((Path(local_assets)/"runtime-manifest.json").read_text())
            else:
                resp=requests.get(BASE+"/runtime-manifest.json",timeout=(15,60))
                resp.raise_for_status()
                manifest=resp.json()
            if manifest.get("tag")!=TAG or manifest.get("platform")!="linux-x86_64":
                raise RuntimeError("Unexpected runtime manifest")
            parts=manifest["parts"]
            if not 1<=len(parts)<=32:
                raise RuntimeError("Invalid runtime part count")
            if shutil.disk_usage(ROOT).free<manifest["unpacked_bytes"]+sum(p["bytes"] for p in parts)+512*1024**2:
                raise RuntimeError("Not enough disk space for verified native runtime")
            with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
                archive=Path(tmp)/"runtime.tar.gz"
                with archive.open("wb") as out:
                    for i,p in enumerate(parts):
                        name=f"runtime.part-{i:03d}"
                        if p["name"]!=name or not 0<p["bytes"]<=512*1024**2:
                            raise RuntimeError("Invalid runtime part")
                        progress(f"Downloading verified runtime part {i+1}/{len(parts)}")
                        digest=hashlib.sha256()
                        size=0
                        def consume(chunks):
                            nonlocal size
                            for chunk in chunks:
                                if not chunk: continue
                                size+=len(chunk)
                                if size>p["bytes"]:
                                    raise RuntimeError("Runtime part exceeds expected size")
                                digest.update(chunk)
                                out.write(chunk)
                        if local_assets:
                            with (Path(local_assets)/name).open("rb") as src:
                                consume(iter(lambda:src.read(1024*1024),b""))
                        else:
                            with requests.get(BASE+"/"+name,stream=True,timeout=(15,120)) as res:
                                res.raise_for_status()
                                consume(res.iter_content(1024*1024))
                        if size!=p["bytes"] or digest.hexdigest()!=p["sha256"]:
                            raise RuntimeError("Runtime part checksum mismatch: "+name)
                progress("Extracting native CCTBX environment")
                with tarfile.open(archive,"r:gz") as tar:
                    tar.extractall(dest,filter="data")
            progress("Relocating and checking native runtime")
            env=dict(os.environ,PATH=str(dest/"bin")+os.pathsep+os.environ.get("PATH",""))
            env.pop("PYTHONPATH",None)
            env.pop("PYTHONHOME",None)
            subprocess.run([str(dest/"bin"/"python"),str(dest/"bin"/"conda-unpack")],check=True,env=env,timeout=600)
            subprocess.run([str(dest/"bin"/"python"),"-c","import libtbx.load_env; from mmtbx.command_line import rebuild_rotarama_cache; rebuild_rotarama_cache.run(); from mmtbx.rotamer.rotamer_eval import RotamerEval; RotamerEval()"],check=True,env=env,timeout=300)
            # Recreate dispatchers using the relocated interpreter rather than
            # depending on generated Conda launchers omitted from the archive.
            for name in ("rotalyze","clashscore2","ramalyze","cbetadev","molprobity"):
                module="mmtbx.command_line."+name
                probe=subprocess.run([str(dest/"bin"/"python"),"-c",
                    "import libtbx.load_env, importlib.util, sys; sys.exit(importlib.util.find_spec(sys.argv[1]) is None)",module],
                    env=env,capture_output=True,timeout=60)
                if probe.returncode:
                    if name=="molprobity": continue
                    raise RuntimeError("Missing native module: "+module)
                dispatcher=dest/"bin"/("mmtbx."+name)
                if dispatcher.exists() or dispatcher.is_symlink():
                    dispatcher.unlink()
                dispatcher.write_text('#!/bin/sh\nexport LIBTBX_DISPATCHER_NAME=mmtbx.'+name+'\nexec "$(dirname "$0")/python" -m '+module+' "$@"\n')
                dispatcher.chmod(0o755)
            (dest/".verified").write_text(json.dumps(manifest))
            return runtime_bin()
        except Exception:
            shutil.rmtree(dest,ignore_errors=True)
            raise

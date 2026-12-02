"""Isolated system-Python worker for Debian CCTBX. No scientific fallbacks."""
import os
import sys
import shutil
import subprocess
import runpy
from pathlib import Path
import fcntl
import contextlib
import json

PIN="76aae74c6e1f834775f8df4700c79602c6a8b9ec"
ROOT=Path(__file__).resolve().parents[1]
CACHE=Path(os.environ.get("PANBIO_CCTBX_CACHE",str(Path.home()/".cache/panbio/cctbx-2024.10")))
CACHE.mkdir(parents=True,exist_ok=True)

def initialize(engine):
    import libtbx.load_env
    import libtbx
    from mmtbx.rotamer import sidechain_angles, rotamer_eval
    with (CACHE/"initialize.lock").open("w") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        props=CACHE/"mmtbx"/"rotamer"
        props.mkdir(parents=True,exist_ok=True)
        for name in ("sidechain_angles.props","rotamer_names.props"):
            shutil.copyfile(ROOT/"validation"/"cctbx_2024_10"/name,props/name)
        data=CACHE/"chem_data"/"rotarama_data"
        if not (data/".git").is_dir():
            data.mkdir(parents=True,exist_ok=True)
            subprocess.run(["git","init",str(data)],check=True,stdout=sys.stderr)
        if not (data/".panbio_reference_pin").exists() or (data/".panbio_reference_pin").read_text()!=PIN:
            subprocess.run(["git","-C",str(data),"fetch","--depth","1","https://github.com/rlabduke/rotarama_data.git",PIN],check=True,stdout=sys.stderr,timeout=180)
            subprocess.run(["git","-C",str(data),"checkout","--detach","FETCH_HEAD"],check=True,stdout=sys.stderr)
            (data/".panbio_reference_pin").write_text(PIN)
        # Explicitly prefer the writable, pinned reference data directory.
        libtbx.env.repository_paths.insert(0,libtbx.env.as_relocatable_path(str(CACHE)))
        sidechain_angles.find_source_dir=lambda optional=False: str(props)
        rotamer_eval.RotamerID.find_source_dir=staticmethod(lambda optional=False: str(props))
        from mmtbx.command_line import rebuild_rotarama_cache
        rebuild_rotarama_cache.run()
    for candidate in (Path("/usr/share/ccp4/monomers"),Path("/usr/share/ccp4/lib/data/monomers"),Path("/usr/share/monomers")):
        if (candidate/"list"/"mon_lib_list.cif").is_file():
            os.environ.setdefault("MMTBX_CCP4_MONOMER_LIB",str(candidate))
            break
    if engine in ("clashscore","molprobity") and not os.environ.get("MMTBX_CCP4_MONOMER_LIB") and not os.environ.get("CLIBD_MON"):
        mon=CACHE/"monomers"
        mon_pin="0af022bf6f7c401d59c7bf106e6709fc5f57c3d4"
        with (CACHE/"monomers.lock").open("w") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX)
            if not (mon/".git").is_dir():
                mon.mkdir(parents=True,exist_ok=True)
                subprocess.run(["git","init",str(mon)],check=True,stdout=sys.stderr)
            marker=mon/".panbio_reference_pin"
            if not marker.exists() or marker.read_text()!=mon_pin:
                subprocess.run(["git","-C",str(mon),"fetch","--depth","1","https://github.com/MonomerLibrary/monomers.git",mon_pin],check=True,stdout=sys.stderr,timeout=420)
                subprocess.run(["git","-C",str(mon),"checkout","--detach","FETCH_HEAD"],check=True,stdout=sys.stderr)
                if not (mon/"list"/"mon_lib_list.cif").is_file():
                    raise RuntimeError("CCP4 monomer library incomplete")
                marker.write_text(mon_pin)
        os.environ["MMTBX_CCP4_MONOMER_LIB"]=str(mon)
        os.environ["CLIBD_MON"]=str(mon)+"/"
        print("PanBio monomer reference pin:",mon_pin,file=sys.stderr)
    print("PanBio native reference pin:",PIN,file=sys.stderr)

def main():
    engine,pdb=sys.argv[1:]
    with contextlib.redirect_stdout(sys.stderr):
        initialize(engine)
    module={"rotalyze":"rotalyze","clashscore":"clashscore2","molprobity":"molprobity"}[engine]
    os.environ["LIBTBX_DISPATCHER_NAME"]="mmtbx."+module
    sys.argv=["mmtbx."+module,pdb]
    if engine in ("rotalyze","clashscore"):
        from iotbx.cli_parser import run_program
        if engine=="rotalyze":
            from mmtbx.programs.rotalyze import Program
        else:
            from mmtbx.programs.clashscore2 import Program
            sys.argv.extend(["keep_hydrogens=False","do_flips=False","nuclear=False"])
        with contextlib.redirect_stdout(sys.stderr):
            result=run_program(program_class=Program)
        if result is None or not hasattr(result,"as_JSON"):
            raise RuntimeError("Native validation did not return a result object")
        report=json.loads(result.as_JSON())
        if not isinstance(report,dict) or not report:
            raise RuntimeError("Native validation returned an empty report")
        print(json.dumps(report,indent=2))
    else:
        runpy.run_module("mmtbx.command_line."+module,run_name="__main__")

if __name__=="__main__":
    main()

"""Native CCTBX 2026.11 execution for the Conda-based Streamlit deployment."""
import contextlib
import fcntl
import json
import os
import sys
from pathlib import Path

def main():
    engine, pdb = sys.argv[1:]
    if engine not in ("rotalyze", "clashscore"):
        raise ValueError("Unsupported native validation engine")
    os.environ["LIBTBX_DISPATCHER_NAME"] = "mmtbx." + ("rotalyze" if engine=="rotalyze" else "clashscore2")
    with contextlib.redirect_stdout(sys.stderr):
        import libtbx.load_env
        import libtbx
        from iotbx.cli_parser import run_program
        # Do not proceed if the official reference package is missing.
        if not libtbx.env.find_in_repositories("chem_data/rotarama_data"):
            raise RuntimeError("Complete CCTBX chem_data reference package is unavailable")
        if engine=="rotalyze":
            from mmtbx.rotamer.rotamer_eval import RotamerEval
            lockdir=Path.home()/".cache"/"panbio"
            lockdir.mkdir(parents=True,exist_ok=True)
            with (lockdir/"conda-rotarama.lock").open("w") as lock:
                fcntl.flock(lock,fcntl.LOCK_EX)
                try:
                    RotamerEval()
                except Exception:
                    from mmtbx.command_line import rebuild_rotarama_cache
                    rebuild_rotarama_cache.run()
                    RotamerEval()
            from mmtbx.programs.rotalyze import Program
            args=[pdb,"verbose=True"]
        else:
            from mmtbx.programs.clashscore2 import Program
            args=[pdb,"verbose=True","keep_hydrogens=False","do_flips=False","ignore_missing_restraints=False"]
        result=run_program(program_class=Program,json=True,args=args,hide_parsing_output=True)
    report=json.loads(result) if isinstance(result,str) else result
    if not report.get("summary_results"):
        raise RuntimeError("Native engine returned no scientific summary")
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    main()

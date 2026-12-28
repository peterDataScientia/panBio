"""Command-line interface to the existing PanBio scientific engines."""
import argparse
import json
from pathlib import Path
import sys
from . import __version__


def main(argv=None):
    parser = argparse.ArgumentParser(prog="panbio")
    parser.add_argument("--version", action="version", version=__version__)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("doctor", help="Check DSSP availability")
    for name in ("dssp", "interactions"):
        cmd = commands.add_parser(name)
        cmd.add_argument("pdb", type=Path)
        cmd.add_argument("-o", "--output", type=Path, required=True)
    md = commands.add_parser("trajectory")
    md.add_argument("topology", type=Path)
    md.add_argument("trajectory", type=Path)
    md.add_argument("-o", "--output", type=Path, required=True)
    md.add_argument("--stride", type=int, default=1)
    md.add_argument("--max-frames", type=int, default=200)
    md.add_argument("--no-secondary", action="store_true")
    args = parser.parse_args(argv)
    try:
        if args.command == "doctor":
            from .analysis import dssp_info
            print(dssp_info()[1])
            return 0
        if args.command == "trajectory":
            from .dynamics import analyse_trajectory
            result = analyse_trajectory(args.topology.read_bytes(),
                args.topology.suffix.lower(), args.trajectory.read_bytes(),
                args.trajectory.suffix.lower(), stride=args.stride,
                max_frames=args.max_frames, secondary=not args.no_secondary)
        else:
            from .analysis import run_dssp, contact_screen
            if args.pdb.stat().st_size > 15 * 1024 * 1024:
                raise ValueError("Structure exceeds 15 MB")
            data = args.pdb.read_bytes()
            if args.command == "dssp":
                rows, bridges, hb, raw = run_dssp(data)
                result = dict(residues=rows, bridges=bridges, hydrogen_bonds=hb)
            else:
                result = contact_screen(data)
        with args.output.open("x", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2)
        return 0
    except Exception as exc:
        print(f"panbio: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())

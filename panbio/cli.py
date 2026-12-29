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
    for name in ("dssp", "interactions", "structure"):
        cmd = commands.add_parser(name)
        cmd.add_argument("pdb", type=Path)
        cmd.add_argument("-o", "--output", type=Path, required=True)
    native = commands.add_parser("molprobity", help="Native CCTBX validation ZIP (same engine as GUI)")
    native.add_argument("pdb", type=Path)
    native.add_argument("-o", "--output", type=Path, required=True)
    native.add_argument("--engines", nargs="+", choices=["ramalyze","rotalyze","cbetadev","clashscore","molprobity_score"], default=["rotalyze","clashscore"])
    md = commands.add_parser("trajectory")
    md.add_argument("topology", type=Path)
    md.add_argument("trajectory", type=Path)
    md.add_argument("-o", "--output", type=Path, required=True)
    md.add_argument("--stride", type=int, default=1)
    md.add_argument("--max-frames", type=int, default=200)
    md.add_argument("--no-secondary", action="store_true")
    for cmd in (commands.choices["structure"], md):
        cmd.add_argument("--width", type=float, default=130)
        cmd.add_argument("--height", type=float, default=100)
        cmd.add_argument("--font-scale", type=float, default=1.0)
        cmd.add_argument("--color", default="#184E77")
        cmd.add_argument("--figure-format", choices=["png", "svg"], default="png")
    args = parser.parse_args(argv)
    try:
        if args.command == "doctor":
            from .analysis import dssp_info
            print(dssp_info()[1])
            return 0
        if args.command == "molprobity":
            from .molprobity import validate, validation_zip
            if args.output.suffix.lower() != ".zip":
                raise ValueError("Native validation output must be a ZIP file")
            data = args.pdb.read_bytes()
            results = validate(data, args.engines)
            with args.output.open("xb") as handle:
                handle.write(validation_zip(args.pdb.name, data, results))
            return 0 if all(r["status"] == "Completed" for r in results.values()) else 2
        archive = args.command == "structure" or (args.command == "trajectory" and args.output.suffix.lower() == ".zip")
        if args.command == "structure" and args.output.suffix.lower() != ".zip":
            raise ValueError("Structure output must be a ZIP file")
        if archive:
            from .figure_style import configure_figures
            from .archive import structure_zip, trajectory_zip
            settings = dict(width_mm=args.width, height_mm=args.height, font_scale=args.font_scale,
                            color=args.color, format=args.figure_format, dpi=600)
            configure_figures(args.width, args.height, args.font_scale, args.color, output_format=args.figure_format)
        if args.command == "trajectory":
            from .dynamics import analyse_trajectory
            result = analyse_trajectory(args.topology.read_bytes(),
                args.topology.suffix.lower(), args.trajectory.read_bytes(),
                args.trajectory.suffix.lower(), stride=args.stride,
                max_frames=args.max_frames, secondary=not args.no_secondary)
            if archive:
                result = trajectory_zip(args.topology.name, args.trajectory.name, result, settings=settings)
        else:
            from .analysis import run_dssp, contact_screen, dssp_info
            if args.pdb.stat().st_size > 15 * 1024 * 1024:
                raise ValueError("Structure exceeds 15 MB")
            data = args.pdb.read_bytes()
            if args.command in ("dssp", "structure"):
                rows, bridges, hb, raw = run_dssp(data)
                if archive:
                    result = structure_zip(args.pdb.name, rows, bridges, hb, raw, data, engine=dssp_info()[1], settings=settings)
                else:
                    result = dict(residues=rows, bridges=bridges, hydrogen_bonds=hb)
            else:
                result = contact_screen(data)
        if archive:
            from zipfile import ZipFile
            from io import BytesIO
            with ZipFile(BytesIO(result)) as z:
                manifest = json.loads(z.read("manifest.json"))
            with args.output.open("xb") as handle:
                handle.write(result)
            incomplete = {k:v for k,v in manifest["sections"].items() if v.startswith("Incomplete:")}
            if incomplete:
                print(f"Archive saved with incomplete sections: {incomplete}", file=sys.stderr)
                return 2
        else:
            with args.output.open("x", encoding="utf-8") as handle:
                json.dump(result, handle, indent=2)
        return 0
    except Exception as exc:
        print(f"panbio: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())

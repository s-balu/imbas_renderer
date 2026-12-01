#!/usr/bin/env python3
"""Render a rotating, zooming gas and stellar density movie with IMBAS."""

import argparse
import math
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SNAPSHOT = ROOT / "data" / "snapshot_035.hdf5"
# Median stellar position in snapshot_035, rounded in native coordinate units.
CENTER = (35.232, 35.287, 35.157)


def parse_args(*, sph=False):
    parser = argparse.ArgumentParser(description=(
        "Render a galaxy movie with adaptive IMBAS SPH kernels." if sph else __doc__))
    parser.add_argument("snapshot", nargs="?", type=Path, default=SNAPSHOT,
                        help="single HDF5 snapshot (default: data/snapshot_035.hdf5)")
    parser.add_argument("-o", "--output", type=Path,
                        default=Path("galaxy_sph.mp4" if sph else "galaxy.mp4"))
    if sph:
        parser.set_defaults(binary=ROOT / "build" / "galaxy_sph" / "imbas_renderer")
    else:
        parser.add_argument("--binary", type=Path, default=ROOT / "imbas_renderer")
    parser.add_argument("--center", type=float, nargs=3, metavar=("X", "Y", "Z"),
                        help="galaxy center in snapshot units (preset for snapshot_035)")
    parser.add_argument("--start-width", type=float, default=0.1,
                        help="opening field of view in snapshot units (default: 0.1)")
    parser.add_argument("--end-width", type=float, default=0.025,
                        help="closing field of view in snapshot units (default: 0.025)")
    parser.add_argument("--degrees", type=float, default=145,
                        help="total rotation from first to last frame (default: 145)")
    parser.add_argument("--axis", type=float, nargs=3, default=(0.3, 1, 0.2),
                        metavar=("X", "Y", "Z"), help="rotation axis (default: 0.3 1 0.2)")
    parser.add_argument("--frames", type=int, default=180, help="frame count (default: 180)")
    parser.add_argument("--fps", type=int, default=30, help="playback rate (default: 30)")
    args = parser.parse_args()
    if not args.snapshot.is_file() or args.snapshot.suffix != ".hdf5":
        parser.error(f"expected a .hdf5 snapshot file, got {args.snapshot}")
    if args.center is None:
        if args.snapshot.resolve() != SNAPSHOT.resolve():
            parser.error("supply --center X Y Z for a different snapshot")
        args.center = CENTER
    values = [*args.center, *args.axis, args.degrees, args.start_width, args.end_width]
    if not all(map(math.isfinite, values)) or not any(args.axis):
        parser.error("camera values must be finite and the rotation axis must be nonzero")
    if not 0 < args.end_width < args.start_width:
        parser.error("widths must satisfy 0 < end-width < start-width")
    if args.frames < 2 or args.fps < 1:
        parser.error("at least two frames and a positive playback rate are required")
    if args.output.suffix.lower() != ".mp4":
        parser.error("output must be an .mp4 file")
    if sph and args.output.exists():
        parser.error(f"{args.output} already exists, choose a new filename with -o")
    if not sph and not args.binary.is_file():
        parser.error(f"renderer missing at {args.binary}, build it with make")
    if not shutil.which("ffmpeg"):
        parser.error("ffmpeg with libx264 is required on PATH")
    return args


def render_movie(args, *, sph=False):
    steps = args.frames - 1
    camera = [
        str(args.binary.resolve()), "-input", str(args.snapshot.resolve().with_suffix("")),
        "-units", "0", "-xc", str(args.center[0]), "-yc", str(args.center[1]),
        "-zc", str(args.center[2]), "-lbox", str(args.start_width),
        "-zoom", str(args.frames), "-zoom_factor", str((args.end_width / args.start_width) ** (1 / steps)),
        "-rot_dangle", str(args.degrees / steps), "-rot_axis", ",".join(map(str, args.axis)),
        "-lock_levels", "-no_inpaint", "-ngrid_z", "16",
    ]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=args.output.parent) as tmp:
        work = Path(tmp)
        for layer, palette in [("gas", "ice"), ("stars", "hot")]:
            print(f"Rendering {args.frames} {layer} frames...", flush=True)
            transfer = ["-opacity_func", "sqrt"]
            if sph:
                # Large, faint stellar kernels otherwise dominate the combined image.
                low_clip = "0.55" if layer == "stars" else "0.15"
                transfer = ["-opacity_func", "power", "-opacity_gamma", "1.5",
                            "-auto_pct_lo", low_clip, "-auto_pct_hi", "0.9998"]
            subprocess.run(camera + transfer + [f"-{layer}", "-colormap", palette, "-output", layer],
                           cwd=work, stdout=subprocess.DEVNULL, check=True)
            # IMBAS can report a PNG write error without a nonzero exit status.
            for index in range(args.frames):
                frame = work / f"{layer}.{index:04d}.png"
                if not frame.is_file() or frame.stat().st_size == 0:
                    raise OSError(f"missing or empty {layer} frame {index}")

        print("Combining layers and encoding H.264...", flush=True)
        gas_filter = "format=gbrp" if sph else "format=gbrp,gblur=sigma=1.3"
        graph = (f"[0:v]{gas_filter}[gas];[1:v]format=gbrp[stars];"
                 "[gas][stars]blend=all_mode=screen,pad=ceil(iw/2)*2:ceil(ih/2)*2")
        subprocess.run([
            "ffmpeg", "-nostdin", "-v", "error", "-xerror",
            "-framerate", str(args.fps), "-i", "gas.%04d.png",
            "-framerate", str(args.fps), "-i", "stars.%04d.png",
            "-filter_complex", graph, "-frames:v", str(args.frames),
            "-c:v", "libx264", "-crf", "18", "-pix_fmt", "yuv420p",
            "-movflags", "+faststart", "movie.mp4",
        ], cwd=work, check=True)
        if sph:
            # Publish atomically only if the destination is still free.
            args.output.hardlink_to(work / "movie.mp4")
        else:
            (work / "movie.mp4").replace(args.output)
    print(args.output.resolve())


if __name__ == "__main__":
    try:
        render_movie(parse_args())
    except (OSError, subprocess.CalledProcessError) as error:
        sys.exit(str(error))

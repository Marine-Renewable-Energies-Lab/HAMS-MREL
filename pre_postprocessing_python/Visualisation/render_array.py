"""
Render the ParaView time series written by `array_animation.py convert` to PNG frames and an MP4 movie.

Usage (with ParaView's Python):
    pvpython render_array.py <convert_dir> [--out DIR] [--width 1920 --height 1080 --fps 30] [--range R]
                                           [--camera X Y Z --focus X Y Z] [--zoom F] [--frames FIRST LAST]

The sea surface is coloured by the elevation eta on a diverging map symmetric about 0 (default range +-1.5 times the
group peak amplitude, read from README.txt), or with --field eta_bodies by the waves of the bodies alone (eta minus
the incident wave; default range +-0.3 times the peak amplitude), or with --field eta2 by the second-order elevation
(from convert --second-order; default range +-0.15 times the peak amplitude); the surface shape is the total elevation either way; the hulls are grey and the topsides (drawn above the waterline for the look
only) light grey. The default camera is framed on the bodies, from above and behind the incoming group (--zoom moves it closer
or further); --frames renders a few frames only, to try a view. Frames are saved as frame.####.png; when ffmpeg is on the PATH they are joined into movie.mp4 (H.264,
yuv420p), otherwise the ffmpeg command is printed.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys


def peak_amplitude(convert_dir):
    try:
        with open(os.path.join(convert_dir, "README.txt")) as f:
            m = re.search(r"peak amplitude ([0-9.eE+-]+) m", f.read())
        return float(m.group(1)) if m else 1.0
    except IOError:
        return 1.0


def has_second_order(convert_dir):
    try:
        with open(os.path.join(convert_dir, "README.txt")) as f:
            return any(l.startswith("second order:") for l in f)
    except IOError:
        return False


def main(argv=None):
    p = argparse.ArgumentParser(description="Render an array_animation.py time series")
    p.add_argument("convert_dir")
    p.add_argument("--out")
    p.add_argument("--width", type=int, default=1920)
    p.add_argument("--height", type=int, default=1080)
    p.add_argument("--fps", type=int, default=30)
    p.add_argument("--range", type=float)
    p.add_argument("--field", choices=("eta", "eta_bodies", "eta2"), default="eta",
                   help="colour by the total elevation, by the waves of the bodies alone (eta minus the incident wave), "
                        "or by the second-order elevation (convert --second-order)")
    p.add_argument("--camera", type=float, nargs=3)
    p.add_argument("--focus", type=float, nargs=3)
    p.add_argument("--zoom", type=float, default=1.15, help="camera distance factor (below 1 is closer)")
    p.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "LAST"), help="render only these frames")
    args = p.parse_args(argv)
    from paraview import simple as pv

    src = os.path.abspath(args.convert_dir)
    out = os.path.abspath(args.out or src)
    if not os.path.isdir(out):
        os.makedirs(out)
    rng = args.range or {"eta": 1.5, "eta_bodies": 0.3, "eta2": 0.15}[args.field] * peak_amplitude(src)
    second = has_second_order(src)
    if args.field == "eta2" and not second:
        raise SystemExit("%s has no second-order elevation: run convert with --second-order" % src)

    view = pv.CreateView("RenderView")
    view.ViewSize = [args.width, args.height]
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.BackgroundColorMode = "Gradient"
    view.Background = [0.93, 0.96, 1.0]
    view.Background2 = [0.55, 0.70, 0.88]

    surface = pv.PVDReader(FileName=os.path.join(src, "surface.pvd"))
    hulls = pv.PVDReader(FileName=os.path.join(src, "hulls.pvd"))
    tops = pv.PVDReader(FileName=os.path.join(src, "topsides.pvd"))

    sd = pv.Show(surface, view)
    pv.ColorBy(sd, ("POINTS", args.field))
    lut = pv.GetColorTransferFunction(args.field)
    lut.ApplyPreset("Cool to Warm", True)
    lut.RescaleTransferFunction(-rng, rng)
    lut.AutomaticRescaleRangeMode = "Never"
    sd.Specular = 0.3
    sd.Interpolation = "Gouraud"
    bar = pv.GetScalarBar(lut, view)
    bar.Title = {"eta": "free-surface elevation (m)", "eta_bodies": "waves of the buoys: elevation minus incident (m)",
                 "eta2": "second-order elevation (m)"}[args.field]
    bar.ComponentTitle = ""
    bar.TitleColor = bar.LabelColor = [0.1, 0.1, 0.15]
    sd.SetScalarBarVisibility(view, True)

    hd = pv.Show(hulls, view)
    pv.ColorBy(hd, None)
    hd.AmbientColor = hd.DiffuseColor = [0.45, 0.47, 0.50]
    td = pv.Show(tops, view)
    pv.ColorBy(td, None)
    td.AmbientColor = td.DiffuseColor = [0.80, 0.81, 0.83]

    text = pv.Text(Text="HAMS-MREL: wave group passing freely floating buoys (%s)" % (
        "first + second order, second order partial near the buoys; true scale" if second else
        "linear theory, true scale"))
    tdp = pv.Show(text, view)
    tdp.FontSize = 14
    tdp.Color = [0.1, 0.1, 0.15]
    tdp.WindowLocation = "Upper Left Corner"
    timer = pv.AnnotateTimeFilter(surface)
    timer.Format = "t = {time:.1f} s"
    tm = pv.Show(timer, view)
    tm.FontSize = 14
    tm.Color = [0.1, 0.1, 0.15]
    tm.WindowLocation = "Upper Right Corner"

    # default camera: framed on the bodies (not the whole surface), from behind the incoming waves, to one side
    pv.UpdatePipeline(time=0.0, proxy=hulls)
    b = hulls.GetDataInformation().GetBounds()
    cx, cy = 0.5 * (b[0] + b[1]), 0.5 * (b[2] + b[3])
    span = max(b[1] - b[0], b[3] - b[2], 50.0) * args.zoom
    view.CameraFocalPoint = args.focus or [cx, cy, 0.0]
    view.CameraPosition = args.camera or [cx - 0.55 * span, cy - 0.85 * span, 0.40 * span]
    view.CameraViewUp = [0.0, 0.0, 1.0]
    view.CameraViewAngle = 30

    scene = pv.GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    extra = {"FrameWindow": list(args.frames)} if args.frames else {}
    pv.SaveAnimation(os.path.join(out, "frame.png"), view, ImageResolution=[args.width, args.height],
                     FrameRate=args.fps, **extra)
    if args.frames:
        return 0
    cmd = ["ffmpeg", "-y", "-framerate", str(args.fps), "-i", os.path.join(out, "frame.%04d.png"), "-c:v", "libx264",
           "-pix_fmt", "yuv420p", "-crf", "18", os.path.join(out, "movie.mp4")]
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from get_tools import find_tool
    ffmpeg = find_tool("ffmpeg")
    if ffmpeg:
        cmd[0] = ffmpeg
        subprocess.check_call(cmd)
        print("movie:", os.path.join(out, "movie.mp4"))
    else:
        print("ffmpeg is not on the PATH; join the frames with:\n  " + " ".join(cmd))
    return 0


if __name__ == "__main__":
    sys.exit(main())

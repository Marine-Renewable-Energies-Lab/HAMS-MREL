"""
Download ParaView and ffmpeg for render_array.py into the git-ignored folder Visualisation/tools, checked against the
checksums their sites publish. Standard library only.

Usage:
    python -I get_tools.py [--only paraview|ffmpeg] [--dest DIR]

Pinned versions: ParaView 5.13.3 from paraview.org (MD5 of its md5sum.txt) and, on Windows, the ffmpeg 9.1 essentials
build from gyan.dev, the Windows build that ffmpeg.org links to (SHA-256 published next to it; GPL). On Linux ffmpeg comes
from the system (e.g. `sudo apt install ffmpeg`); on macOS install both from their sites (ParaView ships as a .dmg).
Nothing is downloaded if a tool is already there. render_array.py finds the tools here, then on the PATH.
"""

import argparse
import hashlib
import os
import shutil
import subprocess
import sys
import tarfile
import urllib.request
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = os.path.join(HERE, "tools")

PARAVIEW = "https://www.paraview.org/paraview-downloads/download.php?submit=Download&version=v5.13&type=binary&os=%s&" \
           "downloadFile=%s"


def downloads(platform=None):
    """The pinned archives for the platform (sys.platform form): {"paraview": spec or None, "ffmpeg": spec or None},
    spec = {"url", "file", "md5" or "sha256"}."""
    platform = platform or sys.platform
    if platform.startswith("win"):
        f = "ParaView-5.13.3-Windows-Python3.10-msvc2017-AMD64.zip"
        return {"paraview": {"url": PARAVIEW % ("Windows", f), "file": f, "md5": "6d91d4c8684327ca9caaa94abe769925"},
                "ffmpeg": {"url": "https://www.gyan.dev/ffmpeg/builds/packages/ffmpeg-9.1-essentials_build.zip",
                           "file": "ffmpeg-9.1-essentials_build.zip",
                           "sha256": "b9bbbb3acece000cbeec994f856649354e52c773807841e78908374b24d658fd"}}
    if platform.startswith("linux"):
        f = "ParaView-5.13.3-MPI-Linux-Python3.10-x86_64.tar.gz"
        return {"paraview": {"url": PARAVIEW % ("Linux", f), "file": f, "md5": "7cff200a718e7af717f745d5b65beb28"},
                "ffmpeg": None}
    return {"paraview": None, "ffmpeg": None}


def verify(path, spec):
    """Stop unless the file has the checksum of the spec (md5 or sha256)."""
    algo = "sha256" if "sha256" in spec else "md5"
    h = hashlib.new(algo)
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    if h.hexdigest().lower() != spec[algo].lower():
        try:
            os.remove(path)
        except OSError:
            pass
        raise SystemExit("%s: %s %s does not match the published %s; the file was removed"
                         % (path, algo, h.hexdigest(), spec[algo]))


def safe_extract(archive, dest):
    """Unpack a .zip or .tar.gz, refusing absolute paths and paths that leave dest."""
    root = os.path.realpath(dest)

    def check(name):
        target = os.path.realpath(os.path.join(root, name))
        if os.path.isabs(name) or name.startswith(("/", "\\")) or not (target == root or
                                                                       target.startswith(root + os.sep)):
            raise SystemExit("%s: unsafe path %r in the archive; nothing unpacked" % (archive, name))

    os.makedirs(root, exist_ok=True)
    if archive.endswith(".zip"):
        with zipfile.ZipFile(archive) as z:
            for n in z.namelist():
                check(n)
            z.extractall(root)
    else:
        with tarfile.open(archive) as t:
            members = t.getmembers()
            for m in members:
                check(m.name)
                if m.issym() or m.islnk():
                    check(os.path.join(os.path.dirname(m.name), m.linkname))
            t.extractall(root, members)


def find_tool(name, tools=TOOLS, platform=None):
    """Path of the executable `name` (pvpython, ffmpeg) under tools/<paraview|ffmpeg>/*/bin, else on the PATH, else
    None."""
    platform = platform or sys.platform
    exe = name + (".exe" if platform.startswith("win") else "")
    for sub in ("paraview", "ffmpeg"):
        base = os.path.join(tools, sub)
        if os.path.isdir(base):
            for d in sorted(os.listdir(base)):
                p = os.path.join(base, d, "bin", exe)
                if os.path.isfile(p):
                    return p
    if platform == sys.platform:
        return shutil.which(name)
    return None


def fetch(spec, sub, tools):
    dest = os.path.join(tools, sub)
    os.makedirs(dest, exist_ok=True)
    path = os.path.join(dest, spec["file"])
    print("downloading %s" % spec["url"])
    try:
        with urllib.request.urlopen(spec["url"]) as r, open(path, "wb") as f:
            shutil.copyfileobj(r, f, 1 << 20)
    except OSError as e:
        # an old Python can have an outdated certificate store; curl (Windows 10 and later, Linux) uses the system's.
        # Certificates stay checked either way, and the checksum below guards the file.
        curl = shutil.which("curl")
        if not curl:
            raise SystemExit("download failed (%s) and curl is not available" % e)
        print("Python could not download it (%s); using curl" % e)
        subprocess.check_call([curl, "-fsSL", "-o", path, spec["url"]])
    verify(path, spec)
    print("checksum ok; unpacking")
    safe_extract(path, dest)
    os.remove(path)


def main(argv=None):
    p = argparse.ArgumentParser(description="Download ParaView and ffmpeg for render_array.py")
    p.add_argument("--only", choices=("paraview", "ffmpeg"))
    p.add_argument("--dest", default=TOOLS)
    args = p.parse_args(argv)
    specs = downloads()
    for sub, exe in (("paraview", "pvpython"), ("ffmpeg", "ffmpeg")):
        if args.only and args.only != sub:
            continue
        have = find_tool(exe, args.dest)
        if have:
            print("%s: found %s" % (sub, have))
            continue
        if specs[sub] is None:
            print("%s: no pinned download for this platform; install it from %s and put it on the PATH" % (
                sub, "https://www.paraview.org/download/" if sub == "paraview" else "https://ffmpeg.org/download.html"))
            continue
        fetch(specs[sub], sub, args.dest)
        print("%s: %s" % (sub, find_tool(exe, args.dest)))
    pv = find_tool("pvpython", args.dest)
    if pv:
        print("render with:\n  \"%s\" %s <convert_dir>" % (pv, os.path.join(HERE, "render_array.py")))
    return 0


if __name__ == "__main__":
    sys.exit(main())

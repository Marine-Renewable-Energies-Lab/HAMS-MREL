"""Tests of get_tools.py without the network: the pinned downloads per platform, the checksum check, safe unpacking,
and finding pvpython and ffmpeg in the tools folder."""

import hashlib
import io
import os
import sys
import tarfile
import zipfile

import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import get_tools as gt  # noqa: E402


def test_pinned_downloads():
    win = gt.downloads("win32")
    assert win["paraview"]["url"].endswith("ParaView-5.13.3-Windows-Python3.10-msvc2017-AMD64.zip")
    assert win["paraview"]["md5"] == "6d91d4c8684327ca9caaa94abe769925"
    assert win["ffmpeg"]["sha256"] == "b9bbbb3acece000cbeec994f856649354e52c773807841e78908374b24d658fd"
    lin = gt.downloads("linux")
    assert lin["paraview"]["md5"] == "7cff200a718e7af717f745d5b65beb28" and lin["ffmpeg"] is None
    assert gt.downloads("darwin") == {"paraview": None, "ffmpeg": None}


def test_verify(tmp_path):
    f = tmp_path / "a.bin"
    f.write_bytes(b"hams")
    gt.verify(str(f), {"sha256": hashlib.sha256(b"hams").hexdigest()})
    gt.verify(str(f), {"md5": hashlib.md5(b"hams").hexdigest()})
    with pytest.raises(SystemExit):
        gt.verify(str(f), {"md5": "0" * 32})


def test_safe_extract_rejects_paths(tmp_path):
    z = tmp_path / "bad.zip"
    with zipfile.ZipFile(str(z), "w") as f:
        f.writestr("../evil.txt", "x")
    with pytest.raises(SystemExit):
        gt.safe_extract(str(z), str(tmp_path / "out"))
    t = tmp_path / "bad.tar.gz"
    with tarfile.open(str(t), "w:gz") as f:
        info = tarfile.TarInfo("/abs.txt")
        info.size = 1
        f.addfile(info, io.BytesIO(b"x"))
    with pytest.raises(SystemExit):
        gt.safe_extract(str(t), str(tmp_path / "out2"))


def test_safe_extract_ok(tmp_path):
    z = tmp_path / "ok.zip"
    with zipfile.ZipFile(str(z), "w") as f:
        f.writestr("ffmpeg-9.1/bin/ffmpeg.exe", "x")
    gt.safe_extract(str(z), str(tmp_path / "out"))
    assert (tmp_path / "out" / "ffmpeg-9.1" / "bin" / "ffmpeg.exe").exists()


@pytest.mark.parametrize("plat,exe", [("win32", ".exe"), ("linux", "")])
def test_find_in_tools(tmp_path, plat, exe):
    (tmp_path / "ffmpeg" / "ffmpeg-9.1-essentials_build" / "bin").mkdir(parents=True)
    (tmp_path / "ffmpeg" / "ffmpeg-9.1-essentials_build" / "bin" / ("ffmpeg" + exe)).write_text("x")
    (tmp_path / "paraview" / "ParaView-5.13.3" / "bin").mkdir(parents=True)
    (tmp_path / "paraview" / "ParaView-5.13.3" / "bin" / ("pvpython" + exe)).write_text("x")
    assert gt.find_tool("ffmpeg", str(tmp_path), plat).endswith("ffmpeg" + exe)
    assert gt.find_tool("pvpython", str(tmp_path), plat).endswith("pvpython" + exe)
    assert gt.find_tool("nothing-like-this", str(tmp_path), plat) is None

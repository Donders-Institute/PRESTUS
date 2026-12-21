"""launcher_icon: the icon file the installers give the 'PRESTUS Nexus' launcher."""

import struct
import sys

import pytest

pytest.importorskip("PyQt6.QtGui")

from prestus_nexus import launcher_icon  # noqa: E402

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"


def test_png(tmp_path):
    out = tmp_path / "sub" / "icon.png"            # the folder is made on the way
    assert launcher_icon.main([str(out)]) == 0
    data = out.read_bytes()
    assert data[:8] == PNG_MAGIC
    assert struct.unpack(">II", data[16:24]) == (256, 256)


def test_ico_holds_every_size_as_png(tmp_path):
    out = tmp_path / "icon.ico"
    assert launcher_icon.main([str(out)]) == 0
    data = out.read_bytes()
    reserved, kind, count = struct.unpack("<HHH", data[:6])
    assert (reserved, kind, count) == (0, 1, len(launcher_icon.ICO_SIZES))
    for i, size in enumerate(launcher_icon.ICO_SIZES):
        w, h, _, _, planes, bits, length, offset = struct.unpack("<BBBBHHII", data[6 + 16 * i:22 + 16 * i])
        assert (w, h) == (size % 256, size % 256) and (planes, bits) == (1, 32)
        image = data[offset:offset + length]
        assert image[:8] == PNG_MAGIC
        assert struct.unpack(">II", image[16:24]) == (size, size)


@pytest.mark.skipif(sys.platform != "darwin", reason="iconutil is part of macOS")
def test_icns(tmp_path):
    out = tmp_path / "AppIcon.icns"
    assert launcher_icon.main([str(out)]) == 0
    data = out.read_bytes()
    assert data[:4] == b"icns" and struct.unpack(">I", data[4:8])[0] == len(data)


def test_icon_is_opaque_logo_on_transparent_margin():
    from PyQt6.QtGui import QImage

    from prestus_nexus.ui.style import logo_path
    logo = QImage(str(logo_path(None)))
    img = launcher_icon.render(256, logo, 100 / 1024)
    assert img.pixelColor(2, 2).alpha() == 0            # outside the rounded square
    assert img.pixelColor(128, 30).alpha() == 255       # inside it, above the logo
    assert img.pixelColor(128, 30).name() == "#ffffff"


@pytest.mark.parametrize("name", ["icon.svg", "icon", "a.ico b.png"])
def test_unknown_format_is_refused(tmp_path, name):
    args = name.split()
    assert launcher_icon.main([str(tmp_path / a) for a in args]) == 2
    assert not any(tmp_path.iterdir())


def test_missing_logo_fails_without_writing(tmp_path, monkeypatch):
    import prestus_nexus.ui.style as style
    monkeypatch.setattr(style, "logo_path", lambda root: None)
    out = tmp_path / "icon.png"
    assert launcher_icon.main([str(out)]) == 1
    assert not out.exists()

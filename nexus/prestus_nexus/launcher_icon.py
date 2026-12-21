"""Icon file for the 'PRESTUS Nexus' launcher that the installers add.

    python -m prestus_nexus.launcher_icon OUT     # OUT ends in .icns, .ico or .png

The icon is drawn at install time from the report logo
(functions/report/assets/logo_PRESTUS.png), the same logo as the Dock icon
(ui/style.app_icon), so no icon binary is kept in git. Exits with 1 if the logo
cannot be read or the file cannot be written; the installers then keep the
generic icon.
"""

from __future__ import annotations

import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ICO_SIZES = (16, 24, 32, 48, 64, 128, 256)
ICONSET = (("16x16", 16), ("16x16@2x", 32), ("32x32", 32), ("32x32@2x", 64),
           ("128x128", 128), ("128x128@2x", 256), ("256x256", 256),
           ("256x256@2x", 512), ("512x512", 512), ("512x512@2x", 1024))


def render(size: int, logo, margin: float):
    """The logo, centred on a white rounded square inset by `margin` (fraction of size)."""
    from PyQt6.QtCore import QRectF, Qt
    from PyQt6.QtGui import QColor, QImage, QPainter, QPainterPath

    img = QImage(size, size, QImage.Format.Format_ARGB32_Premultiplied)
    img.fill(Qt.GlobalColor.transparent)
    p = QPainter(img)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    inset = size * margin
    body = size - 2 * inset
    path = QPainterPath()
    path.addRoundedRect(QRectF(inset, inset, body, body), body * 0.2237, body * 0.2237)
    p.fillPath(path, QColor("#ffffff"))
    scale = 0.82 * body / max(logo.width(), logo.height())
    w, h = logo.width() * scale, logo.height() * scale
    p.drawImage(QRectF((size - w) / 2, (size - h) / 2, w, h), logo)
    p.end()
    return img


def png_bytes(img) -> bytes:
    from PyQt6.QtCore import QBuffer, QIODevice

    buf = QBuffer()
    buf.open(QIODevice.OpenModeFlag.WriteOnly)
    img.save(buf, "PNG")
    return bytes(buf.data())


def write_ico(out: Path, logo) -> None:
    """Windows icon: PNG images in an ICO container (read by Windows Vista and later)."""
    images = [png_bytes(render(s, logo, 1 / 32)) for s in ICO_SIZES]
    header = struct.pack("<HHH", 0, 1, len(images))
    offset = len(header) + 16 * len(images)
    entries = b""
    for s, data in zip(ICO_SIZES, images):
        entries += struct.pack("<BBBBHHII", s % 256, s % 256, 0, 0, 1, 32, len(data), offset)
        offset += len(data)
    out.write_bytes(header + entries + b"".join(images))


def write_icns(out: Path, logo) -> None:
    """macOS icon: an iconset compiled by iconutil (part of macOS). Apple's grid leaves
    a 100/1024 transparent margin around the rounded square."""
    with tempfile.TemporaryDirectory() as tmp:
        iconset = Path(tmp) / "AppIcon.iconset"
        iconset.mkdir()
        for name, s in ICONSET:
            render(s, logo, 100 / 1024).save(str(iconset / f"icon_{name}.png"), "PNG")
        subprocess.run(["iconutil", "-c", "icns", "-o", str(out), str(iconset)], check=True)


def main(argv: list[str] | None = None) -> int:
    argv = sys.argv[1:] if argv is None else argv
    if len(argv) != 1 or Path(argv[0]).suffix.lower() not in (".icns", ".ico", ".png"):
        print(__doc__.strip().splitlines()[2].strip(), file=sys.stderr)
        return 2
    out = Path(argv[0])
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PyQt6.QtGui import QGuiApplication, QImage

    from .ui.style import logo_path

    app = QGuiApplication.instance() or QGuiApplication(sys.argv[:1])  # noqa: F841 (keeps Qt alive)
    src = logo_path(None)
    logo = QImage(str(src)) if src else QImage()
    if logo.isNull():
        print("launcher icon: logo_PRESTUS.png not found or unreadable", file=sys.stderr)
        return 1
    try:
        out.parent.mkdir(parents=True, exist_ok=True)
        suffix = out.suffix.lower()
        if suffix == ".icns":
            write_icns(out, logo)
        elif suffix == ".ico":
            write_ico(out, logo)
        elif not render(256, logo, 1 / 32).save(str(out), "PNG"):
            raise OSError(f"could not write {out}")
    except (OSError, subprocess.CalledProcessError) as exc:
        print(f"launcher icon: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

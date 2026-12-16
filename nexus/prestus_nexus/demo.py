"""Free-water demo study: a first run without MRI or SimNIBS.

The documentation recommends starting in free water. The demo writes the settings of
examples/example_progress_water.yaml (single-element 250 kHz bowl on a 1 mm grid, an acoustic
and a thermal simulation, live view) into a study config in a folder the user chooses, with
the three paths filled in. The example file stays the single source of the settings.
"""

from __future__ import annotations

from pathlib import Path

from . import yamlio

EXAMPLE = Path("examples") / "example_progress_water.yaml"
DEMO_NAME = "config_water_demo.yaml"
OUTPUT_NAME = "prestus_sim"
HEADER = ("PRESTUS free-water demo, written by the Nexus (QuickStart > Free-water demo).\n"
          "Settings from examples/example_progress_water.yaml: no MRI, no SimNIBS, an acoustic and a\n"
          "thermal simulation with live view, on a CPU. Results go to path.sim.")


def example_path(prestus_root: str | Path) -> Path:
    return Path(prestus_root) / EXAMPLE


def demo_settings(prestus_root: str | Path, folder: str | Path) -> dict:
    """The example's settings with path.sim, path.anat and path.seg set for `folder`.

    `platform` is dropped so the study uses the default ('auto': the cluster where a
    scheduler is found, else this computer), and the run goes where the user works."""
    data = yamlio.load_file(example_path(prestus_root))
    if not isinstance(data, dict):
        raise ValueError(f"{example_path(prestus_root)} is not a YAML mapping")
    folder = Path(folder).expanduser().resolve()
    data.pop("platform", None)
    data["path"] = {"sim": str(folder / OUTPUT_NAME),
                    "anat": str(folder),      # not read in water, but load_parameters needs it
                    "seg": str(folder)}
    return data


def write_water_demo(prestus_root: str | Path, folder: str | Path) -> Path:
    """Write `folder`/config_water_demo.yaml and return its path (the folder is created)."""
    folder = Path(folder).expanduser().resolve()
    folder.mkdir(parents=True, exist_ok=True)
    target = folder / DEMO_NAME
    yamlio.dump_file(target, demo_settings(prestus_root, folder), header=HEADER)
    return target

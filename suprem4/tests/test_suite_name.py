#!/usr/bin/env python3
"""The suite's name: Bird's Beak TCAD, Open TCAD up to v0.46. The old name must not come back, and settings,
environment variables and installations from before the renaming must keep working."""
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "workbench"), str(ROOT / "suprem_viewer"), str(ROOT / "suprem_viewer/webapp")]
import fab_flow  # noqa: E402
import tcad_paths  # noqa: E402

# history and dated notes; model files, whose text is part of a saved run's key; Genius sources, whose
# change would mark every installed Genius as out of date
HISTORY = ("CHANGELOG.md", "docs/whats-new.md", "suprem4/doc/", "suprem4/data/models/", "Genius-TCAD-Open/")
# files that accept the old names
COMPATIBILITY = (
    ".github/workflows/ci.yml", "compose.yaml", "install.sh", "packaging/docker-entrypoint.sh",
    "packaging/linux/run-docker.sh", "packaging/macos/run-docker.command", "packaging/tcad-selftest",
    "packaging/windows/install-wsl2.ps1", "packaging/windows/run-docker.bat", "suprem4/tests/test_suite_name.py",
    "suprem_viewer/webapp/server.py", "suprem_viewer/webgl_3d.py", "tests/run_all.sh", "workbench/tcad_paths.py")


def test_old_name_is_gone():
    found = subprocess.run(["git", "-C", str(ROOT), "grep", "-InE", r"[Oo]pen[ _-]?(<[a-z]+>)?(TCAD|tcad)|OPEN[ _-]?TCAD"],
                           capture_output=True, text=True)
    if found.returncode > 1:
        return "SKIP (no git checkout)"
    wrong = [line for line in found.stdout.splitlines()
             if not line.startswith(HISTORY + COMPATIBILITY) and "v0.46" not in line]
    assert not wrong, "the old name is back:\n" + "\n".join(line[:200] for line in wrong)
    return None


def test_settings_saved_under_the_old_name():
    kept = tcad_paths.CONFIG_DIR, tcad_paths.SETTINGS_FILE
    with tempfile.TemporaryDirectory() as tmp:
        tcad_paths.CONFIG_DIR = Path(tmp) / "birdsbeak"
        tcad_paths.SETTINGS_FILE = tcad_paths.CONFIG_DIR / "settings.json"
        old = Path(tmp) / "open-tcad/settings.json"
        try:
            assert tcad_paths.load_settings() == {}
            old.parent.mkdir()
            old.write_text(json.dumps({"genius_cores": 4, "ui_scale": "1.5"}))
            assert tcad_paths.load_settings() == {"genius_cores": 4, "ui_scale": "1.5"}
            tcad_paths.save_settings({**tcad_paths.load_settings(), "genius_cores": 2})
            assert tcad_paths.load_settings() == {"genius_cores": 2, "ui_scale": "1.5"}
            assert json.loads(old.read_text())["genius_cores"] == 4       # an older installation keeps its own
            tcad_paths.save_settings({})
            assert tcad_paths.load_settings() == {}                       # cleared, not taken over again
        finally:
            tcad_paths.CONFIG_DIR, tcad_paths.SETTINGS_FILE = kept


def test_environment_variables():
    import server
    import webgl_3d
    kept = dict(os.environ)
    try:
        for read in (server._env, webgl_3d.env):
            for name in ("BIRDSBEAK_WEBGL_PORT", "OPEN_TCAD_WEBGL_PORT"):
                os.environ.pop(name, None)
            assert read("WEBGL_PORT", "0") == "0"
            os.environ["OPEN_TCAD_WEBGL_PORT"] = "9001"
            assert read("WEBGL_PORT", "0") == "9001"
            os.environ["BIRDSBEAK_WEBGL_PORT"] = "9002"
            assert read("WEBGL_PORT", "0") == "9002"
            os.environ["BIRDSBEAK_WEBGL_PORT"] = ""                       # compose.yaml passes unset ones empty
            assert read("WEBGL_PORT", "0") == "9001"
    finally:
        os.environ.clear()
        os.environ.update(kept)


def test_saved_runs_follow_the_simulator_in_both_folders():
    """engine_identity names the installed executable and data files in share/birdsbeak and in share/open-tcad."""
    kept = dict(os.environ)
    try:
        for share in ("birdsbeak", "open-tcad"):
            with tempfile.TemporaryDirectory() as tmp:
                prefix = Path(tmp).resolve()
                for file in ("bin/suprem4", f"share/{share}/suprem4/bin/suprem4", f"share/{share}/suprem4/data/modelrc"):
                    (prefix / file).parent.mkdir(parents=True, exist_ok=True)
                    (prefix / file).write_text("x")
                os.environ["TCAD_SUPREM4"] = str(prefix / "bin/suprem4")
                os.environ["SUPREM4_BUILD"] = str(prefix / "none")
                before = fab_flow.engine_identity()
                assert f"{prefix}/share/{share}/suprem4/bin/suprem4:1:" in before, before
                (prefix / f"share/{share}/suprem4/data/modelrc").write_text("xy")
                assert fab_flow.engine_identity() != before
    finally:
        os.environ.clear()
        os.environ.update(kept)


def test_logo_copies_match():
    """packaging/logo/make_logo.py writes every copy; none is edited by hand."""
    small = (ROOT / "packaging/logo/birdsbeak-icon-small.svg").read_bytes()
    for copy in ("suprem_viewer/webapp/static/img", "pages/img"):
        file = ROOT / copy / "birdsbeak-icon-small.svg"
        assert not file.parent.is_dir() or file.read_bytes() == small, file
    for page in ("fab.html", "index.html"):
        text = (ROOT / "suprem_viewer/webapp/static" / page).read_text(encoding="utf-8")
        assert not re.search("◆", text) and text.count("/img/birdsbeak-icon-small.svg") == 2, page


if __name__ == "__main__":
    for test_name, test in [(n, f) for n, f in globals().items() if n.startswith("test_")]:
        print(f"{'PASS' if (note := test()) is None else note} {test_name}")

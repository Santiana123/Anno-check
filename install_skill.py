"""Install one self-contained skill with the same source as this checkout."""

import argparse, os, shutil, sys, tempfile, zipfile
from pathlib import Path

root = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument(
    "--dest",
    type=Path,
    default=Path(os.environ.get("CODEX_HOME", Path.home() / ".codex")) / "skills",
)
p.add_argument(
    "--zip", type=Path, help="build a portable archive instead of installing"
)
args = p.parse_args()


def populate(path):
    ignore = shutil.ignore_patterns("__pycache__", "*.pyc")
    shutil.copytree(root / "skills/anno-check", path, ignore=ignore)
    shutil.copytree(root / "annocheck", path / "scripts/annocheck", ignore=ignore)


if args.zip:
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "anno-check"
        populate(path)
        with zipfile.ZipFile(args.zip, "w", zipfile.ZIP_DEFLATED) as f:
            for file in sorted(path.rglob("*")):
                if file.is_file():
                    f.write(file, file.relative_to(tmp))
    print(args.zip)
else:
    path = args.dest / "anno-check"
    if path.exists():
        sys.exit(f"{path} already exists. Move it aside or choose another --dest.")
    populate(path)
    print(path)

"""Compare a working version and a release directory before publishing."""

import argparse
import hashlib
import sys
from pathlib import Path

ROOT_FILES = (".gitignore", "CHANGELOG.md", "CITATION.cff", "LICENSE", "README.md", "pyproject.toml")
RELEASE_DIRS = (".github", "config", "data", "docs", "examples", "reproduce", "scripts", "src", "tests")
REQUIRED_MODEL_FILES = (
    "src/station_report.py", "src/report.html", "src/diagnose.py", "config/rules.json", "config/diet_library.json", "config/feeding_references.json", "config/aliases.json", "config/guild_priors.json",
    "data/LICENSE-DATA.md", "data/taxonomy_snapshot.csv", "data/changjiang2-traits.csv",
    "data/changjiang2-traits-mr-scenario.csv", "data/macrozoobenthos_wadden_sea_2019.csv", "data/wadden-traits.csv",
)
OPTIONAL_FILES = {"data/vernacular_crosswalk.csv"}


def manifest(root):
    files = {root / name for name in ROOT_FILES if (root / name).is_file()}
    for name in RELEASE_DIRS:
        files.update(path for path in (root / name).rglob("*")
                     if path.is_file() and "__pycache__" not in path.relative_to(root).parts
                     and path.suffix not in {".pyc", ".pyo"})
    return {path.relative_to(root).as_posix(): hashlib.sha256(path.read_bytes()).hexdigest() for path in files}


def report_files(label, names):
    if names:
        print(f"{label} {len(names)} 个文件", file=sys.stderr)
        for name in sorted(names):
            print(f"  {name}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="工作版本目录")
    parser.add_argument("release", type=Path, help="发布目录")
    args = parser.parse_args()
    if args.source.resolve() == args.release.resolve():
        parser.error("须指定两个不同的目录")
    try:
        source = manifest(args.source)
        release = manifest(args.release)
    except OSError as error:
        print(f"无法读取发布文件：{error}", file=sys.stderr)
        return 1

    required = set(ROOT_FILES) | set(REQUIRED_MODEL_FILES)
    missing_source = required - source.keys()
    omitted = (source.keys() - release.keys()) & OPTIONAL_FILES
    missing_release = (source.keys() | required) - release.keys() - omitted
    extra_release = release.keys() - source.keys() - missing_source
    shared = source.keys() & release.keys()
    different = {name for name in shared if source[name] != release[name]}
    if missing_source or missing_release or extra_release or different:
        report_files("工作版本缺少", missing_source)
        report_files("发布目录缺少", missing_release)
        report_files("发布目录多出", extra_release)
        for name in sorted(different):
            print(f"SHA-256 不一致 {name}（工作版本 {source[name]}，发布目录 {release[name]}）", file=sys.stderr)
        return 1
    for name in sorted(omitted):
        print(f"发布目录省略可选文件 {name}")
    print(f"{len(shared)} 个发布文件的 SHA-256 一致")
    return 0


if __name__ == "__main__":
    sys.exit(main())

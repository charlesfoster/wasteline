#!/usr/bin/env python3
"""Keep the pipeline version, CHANGELOG.md and the GitHub tags/releases in step.

Model: the version on `dev` always equals the version on `main` and always matches a git tag
`v<version>` (once released). Every merge into `main` is a release: `.github/workflows/release.yml`
creates the tag and the GitHub release, `sync-dev.yml` merges `main` back into `dev`.

The version lives in exactly three places, all touched only by `--release`:

    nextflow.config         manifest { version = 'X.Y.Z' }     (not the unrelated `params.version`)
    .nf-core.yml            template: version: X.Y.Z
    ro-crate-metadata.json  the workflow entity's "version": ["X.Y.Z"]

Usage (exactly one mode):
    python bin/pipeline_version.py --get
        print the current version.
    python bin/pipeline_version.py --check-consistent
        the three files agree and the version is plain X.Y.Z (exit 1 otherwise).
    python bin/pipeline_version.py --release {patch|minor|major|X.Y.Z} [--date YYYY-MM-DD]
        bump the three files and turn the content of `## Unreleased` in CHANGELOG.md into a new
        `## vX.Y.Z - <date>` section (default date: today, UTC). Refuses an empty Unreleased
        section, a version that is not greater than the current one, or an existing `## vX.Y.Z`
        heading. Prints the new version on stdout.
    python bin/pipeline_version.py --notes X.Y.Z
        print the body of the CHANGELOG section `## vX.Y.Z` (for the GitHub release notes).
    python bin/pipeline_version.py --check-release
        the CI guard for PRs into `main`: consistent files, no git tag `v<version>` yet, the version
        greater than every existing `v*` semver tag, and a CHANGELOG section for it. Needs the
        tags (checkout with `fetch-depth: 0`).

`--root DIR` points at another checkout (the unit tests use a temporary copy). Stdlib only.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
from datetime import date, datetime, timezone
from pathlib import Path

SEMVER = re.compile(r"^(\d+)\.(\d+)\.(\d+)$")
TAG = re.compile(r"^v(\d+)\.(\d+)\.(\d+)$")
MANIFEST_BLOCK = re.compile(r"^manifest\s*\{.*?^\}", re.DOTALL | re.MULTILINE)
MANIFEST_VERSION = re.compile(r"^(\s*version\s*=\s*')([^']*)(')", re.MULTILINE)
UNRELEASED = re.compile(r"^##\s+Unreleased\s*$", re.IGNORECASE)
SECTION = re.compile(r"^## ")

NEXTFLOW_CONFIG = "nextflow.config"
NF_CORE_YML = ".nf-core.yml"
RO_CRATE = "ro-crate-metadata.json"
CHANGELOG = "CHANGELOG.md"


class VersionError(Exception):
    pass


def parse_semver(text: str) -> tuple[int, int, int] | None:
    match = SEMVER.match(text)
    return tuple(int(g) for g in match.groups()) if match else None  # type: ignore[return-value]


def fmt(version: tuple[int, int, int]) -> str:
    return ".".join(str(n) for n in version)


# --- reading the three version locations --------------------------------------------------------


def read_nextflow_config(root: Path) -> str:
    text = (root / NEXTFLOW_CONFIG).read_text(encoding="utf-8")
    block = MANIFEST_BLOCK.search(text)
    if not block:
        raise VersionError(f"{NEXTFLOW_CONFIG}: no manifest {{ ... }} block")
    found = MANIFEST_VERSION.search(block.group(0))
    if not found:
        raise VersionError(f"{NEXTFLOW_CONFIG}: no `version = '...'` in the manifest block")
    return found.group(2)


def _nf_core_template_span(lines: list[str]) -> tuple[int, str]:
    """Index and value of the `version:` line inside the top-level `template:` mapping."""
    in_template = False
    for i, line in enumerate(lines):
        if re.match(r"^template:\s*$", line):
            in_template = True
        elif in_template and line.strip() and not line[0].isspace():
            break
        elif in_template:
            found = re.match(r"^\s+version:\s*['\"]?([^'\"\s#]+)", line)
            if found:
                return i, found.group(1)
    raise VersionError(f"{NF_CORE_YML}: no `version:` under `template:`")


def read_nf_core_yml(root: Path) -> str:
    lines = (root / NF_CORE_YML).read_text(encoding="utf-8").splitlines()
    return _nf_core_template_span(lines)[1]


def _ro_crate_pattern(old: str) -> re.Pattern[str]:
    return re.compile(r'("version":\s*\[\s*")' + re.escape(old) + r'("\s*\])')


def read_ro_crate(root: Path) -> str:
    data = json.loads((root / RO_CRATE).read_text(encoding="utf-8"))
    for entity in data.get("@graph", []):
        if entity.get("@id") == "main.nf" or "ComputationalWorkflow" in _as_list(
            entity.get("@type")
        ):
            versions = _as_list(entity.get("version"))
            if len(versions) == 1:
                return str(versions[0])
    raise VersionError(f"{RO_CRATE}: no workflow entity with a single `version`")


def _as_list(value) -> list:
    if value is None:
        return []
    return value if isinstance(value, list) else [value]


def read_all(root: Path) -> dict[str, str]:
    return {
        NEXTFLOW_CONFIG: read_nextflow_config(root),
        NF_CORE_YML: read_nf_core_yml(root),
        RO_CRATE: read_ro_crate(root),
    }


def consistency_problems(root: Path) -> list[str]:
    versions = read_all(root)
    problems = []
    if len(set(versions.values())) > 1:
        listing = ", ".join(f"{name}={value}" for name, value in versions.items())
        problems.append(f"the version differs between files: {listing}")
    for name, value in versions.items():
        if not SEMVER.match(value):
            problems.append(f"{name}: version {value!r} is not plain X.Y.Z")
    return problems


def current_version(root: Path) -> str:
    problems = consistency_problems(root)
    if problems:
        raise VersionError("; ".join(problems))
    return read_nextflow_config(root)


# --- CHANGELOG ----------------------------------------------------------------------------------


def _section_bounds(lines: list[str], start: int) -> int:
    """Index of the next `## ` heading after `start` (or the end)."""
    for i in range(start + 1, len(lines)):
        if SECTION.match(lines[i]):
            return i
    return len(lines)


def _has_content(body: list[str]) -> bool:
    return any(line.strip() and not line.lstrip().startswith("#") for line in body)


def _trim(body: list[str]) -> list[str]:
    start, end = 0, len(body)
    while start < end and not body[start].strip():
        start += 1
    while end > start and not body[end - 1].strip():
        end -= 1
    return body[start:end]


def has_changelog_section(text: str, version: str) -> bool:
    pattern = re.compile(rf"^##\s+v{re.escape(version)}(\s|$)", re.MULTILINE)
    return bool(pattern.search(text))


def release_changelog(text: str, version: str, when: date) -> str:
    lines = text.splitlines()
    starts = [i for i, line in enumerate(lines) if UNRELEASED.match(line)]
    if not starts:
        raise VersionError(f"{CHANGELOG}: no `## Unreleased` section")
    start = starts[0]
    end = _section_bounds(lines, start)
    body = _trim(lines[start + 1 : end])
    if not _has_content(body):
        raise VersionError(
            f"{CHANGELOG}: the `## Unreleased` section is empty; there is nothing to release"
        )
    if has_changelog_section(text, version):
        raise VersionError(f"{CHANGELOG} already has a `## v{version}` section")
    new = [*lines[: start + 1], "", f"## v{version} - {when.isoformat()}", "", *body]
    if end < len(lines):
        new += ["", *lines[end:]]
    return "\n".join(new) + "\n"


def changelog_notes(text: str, version: str) -> str:
    lines = text.splitlines()
    heading = re.compile(rf"^##\s+v{re.escape(version)}(\s|$)")
    for i, line in enumerate(lines):
        if heading.match(line):
            body = _trim(lines[i + 1 : _section_bounds(lines, i)])
            if not body:
                raise VersionError(f"{CHANGELOG}: the `## v{version}` section is empty")
            return "\n".join(body) + "\n"
    raise VersionError(f"{CHANGELOG} has no `## v{version}` section")


# --- --release ----------------------------------------------------------------------------------


def next_version(current: str, spec: str) -> str:
    cur = parse_semver(current)
    assert cur is not None
    if spec == "patch":
        new = (cur[0], cur[1], cur[2] + 1)
    elif spec == "minor":
        new = (cur[0], cur[1] + 1, 0)
    elif spec == "major":
        new = (cur[0] + 1, 0, 0)
    else:
        explicit = parse_semver(spec)
        if explicit is None:
            raise VersionError(f"{spec!r} is not patch, minor, major or a plain X.Y.Z version")
        new = explicit
    if new <= cur:
        raise VersionError(f"the new version {fmt(new)} is not greater than the current {current}")
    return fmt(new)


def rewrite_versions(root: Path, old: str, new: str) -> dict[Path, str]:
    """The new content of the three files (nothing is written here)."""
    out: dict[Path, str] = {}

    path = root / NEXTFLOW_CONFIG
    text = path.read_text(encoding="utf-8")
    block = MANIFEST_BLOCK.search(text)
    assert block is not None  # read_nextflow_config already succeeded
    new_block = MANIFEST_VERSION.sub(
        lambda m: f"{m.group(1)}{new}{m.group(3)}", block.group(0), count=1
    )
    out[path] = text[: block.start()] + new_block + text[block.end() :]

    path = root / NF_CORE_YML
    text = path.read_text(encoding="utf-8")
    lines = text.splitlines(keepends=True)
    index, _ = _nf_core_template_span([line.rstrip("\n") for line in lines])
    lines[index] = re.sub(re.escape(old), new, lines[index], count=1)
    out[path] = "".join(lines)

    path = root / RO_CRATE
    text = path.read_text(encoding="utf-8")
    pattern = _ro_crate_pattern(old)
    if len(pattern.findall(text)) != 1:
        raise VersionError(f'{RO_CRATE}: expected exactly one `"version": ["{old}"]` entry')
    out[path] = pattern.sub(lambda m: f"{m.group(1)}{new}{m.group(2)}", text)
    return out


def release(root: Path, spec: str, when: date) -> str:
    old = current_version(root)
    new = next_version(old, spec)
    changelog_path = root / CHANGELOG
    changelog = release_changelog(changelog_path.read_text(encoding="utf-8"), new, when)
    files = rewrite_versions(root, old, new)
    files[changelog_path] = changelog
    for path, text in files.items():
        path.write_text(text, encoding="utf-8")
    return new


# --- --check-release ----------------------------------------------------------------------------


def list_tags(root: Path) -> list[str]:
    result = subprocess.run(
        ["git", "-C", str(root), "tag", "-l", "v*"], capture_output=True, text=True, check=False
    )
    if result.returncode != 0:
        raise VersionError(f"`git tag -l 'v*'` failed: {result.stderr.strip()}")
    return result.stdout.split()


def release_problems(root: Path) -> list[str]:
    problems = consistency_problems(root)
    if problems:
        return problems
    version = read_nextflow_config(root)
    tags = list_tags(root)
    semver_tags = {tuple(int(g) for g in m.groups()): t for t in tags if (m := TAG.match(t))}
    if f"v{version}" in tags:
        problems.append(
            f"git tag v{version} already exists: a merge into main is a release and needs a new "
            "version. On dev run `python bin/pipeline_version.py --release patch` "
            "(or minor, major, X.Y.Z), commit it and push"
        )
    elif semver_tags:
        highest = max(semver_tags)
        if parse_semver(version) <= highest:  # type: ignore[operator]
            problems.append(
                f"version {version} is not greater than the highest released tag "
                f"{semver_tags[highest]}: run `python bin/pipeline_version.py --release "
                "<patch|minor|major|X.Y.Z>` on dev"
            )
    changelog = (root / CHANGELOG).read_text(encoding="utf-8")
    if not has_changelog_section(changelog, version):
        problems.append(
            f"{CHANGELOG} has no `## v{version}` section: `python bin/pipeline_version.py "
            "--release ...` creates it from the `## Unreleased` section"
        )
    return problems


# --- command line -------------------------------------------------------------------------------


def report_error(message: str) -> None:
    prefix = "::error::" if os.environ.get("GITHUB_ACTIONS") else "error: "
    print(f"{prefix}{message}", file=sys.stderr)


def iso_date(text: str) -> date:
    try:
        return date.fromisoformat(text)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(f"{text!r} is not a YYYY-MM-DD date") from exc


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Pipeline version, CHANGELOG and release-tag helper (see the module docstring)."
    )
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--get", action="store_true", help="print the current version")
    mode.add_argument(
        "--check-consistent",
        action="store_true",
        help="the version files agree and the version is plain X.Y.Z",
    )
    mode.add_argument(
        "--release",
        metavar="{patch,minor,major,X.Y.Z}",
        help="bump the version files and cut the CHANGELOG Unreleased section",
    )
    mode.add_argument(
        "--notes", metavar="X.Y.Z", help="print the body of the CHANGELOG section for a version"
    )
    mode.add_argument(
        "--check-release",
        action="store_true",
        help="CI guard for PRs into main: new version, no tag yet, CHANGELOG section present",
    )
    parser.add_argument(
        "--date",
        type=iso_date,
        help="--release: date of the new CHANGELOG section (default: today, UTC)",
    )
    parser.add_argument(
        "--root",
        type=Path,
        default=Path(__file__).resolve().parents[1],
        help="repository root (default: the checkout this script lives in)",
    )
    return parser


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.date and not args.release:
        parser.error("--date only applies to --release")
    root = args.root.resolve()
    try:
        if args.get:
            print(read_nextflow_config(root))
        elif args.check_consistent:
            problems = consistency_problems(root)
            if problems:
                for problem in problems:
                    report_error(problem)
                return 1
            print(f"version {read_nextflow_config(root)} is consistent across the version files")
        elif args.release:
            # timezone.utc, not datetime.UTC: the release step is run by hand, also with macOS's system Python 3.9
            print(release(root, args.release, args.date or datetime.now(timezone.utc).date()))  # noqa: UP017
        elif args.notes:
            sys.stdout.write(
                changelog_notes(
                    (root / CHANGELOG).read_text(encoding="utf-8"), args.notes.removeprefix("v")
                )
            )
        else:
            problems = release_problems(root)
            if problems:
                for problem in problems:
                    report_error(problem)
                return 1
            print(f"version {read_nextflow_config(root)} is a valid new release")
    except (VersionError, OSError) as exc:
        report_error(str(exc))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

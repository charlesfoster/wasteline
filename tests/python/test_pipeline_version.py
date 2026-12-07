from pathlib import Path

import pipeline_version as pv
import pytest

REPO = Path(__file__).resolve().parents[2]

CONFIG = """\
params {
    version = false
}

manifest {
    name    = 'charlesfoster/wasteline'
    version = '0.2.0'
}
"""

NF_CORE = """\
repository_type: pipeline
template:
  name: wasteline
  version: 0.2.0
  force: true
"""

RO_CRATE = """\
{
    "@graph": [
        {
            "@id": "main.nf",
            "@type": ["File", "SoftwareSourceCode", "ComputationalWorkflow"],
            "version": [
                "0.2.0"
            ]
        },
        {"@id": "lang", "@type": "ComputerLanguage", "version": "!>=25.10.4"}
    ]
}
"""

CHANGELOG = """\
# Changelog

## Unreleased

### `Added`

- A new thing.

## v0.2.0 - 2026-12-03

### `Added`

- Old thing.
"""


@pytest.fixture
def root(tmp_path):
    (tmp_path / "nextflow.config").write_text(CONFIG)
    (tmp_path / ".nf-core.yml").write_text(NF_CORE)
    (tmp_path / "ro-crate-metadata.json").write_text(RO_CRATE)
    (tmp_path / "CHANGELOG.md").write_text(CHANGELOG)
    return tmp_path


def test_release_patch_updates_all_files_and_changelog(root, capsys):
    assert pv.main(["--root", str(root), "--release", "patch", "--date", "2026-12-08"]) == 0
    assert capsys.readouterr().out.strip() == "0.2.1"
    assert "version = '0.2.1'" in (root / "nextflow.config").read_text()
    assert "version = false" in (root / "nextflow.config").read_text()  # params untouched
    assert "  version: 0.2.1\n" in (root / ".nf-core.yml").read_text()
    ro = (root / "ro-crate-metadata.json").read_text()
    assert '"0.2.1"' in ro and '"!>=25.10.4"' in ro
    assert pv.main(["--root", str(root), "--check-consistent"]) == 0
    changelog = (root / "CHANGELOG.md").read_text()
    assert changelog.startswith(
        "# Changelog\n\n## Unreleased\n\n## v0.2.1 - 2026-12-08\n\n### `Added`\n\n- A new thing.\n\n"
        "## v0.2.0 - 2026-12-03\n"
    )
    # nothing is left to release, and the new section exists
    assert pv.main(["--root", str(root), "--release", "patch"]) == 1


def test_release_refusals(root):
    (root / "CHANGELOG.md").write_text(CHANGELOG.replace("- A new thing.", ""))
    assert pv.main(["--root", str(root), "--release", "patch"]) == 1  # empty Unreleased
    (root / "CHANGELOG.md").write_text(CHANGELOG)
    assert pv.main(["--root", str(root), "--release", "0.1.5"]) == 1  # not greater
    assert pv.main(["--root", str(root), "--release", "0.2.0"]) == 1
    assert (root / "nextflow.config").read_text() == CONFIG  # refusals write nothing


def test_notes_extracts_a_section(root, capsys):
    assert pv.main(["--root", str(root), "--notes", "0.2.0"]) == 0
    assert capsys.readouterr().out == "### `Added`\n\n- Old thing.\n"
    assert pv.main(["--root", str(root), "--notes", "9.9.9"]) == 1


def test_check_consistent_detects_a_mismatch(root):
    (root / ".nf-core.yml").write_text(NF_CORE.replace("0.2.0", "0.3.0"))
    assert pv.main(["--root", str(root), "--check-consistent"]) == 1


def test_check_release(root, monkeypatch):
    tags = ["v0.1.0", "v0.2.0", "v0.3.0-rc1", "not-semver"]
    monkeypatch.setattr(pv, "list_tags", lambda _root: tags)
    assert pv.main(["--root", str(root), "--check-release"]) == 1  # 0.2.0 is already tagged
    assert pv.main(["--root", str(root), "--release", "minor", "--date", "2026-12-08"]) == 0
    assert pv.main(["--root", str(root), "--check-release"]) == 0
    tags.append("v0.4.0")  # a higher tag exists: 0.3.0 is not a new release
    assert pv.main(["--root", str(root), "--check-release"]) == 1
    tags.clear()
    text = (root / "CHANGELOG.md").read_text().replace("## v0.3.0 - 2026-12-08", "## v0.2.0 - x")
    (root / "CHANGELOG.md").write_text(text)  # no section for 0.3.0
    assert pv.main(["--root", str(root), "--check-release"]) == 1


def test_real_repo_version_files_are_consistent():
    assert pv.main(["--root", str(REPO), "--check-consistent"]) == 0

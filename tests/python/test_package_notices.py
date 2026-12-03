"""The distribution must carry third-party notices for compiled-in headers."""

from pathlib import Path

import os
from importlib import metadata

import pytest

ROOT = Path(__file__).resolve().parents[2]


@pytest.mark.skipif(os.environ.get("OEIO_CHECK_INSTALLED") != "1",
                    reason="set OEIO_CHECK_INSTALLED=1 to check an installed wheel")
def test_installed_distribution_carries_notices():
    names = {str(f) for f in metadata.distribution("oeio").files or []}
    for suffix in ("licenses/THIRD_PARTY_NOTICES.txt",
                   "licenses/LICENSES/gemmi-MPL-2.0.txt",
                   "licenses/LICENSES/PEGTL-MIT.txt"):
        assert any(n.endswith(suffix) for n in names), suffix


def test_notice_and_licenses_exist_and_are_packaged():
    notices = (ROOT / "THIRD_PARTY_NOTICES.txt").read_text()
    assert "gemmi" in notices and "v0.7.5" in notices and "MPL-2.0" in notices
    assert "https://github.com/project-gemmi/gemmi" in notices
    assert (ROOT / "LICENSES" / "gemmi-MPL-2.0.txt").exists()
    assert (ROOT / "LICENSES" / "PEGTL-MIT.txt").exists()
    import tomllib
    cfg = tomllib.loads((ROOT / "pyproject.toml").read_text())
    files = cfg["project"]["license-files"]
    assert "THIRD_PARTY_NOTICES.txt" in files
    assert any(f.startswith("LICENSES/") for f in files)

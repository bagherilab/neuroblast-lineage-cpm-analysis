"""download_data.py checks archives before unpacking them."""

import hashlib
import io
import json
import tarfile

import pytest

import download_data


def make_archive(path, files):
    with tarfile.open(path, "w:gz") as archive:
        for name, text in files.items():
            info = tarfile.TarInfo(name)
            info.size = len(text)
            archive.addfile(info, io.BytesIO(text.encode()))
    return {"file": path.name, "size": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(), "url": path.as_uri()}


@pytest.fixture
def setup(tmp_path, monkeypatch):
    source, data = tmp_path / "source", tmp_path / "data"
    source.mkdir()
    entry = make_archive(source / "simulations.tar.gz", {"simulations/a/b.json": "[]"})
    manifest = tmp_path / "manifest.json"

    def write(**changes):
        manifest.write_text(json.dumps({"simulations": entry | changes}))

    write()
    monkeypatch.setattr(download_data, "MANIFEST", manifest)
    monkeypatch.setattr(download_data.paths, "DATA", data)
    return source, data, write


def test_downloads_and_unpacks(setup):
    _, data, _ = setup
    download_data.main(["simulations"])
    assert (data / "simulations/a/b.json").read_text() == "[]"
    assert [path.name for path in data.iterdir()] == ["simulations"]  # the archive itself is removed


def test_can_use_archives_already_on_this_computer(setup):
    source, data, write = setup
    write(url=None)
    download_data.main(["simulations", "--from", str(source)])
    assert (data / "simulations/a/b.json").is_file()
    assert (source / "simulations.tar.gz").is_file()


@pytest.mark.parametrize("damage", ["shorter", "changed"])
def test_damaged_archive_is_not_unpacked(setup, damage):
    source, data, _ = setup
    path = source / "simulations.tar.gz"
    content = path.read_bytes()
    path.write_bytes(content[:-20] if damage == "shorter" else content[:-1] + b"x")
    with pytest.raises(SystemExit, match="damaged or incomplete"):
        download_data.main(["simulations"])
    assert not data.exists() or not list(data.iterdir())


def test_files_outside_the_data_folder_are_refused(setup, tmp_path):
    source, data, write = setup
    entry = make_archive(source / "bad.tar.gz", {"../escaped.txt": "x"})
    write(**entry)
    with pytest.raises(SystemExit, match="outside"):
        download_data.main(["simulations"])
    assert not (tmp_path / "escaped.txt").exists()


def test_data_not_posted_yet(setup):
    _, _, write = setup
    write(url=None)
    with pytest.raises(SystemExit, match="not been posted"):
        download_data.main(["simulations"])


def test_missing_local_archive(setup, tmp_path):
    with pytest.raises(SystemExit, match="simulations.tar.gz"):
        download_data.main(["simulations", "--from", str(tmp_path / "nowhere")])

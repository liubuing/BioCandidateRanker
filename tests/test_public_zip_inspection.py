"""Keep public archive inspection bounded and prevent mixing server versions."""
import io
import re
import sys
import zipfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import inspect_public_kinetics_zip as module

URL = "https://zenodo.org/api/records/1/files/example.zip/content"


class Response:
    def __init__(self, status, headers, data=b""):
        self.status, self.headers, self.data, self.read_calls = status, headers, data, 0

    def __enter__(self):
        return self

    def __exit__(self, *args):
        return False

    def read(self, size):
        self.read_calls += 1
        return self.data[:size]


def test_server_ignoring_range_is_rejected_before_reading_body(monkeypatch):
    response = Response(200, {"Content-Length": "2300000000"})
    monkeypatch.setattr(module.urllib.request, "urlopen", lambda *a, **k: response)
    reader = module.RangeReader(URL, 2_300_000_000)
    reader.seek(-22, io.SEEK_END)
    with pytest.raises(ValueError, match="honor"):
        reader.read()
    assert response.read_calls == 0


def test_directory_is_readable_without_fetching_entire_file(monkeypatch):
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("measurements/table.csv", "substrate,kcat\nexample,2\n")
    data = buffer.getvalue()

    def fetch(request, **kwargs):
        start, end = map(int, re.fullmatch(r"bytes=(\d+)-(\d+)", request.get_header("Range")).groups())
        return Response(206, {"Content-Range": f"bytes {start}-{end}/{len(data)}", "ETag": '"stable"'}, data[start:end + 1])

    monkeypatch.setattr(module.urllib.request, "urlopen", fetch)
    reader = module.RangeReader(URL, len(data))
    with zipfile.ZipFile(reader) as archive:
        assert archive.namelist() == ["measurements/table.csv"]
    assert reader.ranges
    assert reader.etag == '"stable"'


def test_changed_etag_stops_before_accepting_new_bytes(monkeypatch):
    response = Response(206, {"Content-Range": "bytes 0-1/4", "ETag": '"new"'}, b"ab")
    monkeypatch.setattr(module.urllib.request, "urlopen", lambda *a, **k: response)
    reader = module.RangeReader(URL, 4)
    reader.etag = '"old"'
    with pytest.raises(ValueError, match="ETag changed"):
        reader.read(2)
    assert response.read_calls == 0

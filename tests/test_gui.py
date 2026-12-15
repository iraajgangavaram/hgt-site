"""Tests for the local browser interface, including a complete synthetic run."""

import http.client
import json
import os
import subprocess
import sys
import threading
import time
import zipfile
from http.server import ThreadingHTTPServer
from io import BytesIO

import pytest

from hgt_site.cli import main
from hgt_site import __version__
from hgt_site.gui import _GUIState, _JobCancelled, _build_command, _cli_command, _handler, _run_logged, _safe_output_name, launch
from hgt_site.simulate import SimConfig, simulate


@pytest.fixture
def local_server(tmp_path):
    token = "test-token-with-enough-randomness"
    state = _GUIState(tmp_path, token, 0)
    server = ThreadingHTTPServer(("127.0.0.1", 0), _handler(state))
    server.daemon_threads = True
    state.port = server.server_address[1]
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        yield state
    finally:
        server.shutdown()
        server.server_close()
        thread.join(timeout=2)


def _request(state, method, path, body=None, headers=None):
    connection = http.client.HTTPConnection("127.0.0.1", state.port, timeout=10)
    request_headers = {"Origin": f"http://127.0.0.1:{state.port}"}
    if method in {"POST", "PUT"}:
        request_headers["X-HGT-Token"] = state.token
    request_headers.update(headers or {})
    connection.request(method, f"/{state.token}/api/{path}", body=body, headers=request_headers)
    response = connection.getresponse()
    content = response.read()
    status = response.status
    content_type = response.getheader("Content-Type", "")
    connection.close()
    return status, content, content_type


def _upload(state, job_id, slot, filename, content):
    return _request(
        state,
        "PUT",
        f"jobs/{job_id}/upload/{slot}",
        body=content,
        headers={"Content-Type": "application/octet-stream", "X-File-Name": filename},
    )


def test_interface_is_local_and_uses_no_external_assets(local_server):
    connection = http.client.HTTPConnection("127.0.0.1", local_server.port, timeout=10)
    connection.request("GET", f"/{local_server.token}/",
                      headers={"Host": f"127.0.0.1:{local_server.port}"})
    response = connection.getresponse()
    page = response.read().decode()
    assert response.status == 200
    assert "Local processing" in page
    assert "__TOKEN__" not in page
    assert 'src="https://' not in page
    assert "Try synthetic demo" in page
    assert "No input files or Kraken2 database needed" in page
    assert "Cancel analysis" in page
    assert "preflight" in page
    assert "Bacterial recipient" in page
    assert "Recipient bacterial NCBI taxid" in page
    assert "top_taxid" in page
    assert "max-anchor-divergence" in page
    assert "Open optional feedback form" in page
    assert "Nothing is sent automatically" in page
    connection.close()


def test_gui_rejects_cross_origin_mutations(local_server):
    connection = http.client.HTTPConnection("127.0.0.1", local_server.port, timeout=10)
    connection.request(
        "POST", f"/{local_server.token}/api/jobs", body="{}",
        headers={"Host": f"127.0.0.1:{local_server.port}", "Origin": "http://example.org",
                 "Content-Type": "application/json", "X-HGT-Token": local_server.token},
    )
    response = connection.getresponse()
    assert response.status == 403
    assert "could not be verified" in response.read().decode()
    connection.close()
    assert not local_server.jobs


def test_gui_rejects_unsafe_output_names():
    for invalid in ("../sites", "two words", ".", "", "bad/name"):
        with pytest.raises(ValueError):
            _safe_output_name(invalid)
    assert _safe_output_name("sample-1.test") == "sample-1.test"


def test_call_command_requires_one_classification_source(tmp_path):
    bam = tmp_path / "sample.sam"
    bam.touch()
    job = {"directory": tmp_path, "uploads": {"bam": [{"path": bam, "name": "sample.sam"}]}}
    with pytest.raises(ValueError, match="classification files, or one donor FASTA"):
        _build_command(job, {"mode": "call", "host_taxid": "9606", "threads": "1"})


def test_local_gui_runs_synthetic_analysis_and_serves_results(tmp_path, local_server):
    prefix = tmp_path / "input-example"
    simulate(prefix, SimConfig(n_chroms=1, chrom_length=30_000, n_insertions=2,
                               coverage=12, contaminant_pairs=80, chimera_pairs=20, seed=7))
    job_status, job_body, _ = _request(local_server, "POST", "jobs", body=b"{}",
                                      headers={"Content-Type": "application/json"})
    assert job_status == 201
    job_id = json.loads(job_body)["job_id"]

    bam = _upload(local_server, job_id, "bam", "sample.sam", (tmp_path / "input-example.sam").read_bytes())
    classes = _upload(local_server, job_id, "classifications", "sample.kraken2.txt",
                      (tmp_path / "input-example.kraken2.txt").read_bytes())
    assert bam[0] == classes[0] == 201

    options = {"mode": "call", "host_taxid": "9606", "threads": "1", "output_name": "ui-test",
               "classifier": "auto", "bed": True, "vcf": False, "multiqc": False}
    status, body, _ = _request(local_server, "POST", f"jobs/{job_id}/preflight", body=json.dumps(options),
                               headers={"Content-Type": "application/json"})
    assert status == 200, body.decode()
    assert json.loads(body)["ok"] is True
    status, body, _ = _request(local_server, "POST", f"jobs/{job_id}/run", body=json.dumps(options),
                               headers={"Content-Type": "application/json"})
    assert status == 202, body.decode()

    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status, body, _ = _request(local_server, "GET", f"jobs/{job_id}/status")
        state = json.loads(body)
        if state["status"] in {"complete", "failed"}:
            break
        time.sleep(0.1)
    assert state["status"] == "complete", state
    assert state["stage"] == "Building searchable report"
    assert state["version"] == __version__
    assert state["python"]
    assert state["os"]
    assert "candidate sites" in state["log"]

    status, report, content_type = _request(local_server, "GET", f"jobs/{job_id}/file/ui-test.html")
    assert status == 200 and content_type.startswith("text/html")
    assert b"candidate sites" in report

    status, bundle, content_type = _request(local_server, "GET", f"jobs/{job_id}/file/ui-test-results.zip")
    assert status == 200 and content_type == "application/zip"
    with zipfile.ZipFile(BytesIO(bundle)) as archive:
        assert {"ui-test.tsv", "ui-test.bed", "ui-test.html"} <= set(archive.namelist())


def test_gui_demo_generates_known_truth_and_downloadable_report(local_server):
    status, body, _ = _request(local_server, "POST", "demo")
    assert status == 202
    result = json.loads(body)
    job_id = result["job_id"]

    deadline = time.monotonic() + 30
    while time.monotonic() < deadline:
        status, body, _ = _request(local_server, "GET", f"jobs/{job_id}/status")
        state = json.loads(body)
        if state["status"] in {"complete", "failed"}:
            break
        time.sleep(0.1)
    assert state["status"] == "complete", state
    assert state["demo"] is True
    assert state["truth"] == "hgt-site-demo.truth.bed"

    status, truth, _ = _request(local_server, "GET", f"jobs/{job_id}/file/{state['truth']}")
    assert status == 200
    assert truth.strip()

    status, bundle, content_type = _request(local_server, "GET", f"jobs/{job_id}/file/{state['archive']}")
    assert status == 200 and content_type == "application/zip"
    with zipfile.ZipFile(BytesIO(bundle)) as archive:
        names = set(archive.namelist())
        assert {"hgt-site-demo.tsv", "hgt-site-demo.html", "hgt-site-demo.truth.bed", "hgt-site-demo-README.txt"} <= names
        assert b"synthetic" in archive.read("hgt-site-demo-README.txt")


def test_preflight_reports_malformed_alignment_before_starting(local_server):
    status, body, _ = _request(local_server, "POST", "jobs", body=b"{}",
                               headers={"Content-Type": "application/json"})
    job_id = json.loads(body)["job_id"]
    assert _upload(local_server, job_id, "bam", "broken.sam", b"not a SAM file\n")[0] == 201
    assert _upload(local_server, job_id, "classifications", "calls.tsv", b"read1\t562\n")[0] == 201
    options = {"mode": "call", "host_taxid": "9606", "threads": "1"}
    status, body, _ = _request(local_server, "POST", f"jobs/{job_id}/preflight", body=json.dumps(options),
                               headers={"Content-Type": "application/json"})
    result = json.loads(body)
    assert status == 200
    assert result["ok"] is False
    assert any("Could not read the alignment" in error for error in result["errors"])
    assert local_server.jobs[job_id]["status"] == "ready"

    invalid_options = {**options, "max_qvalue": "not-a-number"}
    status, body, _ = _request(local_server, "POST", f"jobs/{job_id}/preflight", body=json.dumps(invalid_options),
                               headers={"Content-Type": "application/json"})
    assert status == 200
    assert "numeric options have an invalid value" in json.loads(body)["errors"][0]


def test_cancel_endpoint_stops_running_worker(local_server):
    status, body, _ = _request(local_server, "POST", "jobs", body=b"{}",
                               headers={"Content-Type": "application/json"})
    job_id = json.loads(body)["job_id"]
    job = local_server.jobs[job_id]
    job["status"] = "running"

    def worker():
        try:
            with (job["directory"] / "cancel.log").open("w") as log:
                _run_logged(local_server, job, [sys.executable, "-c", "import time; time.sleep(30)"],
                            log, os.environ.copy(), "Long test process")
        except _JobCancelled:
            with local_server.lock:
                job.update(status="cancelled", stage="Cancelled")

    thread = threading.Thread(target=worker)
    thread.start()
    deadline = time.monotonic() + 5
    while time.monotonic() < deadline and not job.get("process"):
        time.sleep(0.02)
    assert job.get("process") is not None
    status, body, _ = _request(local_server, "POST", f"jobs/{job_id}/cancel")
    assert status == 202
    thread.join(timeout=5)
    assert not thread.is_alive()
    assert job["status"] == "cancelled"


def test_gui_rejects_invalid_port(capsys):
    assert main(["gui", "--port", "-1", "--no-browser"]) == 1
    assert "Port must be between" in capsys.readouterr().err


def test_bundled_gui_uses_adjacent_analysis_worker(tmp_path, monkeypatch):
    import hgt_site.gui as gui

    executable = tmp_path / "hgt-site-desktop"
    worker_name = "hgt-site.exe" if os.name == "nt" else "hgt-site"
    worker = tmp_path / worker_name
    worker.touch()
    monkeypatch.setattr(gui.sys, "frozen", True, raising=False)
    monkeypatch.setattr(gui.sys, "executable", str(executable))
    assert _cli_command() == [str(worker)]


def test_gui_server_stops_when_desktop_controller_closes():
    ready = threading.Event()
    stop = threading.Event()
    urls = []

    def on_ready(url):
        urls.append(url)
        ready.set()

    thread = threading.Thread(
        target=launch,
        kwargs={"no_browser": True, "on_ready": on_ready, "stop_event": stop},
        daemon=True,
    )
    thread.start()
    try:
        assert ready.wait(timeout=5)
        assert urls[0].startswith("http://127.0.0.1:")
    finally:
        stop.set()
        thread.join(timeout=5)
    assert not thread.is_alive()

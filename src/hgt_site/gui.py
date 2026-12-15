"""A small, local-only browser interface for running hgt-site."""

from __future__ import annotations

import http.server
import io
import json
import os
import platform
import re
import secrets
import signal
import shutil
import subprocess
import sys
import tempfile
import threading
import urllib.parse
import webbrowser
import zipfile
from contextlib import redirect_stderr
from pathlib import Path

import pysam

from . import __version__
from .classifiers import detect_format
from .cli import _validate_options, _validate_paths, build_parser


_SINGLE_FILE_SLOTS = {
    "bam", "donor", "reference", "annotation", "control", "exclude-regions", "nodes", "index",
}
_FILE_SLOTS = _SINGLE_FILE_SLOTS | {"classifications"}
_OPTIONAL_FLAGS = {
    "reference": "--reference",
    "annotation": "--annotation",
    "control": "--control",
    "exclude-regions": "--exclude-regions",
    "nodes": "--nodes",
    "index": "--index",
}


_PAGE = r"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>HGT-Site local analysis</title>
<style>
:root{font-family:system-ui,-apple-system,"Segoe UI",sans-serif;color:#17212b;background:#f3f6f8}
body{margin:0}main{max-width:880px;margin:0 auto;padding:2rem 1rem 4rem}header{margin-bottom:1.5rem}
h1{font-size:2rem;margin:0 0 .35rem}p{line-height:1.5}.muted{color:#536170}
section{background:white;border:1px solid #dce3e8;border-radius:.7rem;padding:1.2rem;margin:1rem 0}
h2{font-size:1.2rem;margin:0 0 .9rem}label{font-weight:600;display:block;margin:.8rem 0 .3rem}
input,select,button,textarea{font:inherit;border:1px solid #aab7c2;border-radius:.4rem;padding:.55rem .65rem;background:white;max-width:100%;box-sizing:border-box}
input[type=file]{width:100%}input[type=text],input[type=number],select{width:min(100%,34rem)}
textarea{width:min(100%,34rem);display:block}
.hint{font-size:.9rem;color:#596773;margin:.25rem 0 .6rem}.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:0 1rem}
.check{display:flex;align-items:center;gap:.5rem;font-weight:400;margin:.5rem 0}.check input{width:auto}
.notice{border-left:4px solid #197b63;background:#eaf6f1;padding:.7rem .9rem;border-radius:.2rem}
button{background:#155e52;color:white;border:0;padding:.7rem 1.1rem;font-weight:650;cursor:pointer}
button:disabled{opacity:.55;cursor:wait}pre{white-space:pre-wrap;overflow-wrap:anywhere;background:#101b24;color:#e9f0f5;border-radius:.5rem;padding:1rem;max-height:22rem;overflow:auto}
.hidden{display:none!important}.links a{display:inline-block;margin:.4rem .7rem .3rem 0}.error{color:#a32f2f;font-weight:600;white-space:pre-line}
</style>
</head>
<body><main>
<header><h1>Run HGT-Site</h1><p class="muted">Choose your alignment and supporting files, set the basic options, then run the analysis from this browser.</p>
<p class="notice"><strong>Local processing:</strong> this interface is served only on this computer. Input files are stored in a temporary local folder while it runs and removed when you stop the app. No analysis files are sent to a website.</p></header>
<section><h2>Try it before choosing your own data</h2>
<p class="hint">Generate a small, labelled synthetic sample with known insertion sites. No input files or Kraken2 database needed.</p>
<button id="demo-button" type="button">Try synthetic demo</button>
<p id="progress" class="muted" aria-live="polite"></p><button id="cancel-button" class="hidden" type="button">Cancel analysis</button><p id="error" class="error" role="alert"></p>
<div id="results" class="hidden"><h2>Analysis log</h2><pre id="log"></pre><div class="links" id="downloads"></div>
<section id="feedback-panel" class="hidden" aria-labelledby="feedback-title"><h3 id="feedback-title">Optional: tell us how it went</h3>
<p class="hint">This opens GitHub's feedback form. Nothing is sent automatically, and no input files or logs are attached.</p>
<label for="feedback-details">Version and environment to include if useful</label><textarea id="feedback-details" rows="3" readonly></textarea>
<button id="copy-feedback-details" type="button">Copy details</button> <a href="https://github.com/iraajgangavaram/hgt-site/issues/new?template=first_run_feedback.yml" target="_blank" rel="noopener noreferrer">Open optional feedback form</a>
<p id="feedback-copy-status" class="hint" aria-live="polite"></p></section></div>
</section>
<form id="analysis-form">
<section><h2>1. Inputs</h2>
<label for="mode">How will you provide foreign-read information?</label>
<select id="mode"><option value="call">I have per-read classifications or a donor FASTA</option><option value="run">Classify unmapped reads with a local Kraken2 database</option></select>
<label for="recipient-type">Recipient genome</label><select id="recipient-type"><option value="human" selected>Human recipient (taxid 9606)</option><option value="bacterial">Bacterial recipient</option><option value="other">Other recipient</option></select>
<p id="recipient-help" class="hint">Use the NCBI taxid of the organism whose genome is aligned. Foreign-read classifications help show which taxon supports each candidate site.</p>
<label id="bam-label" for="bam">Host alignment (BAM, CRAM or SAM) *</label><input id="bam" type="file" required accept=".bam,.cram,.sam">
<div id="call-inputs">
<label for="classifications">Per-read classifications</label><input id="classifications" type="file" multiple accept=".txt,.tsv,.out,.gz">
<p class="hint">Choose one or more Kraken2, KrakenUniq, Kaiju, Centrifuge, DIAMOND, BLAST or read-name/taxid files. Use these or a donor FASTA.</p>
<label for="donor">Or donor sequence (FASTA)</label><input id="donor" type="file" accept=".fa,.fasta,.fna,.gz">
</div>
<div id="run-inputs" class="hidden"><label for="kraken-db">Local Kraken2 database folder *</label>
<input id="kraken-db" type="text" placeholder="/path/to/kraken2-db"><p class="hint">Kraken2 must be installed and available on PATH.</p></div>
<div class="grid">
<div><label id="host-taxid-label" for="host-taxid">Host/recipient NCBI taxid *</label><input id="host-taxid" type="number" min="1" value="9606" required></div>
<div><label for="threads">Threads</label><input id="threads" type="number" min="1" value="1" required></div>
</div></section>
<details id="analysis-settings"><summary>Optional inputs and analysis settings</summary><section>
<div class="grid">
<div><label for="reference">Reference FASTA (needed for CRAM)</label><input id="reference" type="file" accept=".fa,.fasta,.fna,.gz"></div>
<div><label for="annotation">Gene annotation (GTF/GFF3)</label><input id="annotation" type="file" accept=".gtf,.gff,.gff3,.gz"></div>
<div><label for="control">Matched-control HGT-Site table</label><input id="control" type="file" accept=".tsv,.txt"></div>
<div><label for="exclude-regions">Regions to flag (BED)</label><input id="exclude-regions" type="file" accept=".bed,.gz"></div>
<div><label for="nodes">NCBI nodes.dmp</label><input id="nodes" type="file"></div>
<div><label for="index">Alignment index (if not beside the alignment)</label><input id="index" type="file" accept=".bai,.crai"></div>
</div>
<label for="classifier">Classifier format</label><select id="classifier"><option>auto</option><option>kraken2</option><option>kaiju</option><option>centrifuge</option><option>diamond</option><option>blast</option><option>tsv</option></select>
<div class="grid">
<div><label for="exclude-taxid">Taxids to exclude</label><input id="exclude-taxid" type="text" placeholder="e.g. 9606, 10090"><p class="hint">Comma-separated; with nodes.dmp, excludes each taxon's clade.</p></div>
<div><label for="donor-taxid">Taxid for donor reads</label><input id="donor-taxid" type="number" min="1" placeholder="Default: 32630"></div>
<div><label for="max-anchor-divergence">Maximum anchor divergence</label><input id="max-anchor-divergence" type="number" min="0" max="1" step="any" placeholder="Off by default"><p class="hint">For bacterial recipients with related species in the sample. Leave off unless the recipient reference is close to the actual host strain; <a id="bacterial-divergence-link" href="#max-anchor-divergence">read the guidance</a>.</p></div>
<div><label for="min-support">Minimum supporting pairs</label><input id="min-support" type="number" min="1" placeholder="Default: 3"></div>
<div><label for="max-qvalue">Maximum q-value</label><input id="max-qvalue" type="number" min="0" max="1" step="any" placeholder="Default: 0.05"></div>
<div><label for="window">Enrichment window (bp)</label><input id="window" type="number" min="1" placeholder="Default: 600"></div>
<div><label for="control-min-pairs">Minimum pairs in matched control</label><input id="control-min-pairs" type="number" min="1" placeholder="Default: 5"></div>
<div><label for="control-window">Matched-control distance (bp)</label><input id="control-window" type="number" min="0" placeholder="Default: 300"></div>
<div><label for="max-gene-distance">Maximum distance to report nearest gene (bp)</label><input id="max-gene-distance" type="number" min="0" placeholder="Default: 100000"></div>
</div>
<label class="check"><input id="local-background" type="checkbox"> Estimate chance background from local host coverage</label>
<label class="check"><input id="long-reads" type="checkbox"> Treat alignment as long reads (requires donor FASTA)</label>
<label class="check"><input id="no-split-reads" type="checkbox"> Skip split-read junction search</label>
</section></details>
<section><h2>2. Results</h2>
<label for="output-name">Output name</label><input id="output-name" type="text" value="hgt-site-results" maxlength="64">
<label class="check"><input id="make-bed" type="checkbox" checked> Include passed sites as BED</label>
<label class="check"><input id="make-vcf" type="checkbox"> Include all candidates as VCF</label>
<label class="check"><input id="make-multiqc" type="checkbox"> Include MultiQC summary</label>
<p class="hint">The results bundle also includes the candidate TSV and a searchable HTML report.</p>
<button id="run-button" type="submit">Run HGT-Site</button>
</section>
</form>
<p class="muted">Keep this browser tab open until the run finishes. Stop the interface with Ctrl+C in the terminal; its temporary work files will then be removed.</p>
</main>
<script>
const TOKEN="__TOKEN__", API=`/${TOKEN}/api`;
const form=document.getElementById("analysis-form"), mode=document.getElementById("mode");
let activeJobId=null;
const recipientType=document.getElementById("recipient-type"), hostTaxidInput=document.getElementById("host-taxid");
let previousRecipientType=recipientType.value;
recipientType.addEventListener("change",()=>{
  const bacterial=recipientType.value==="bacterial";
  if(recipientType.value==="human"&&previousRecipientType!=="human")hostTaxidInput.value="9606";
  else if(recipientType.value!=="human"&&previousRecipientType==="human"&&hostTaxidInput.value==="9606")hostTaxidInput.value="";
  document.getElementById("host-taxid-label").textContent=bacterial?"Recipient bacterial NCBI taxid *":(recipientType.value==="human"?"Host/recipient NCBI taxid *":"Recipient NCBI taxid *");
  document.getElementById("bam-label").textContent=bacterial?"Recipient genome alignment (BAM, CRAM or SAM) *":"Host alignment (BAM, CRAM or SAM) *";
  document.getElementById("recipient-help").textContent=bacterial
    ?"Enter the recipient species' NCBI taxid (for example, 562 for E. coli), not the donor taxid. With per-read classifications, top_taxid in the results identifies the main foreign taxon supporting a site. If related bacteria also map to the recipient reference, consider --max-anchor-divergence; it remains off unless you set it."
    :"Use the NCBI taxid of the organism whose genome is aligned. Foreign-read classifications help show which taxon supports each candidate site.";
  previousRecipientType=recipientType.value;
});
document.getElementById("bacterial-divergence-link").addEventListener("click",()=>{document.getElementById("analysis-settings").open=true;});
mode.addEventListener("change",()=>{
  document.getElementById("call-inputs").classList.toggle("hidden",mode.value!=="call");
  document.getElementById("run-inputs").classList.toggle("hidden",mode.value!=="run");
  if(mode.value==="run"){document.getElementById("classifications").value="";document.getElementById("donor").value="";}
});
function selected(slot){return [...document.getElementById(slot).files].map(file=>({slot,file}));}
function upload(job,slot,file){return new Promise((resolve,reject)=>{
  const request=new XMLHttpRequest();
  request.open("PUT",`${API}/jobs/${job}/upload/${encodeURIComponent(slot)}`);
  request.setRequestHeader("X-HGT-Token",TOKEN);request.setRequestHeader("X-File-Name",encodeURIComponent(file.name));request.setRequestHeader("Content-Type","application/octet-stream");
  request.upload.onprogress=event=>{if(event.lengthComputable)document.getElementById("progress").textContent=`Sending ${file.name}: ${Math.round(event.loaded/event.total*100)}% (to this computer)`;};
  request.onload=()=>request.status<300?resolve():reject(new Error(request.responseText||`Upload failed (${request.status})`));
  request.onerror=()=>reject(new Error(`Could not upload ${file.name}.`));request.send(file);
});}
async function createJob(){const response=await fetch(`${API}/jobs`,{method:"POST",headers:{"Content-Type":"application/json","X-HGT-Token":TOKEN},body:"{}"});
  if(!response.ok)throw new Error(await response.text());return (await response.json()).job_id;}
function options(){return {
 mode:mode.value,
 host_taxid:document.getElementById("host-taxid").value,threads:document.getElementById("threads").value,
 kraken_db:document.getElementById("kraken-db").value,classifier:document.getElementById("classifier").value,
 exclude_taxid:document.getElementById("exclude-taxid").value,
 donor_taxid:document.getElementById("donor-taxid").value,
 max_anchor_divergence:document.getElementById("max-anchor-divergence").value,
 min_support:document.getElementById("min-support").value,max_qvalue:document.getElementById("max-qvalue").value,
 window:document.getElementById("window").value,
 control_min_pairs:document.getElementById("control-min-pairs").value,control_window:document.getElementById("control-window").value,
 max_gene_distance:document.getElementById("max-gene-distance").value,
 output_name:document.getElementById("output-name").value,
 local_background:document.getElementById("local-background").checked,long_reads:document.getElementById("long-reads").checked,
 no_split_reads:document.getElementById("no-split-reads").checked,
 bed:document.getElementById("make-bed").checked,vcf:document.getElementById("make-vcf").checked,multiqc:document.getElementById("make-multiqc").checked
};}
async function poll(job){
 const response=await fetch(`${API}/jobs/${job}/status`,{headers:{"X-HGT-Token":TOKEN}});const state=await response.json();
 document.getElementById("results").classList.remove("hidden");document.getElementById("log").textContent=state.log||"";
 if(["running","queued","cancelling"].includes(state.status)){document.getElementById("progress").textContent=state.status==="cancelling"?"Stopping the analysis…":(state.stage||"Starting the analysis…");const cancel=document.getElementById("cancel-button");cancel.classList.remove("hidden");cancel.disabled=state.status==="cancelling";cancel.textContent=state.status==="cancelling"?"Stopping…":"Cancel analysis";setTimeout(()=>poll(job).catch(showError),1000);return;}
 activeJobId=null;document.getElementById("cancel-button").classList.add("hidden");document.getElementById("cancel-button").disabled=false;
 document.getElementById("feedback-panel").classList.remove("hidden");
 document.getElementById("feedback-details").value=`HGT-Site ${state.version}\nPython ${state.python}\nOS ${state.os}`;
 document.getElementById("run-button").disabled=false;document.getElementById("demo-button").disabled=false;
 if(state.status==="complete"){
  document.getElementById("progress").textContent=state.demo?"Synthetic demo complete. These results come from generated example data.":"Analysis complete.";
  const links=document.getElementById("downloads");links.replaceChildren();
  const downloads=[["Download all results (.zip)",state.archive],["View searchable report",state.report],["Download candidate table (.tsv)",state.table]];
  if(state.demo)downloads.push(["Download known insertion sites (.bed)",state.truth]);
  downloads.forEach(([label,file])=>{const a=document.createElement("a");a.textContent=label;a.href=`${API}/jobs/${job}/file/${encodeURIComponent(file)}`;if(file===state.report)a.target="_blank";links.append(a);});
 }else if(state.status==="cancelled"){document.getElementById("progress").textContent="Analysis cancelled.";}
 else{document.getElementById("progress").textContent="Analysis failed. See the log below.";document.getElementById("error").textContent=state.error||"HGT-Site returned an error.";}
}
function showError(error){document.getElementById("error").textContent=error.message||String(error);document.getElementById("run-button").disabled=false;document.getElementById("demo-button").disabled=false;document.getElementById("cancel-button").classList.add("hidden");activeJobId=null;}
document.getElementById("copy-feedback-details").addEventListener("click",async()=>{const details=document.getElementById("feedback-details"),status=document.getElementById("feedback-copy-status");try{await navigator.clipboard.writeText(details.value);status.textContent="Copied. Paste it into the form only if you want to share it.";}catch(_error){details.focus();details.select();status.textContent="Select and copy these details if you want to include them.";}});
document.getElementById("cancel-button").addEventListener("click",async()=>{if(!activeJobId)return;const button=document.getElementById("cancel-button");button.disabled=true;button.textContent="Stopping…";document.getElementById("progress").textContent="Requesting cancellation…";try{const response=await fetch(`${API}/jobs/${activeJobId}/cancel`,{method:"POST",headers:{"X-HGT-Token":TOKEN}});if(!response.ok)throw new Error(await response.text());}catch(error){showError(error);}});
document.getElementById("demo-button").addEventListener("click",async()=>{
 document.getElementById("demo-button").disabled=true;document.getElementById("run-button").disabled=true;
 document.getElementById("error").textContent="";document.getElementById("results").classList.add("hidden");document.getElementById("feedback-panel").classList.add("hidden");
 document.getElementById("progress").textContent="Generating the synthetic example…";
 try{
  const response=await fetch(`${API}/demo`,{method:"POST",headers:{"X-HGT-Token":TOKEN}});
  if(!response.ok)throw new Error(await response.text());const result=await response.json();activeJobId=result.job_id;await poll(result.job_id);
 }catch(error){showError(error);}
});
form.addEventListener("submit",async event=>{
 event.preventDefault();const button=document.getElementById("run-button");button.disabled=true;document.getElementById("error").textContent="";
 document.getElementById("results").classList.add("hidden");document.getElementById("feedback-panel").classList.add("hidden");
 document.getElementById("progress").scrollIntoView({behavior:"smooth",block:"center"});
 try{
  const job=await createJob(), files=[];
  for(const slot of ["bam","classifications","donor","reference","annotation","control","exclude-regions","nodes","index"]){
   for(const file of selected(slot))files.push({slot,file});
  }
  for(const item of files)await upload(job,item.slot,item.file);
  document.getElementById("progress").textContent="Checking files and options…";
  const checked=await fetch(`${API}/jobs/${job}/preflight`,{method:"POST",headers:{"Content-Type":"application/json","X-HGT-Token":TOKEN},body:JSON.stringify(options())});
  const preflight=await checked.json();if(!checked.ok)throw new Error(preflight.error||"Input checks failed.");
  if(preflight.errors?.length)throw new Error("Please fix these issues before running:\n• "+preflight.errors.join("\n• "));
  if(preflight.warnings?.length)document.getElementById("progress").textContent="Checks passed. Note: "+preflight.warnings.join(" ");
  else document.getElementById("progress").textContent="Checks passed. Starting HGT-Site…";
  const response=await fetch(`${API}/jobs/${job}/run`,{method:"POST",headers:{"Content-Type":"application/json","X-HGT-Token":TOKEN},body:JSON.stringify(options())});
  if(!response.ok)throw new Error((await response.json()).error||"Could not start HGT-Site.");activeJobId=job;await poll(job);
 }catch(error){showError(error);}
});
</script>
</body></html>
"""


class _GUIState:
    def __init__(self, root: Path, token: str, port: int):
        self.root = root
        self.token = token
        self.port = port
        self.jobs: dict[str, dict] = {}
        self.lock = threading.RLock()
        self.workers: list[threading.Thread] = []
        self.closing = False


class _JobCancelled(Exception):
    """Raised inside a worker after its analysis process was cancelled."""


def _preflight(job: dict, options: dict) -> dict:
    """Check inputs cheaply before starting the potentially long analysis."""
    errors: list[str] = []
    warnings: list[str] = []
    try:
        command, _ = _build_command(job, options)
        with redirect_stderr(io.StringIO()):
            args = build_parser().parse_args(command[3:])
        _validate_options(args)
        _validate_paths(args)
    except SystemExit:
        return {"ok": False, "errors": ["One or more numeric options have an invalid value. Check the analysis settings."],
                "warnings": []}
    except (OSError, TypeError, ValueError) as problem:
        return {"ok": False, "errors": [str(problem)], "warnings": []}

    alignment = job["uploads"]["bam"][0]["path"]
    mode = {".sam": "r", ".cram": "rc"}.get(alignment.suffix.lower(), "rb")
    reference = next((item["path"] for item in job["uploads"].get("reference", [])), None)
    index = next((item["path"] for item in job["uploads"].get("index", [])), None)
    try:
        with pysam.AlignmentFile(str(alignment), mode, reference_filename=str(reference) if reference else None,
                                 index_filename=str(index) if index else None) as handle:
            if next(handle.fetch(until_eof=True), None) is None:
                errors.append("The alignment contains no reads. Choose a non-empty BAM, CRAM or SAM file.")
            if mode != "r" and not handle.has_index() and not options.get("no_split_reads"):
                warnings.append("No alignment index was found; exact split-read junction refinement may be unavailable.")
    except (OSError, ValueError) as problem:
        errors.append(f"Could not read the alignment: {problem}")
    if alignment.suffix.lower() == ".cram" and not reference:
        errors.append("CRAM input requires its reference FASTA. Add it under Optional inputs.")

    for item in job["uploads"].get("classifications", []):
        try:
            detected = detect_format(item["path"])
            if detected == "tsv" and item["path"].stat().st_size == 0:
                errors.append(f"Classification file {item['name']} is empty.")
        except (OSError, EOFError, ValueError) as problem:
            errors.append(f"Could not inspect classification file {item['name']}: {problem}")
    if options.get("mode") == "run" and not shutil.which("kraken2"):
        errors.append("Kraken2 was not found on PATH. Install it or switch to uploaded classifications.")
    return {"ok": not errors, "errors": errors, "warnings": warnings}


def _safe_output_name(value: str) -> str:
    value = value.strip()
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9._-]{0,63}", value):
        raise ValueError("Output name must start with a letter or number and contain only letters, numbers, dots, _ or -.")
    if value in {".", ".."}:
        raise ValueError("Choose a valid output name.")
    return value


def _cli_command() -> list[str]:
    """Return the command prefix for the installed or bundled HGT-Site CLI."""
    if getattr(sys, "frozen", False):
        name = "hgt-site.exe" if os.name == "nt" else "hgt-site"
        bundled_cli = Path(sys.executable).with_name(name)
        if bundled_cli.is_file():
            return [str(bundled_cli)]
    return [sys.executable, "-m", "hgt_site"]


def _add_optional_file(args: list[str], uploads: dict[str, list[dict]], slot: str) -> None:
    files = uploads.get(slot, [])
    if files:
        args.extend((_OPTIONAL_FLAGS[slot], str(files[0]["path"])))


def _build_command(job: dict, options: dict) -> tuple[list[str], str]:
    mode = options.get("mode")
    if mode not in {"call", "run"}:
        raise ValueError("Choose either existing classifications or a Kraken2 database.")
    uploads = job["uploads"]
    bam = uploads.get("bam", [])
    if len(bam) != 1:
        raise ValueError("Choose one host alignment file.")
    try:
        host_taxid = int(options.get("host_taxid", ""))
        threads = int(options.get("threads", ""))
    except (TypeError, ValueError) as problem:
        raise ValueError("Host taxid and thread count must be whole numbers.") from problem
    if host_taxid < 1 or threads < 1:
        raise ValueError("Host taxid and thread count must be at least 1.")

    prefix = _safe_output_name(str(options.get("output_name", "hgt-site-results")))
    results = job["directory"] / "results"
    results.mkdir(exist_ok=True)
    table = results / f"{prefix}.tsv"
    args = [*_cli_command(), mode, "--bam", str(bam[0]["path"]),
            "--host-taxid", str(host_taxid), "--threads", str(threads), "--sample-name", prefix,
            "--output", str(table)]

    if mode == "run":
        db = str(options.get("kraken_db", "")).strip()
        if not db or not Path(db).expanduser().is_dir():
            raise ValueError("Choose an existing local Kraken2 database directory.")
        args.extend(("--kraken-db", str(Path(db).expanduser())))
        if uploads.get("classifications") or uploads.get("donor"):
            raise ValueError("The Kraken2 database mode cannot be combined with uploaded classifications or donor FASTA.")
    else:
        classifications = uploads.get("classifications", [])
        donor = uploads.get("donor", [])
        if bool(classifications) == bool(donor):
            raise ValueError("Choose one or more classification files, or one donor FASTA, but not both.")
        if len(donor) > 1:
            raise ValueError("Choose one donor FASTA.")
        if donor:
            args.extend(("--donor", str(donor[0]["path"])))
            donor_taxid = str(options.get("donor_taxid", "")).strip()
            if donor_taxid:
                args.extend(("--donor-taxid", donor_taxid))
        else:
            args.extend(("--classifications", *[str(item["path"]) for item in classifications]))
        classifier = str(options.get("classifier", "auto"))
        if classifier not in {"auto", "kraken2", "kaiju", "centrifuge", "diamond", "blast", "tsv"}:
            raise ValueError("Choose a supported classifier format.")
        if classifier != "auto":
            args.extend(("--classifier", classifier))

    for slot in _OPTIONAL_FLAGS:
        _add_optional_file(args, uploads, slot)
    for field, flag in (("min_support", "--min-support"), ("max_qvalue", "--max-qvalue"),
                        ("window", "--window"), ("control_min_pairs", "--control-min-pairs"),
                        ("control_window", "--control-window"), ("max_gene_distance", "--max-gene-distance"),
                        ("max_anchor_divergence", "--max-anchor-divergence")):
        value = str(options.get(field, "")).strip()
        if value:
            args.extend((flag, value))
    excluded = str(options.get("exclude_taxid", "")).strip()
    if excluded:
        taxids = [value.strip() for value in excluded.split(",")]
        if any(not value.isdigit() or int(value) < 1 for value in taxids):
            raise ValueError("Excluded taxids must be positive NCBI taxids separated by commas.")
        for taxid in taxids:
            args.extend(("--exclude-taxid", taxid))
    for flag, key in (("--local-background", "local_background"), ("--long-reads", "long_reads"),
                      ("--no-split-reads", "no_split_reads")):
        if options.get(key):
            args.append(flag)
    if options.get("long_reads") and not uploads.get("donor"):
        raise ValueError("Long-read analysis requires a donor FASTA.")
    if options.get("bed"):
        args.extend(("--bed", str(results / f"{prefix}.bed")))
    if options.get("vcf"):
        args.extend(("--vcf", str(results / f"{prefix}.vcf")))
    if options.get("multiqc"):
        args.extend(("--multiqc", str(results / f"{prefix}_mqc.json")))
    return args, prefix


def _tail(path: Path, limit: int = 12_000) -> str:
    try:
        with path.open("rb") as handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            handle.seek(max(0, size - limit))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def _terminate_process(process: subprocess.Popen, force: bool = False) -> None:
    """Stop the whole command process group, including any child tools."""
    if process.poll() is not None:
        return
    try:
        if os.name == "posix":
            os.killpg(process.pid, signal.SIGKILL if force else signal.SIGTERM)
        elif force:
            process.kill()
        else:
            process.terminate()
    except ProcessLookupError:
        pass


def _run_logged(state: _GUIState, job: dict, command: list[str], log, environment: dict,
                stage: str | None = None) -> int:
    with state.lock:
        if job.get("cancel_requested"):
            raise _JobCancelled()
        if state.closing:
            raise RuntimeError("The local interface is stopping.")
        if stage:
            job["stage"] = stage
    process = subprocess.Popen(
        command, stdout=log, stderr=subprocess.STDOUT, env=environment,
        start_new_session=(os.name == "posix"),
        creationflags=(getattr(subprocess, "CREATE_NO_WINDOW", 0)
                       if os.name == "nt" and getattr(sys, "frozen", False) else 0),
    )
    with state.lock:
        job["process"] = process
        stopping = state.closing or job.get("cancel_requested", False)
    if stopping:
        _terminate_process(process)
    return_code = process.wait()
    with state.lock:
        if job.get("process") is process:
            job["process"] = None
        stopping = state.closing
        cancelled = job.get("cancel_requested", False)
    if cancelled:
        raise _JobCancelled()
    if stopping:
        raise RuntimeError("The local interface was stopped before the analysis finished.")
    return return_code


def _run_job(state: _GUIState, job_id: str, command: list[str], prefix: str) -> None:
    with state.lock:
        job = state.jobs[job_id]
        if job.get("cancel_requested"):
            job.update(status="cancelled", stage="Cancelled", error="", files=[])
            return
        if state.closing:
            job.update(status="failed", error="The local interface is stopping.", files=[])
            return
        job["status"] = "running"
        job["stage"] = "Preparing analysis"
    log_path = job["directory"] / "run.log"
    try:
        environment = os.environ.copy()
        package_root = str(Path(__file__).resolve().parent.parent)
        environment["PYTHONPATH"] = os.pathsep.join(
            item for item in (package_root, environment.get("PYTHONPATH", "")) if item
        )
        with log_path.open("w", encoding="utf-8") as log:
            stage = ("Extracting and classifying unmapped reads with Kraken2" if command[3] == "run"
                     else "Calling candidate sites")
            return_code = _run_logged(state, job, command, log, environment, stage)
            if return_code:
                raise RuntimeError(f"HGT-Site exited with code {return_code}.")
            _finish_job(state, job, prefix, log, environment)
    except _JobCancelled:
        with state.lock:
            job.update(status="cancelled", stage="Cancelled", error="", files=[])
    except Exception as problem:
        with state.lock:
            job.update(status="failed", error=str(problem), files=[])


def _finish_job(state: _GUIState, job: dict, prefix: str, log, environment: dict) -> None:
    results = job["directory"] / "results"
    table = results / f"{prefix}.tsv"
    report = results / f"{prefix}.html"
    report_command = [*_cli_command(), "report", str(table), "--output", str(report)]
    return_code = _run_logged(state, job, report_command, log, environment, "Building searchable report")
    if return_code:
        raise RuntimeError(f"HGT-Site report generation exited with code {return_code}.")
    archive = results / f"{prefix}-results.zip"
    output_files = sorted(path for path in results.iterdir() if path.is_file() and path != archive)
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as bundle:
        for path in output_files:
            bundle.write(path, arcname=path.name)
    with state.lock:
        if job.get("cancel_requested"):
            raise _JobCancelled()
        job.update(status="complete", table=table.name, report=report.name, archive=archive.name,
                   truth=f"{prefix}.truth.bed" if job.get("demo") else None,
                   files=[path.name for path in output_files] + [archive.name], error="")


def _run_demo_job(state: _GUIState, job_id: str) -> None:
    with state.lock:
        job = state.jobs[job_id]
        if job.get("cancel_requested"):
            job.update(status="cancelled", stage="Cancelled", error="", files=[])
            return
        if state.closing:
            job.update(status="failed", error="The local interface is stopping.", files=[])
            return
        job["status"] = "running"
        job["stage"] = "Generating synthetic example data"
    prefix = "hgt-site-demo"
    input_prefix = job["directory"] / "input" / "synthetic"
    results = job["directory"] / "results"
    results.mkdir(exist_ok=True)
    try:
        environment = os.environ.copy()
        package_root = str(Path(__file__).resolve().parent.parent)
        environment["PYTHONPATH"] = os.pathsep.join(
            item for item in (package_root, environment.get("PYTHONPATH", "")) if item
        )
        with (job["directory"] / "run.log").open("w", encoding="utf-8") as log:
            simulate_command = [sys.executable, "-m", "hgt_site", "simulate", "--output-prefix", str(input_prefix)]
            return_code = _run_logged(state, job, simulate_command, log, environment,
                                      "Generating synthetic example data")
            if return_code:
                raise RuntimeError(f"Synthetic data generation exited with code {return_code}.")
            table = results / f"{prefix}.tsv"
            call_command = [
                sys.executable, "-m", "hgt_site", "call", "--bam", f"{input_prefix}.sam",
                "--kraken", f"{input_prefix}.kraken2.txt", "--host-taxid", "9606", "--threads", "1",
                "--output", str(table), "--bed", str(results / f"{prefix}.bed"),
            ]
            return_code = _run_logged(state, job, call_command, log, environment,
                                      "Calling sites in the synthetic example")
            if return_code:
                raise RuntimeError(f"HGT-Site demo analysis exited with code {return_code}.")
            shutil.copyfile(f"{input_prefix}.truth.bed", results / f"{prefix}.truth.bed")
            (results / f"{prefix}-README.txt").write_text(
                "This bundle contains a synthetic HGT-Site demonstration generated with `hgt-site simulate`.\n"
                "It does not contain real sequencing data. The .truth.bed file lists the known simulated insertions.\n",
                encoding="utf-8",
            )
            _finish_job(state, job, prefix, log, environment)
    except _JobCancelled:
        with state.lock:
            job.update(status="cancelled", stage="Cancelled", error="", files=[])
    except Exception as problem:
        with state.lock:
            job.update(status="failed", error=str(problem), files=[])


def _handler(state: _GUIState):
    class Handler(http.server.BaseHTTPRequestHandler):
        server_version = "hgt-site-local/1"

        def log_message(self, _format, *_args):
            return

        def _send(self, status: int, body: bytes, content_type: str = "application/json", extra: dict | None = None):
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; connect-src 'self'; img-src 'self' data:; base-uri 'none'; frame-ancestors 'none'; form-action 'self'")
            for key, value in (extra or {}).items():
                self.send_header(key, value)
            self.end_headers()
            self.wfile.write(body)

        def _json(self, status: int, value: dict):
            self._send(status, json.dumps(value).encode(), "application/json; charset=utf-8")

        def _send_file(self, path: Path, content_type: str, extra: dict | None = None):
            self.send_response(200)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(path.stat().st_size))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy", "default-src 'self'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; connect-src 'self'; img-src 'self' data:; base-uri 'none'; frame-ancestors 'none'; form-action 'self'")
            for key, value in (extra or {}).items():
                self.send_header(key, value)
            self.end_headers()
            with path.open("rb") as handle:
                shutil.copyfileobj(handle, self.wfile, length=1024 * 1024)

        def _local_request(self, mutation: bool = False) -> bool:
            host = self.headers.get("Host", "")
            expected = f"127.0.0.1:{state.port}"
            if host != expected or not self.client_address[0].startswith("127."):
                self._json(403, {"error": "This interface accepts requests only from this computer."})
                return False
            if mutation:
                if state.closing:
                    self._json(503, {"error": "The local interface is stopping."})
                    return False
                origin = self.headers.get("Origin")
                token = self.headers.get("X-HGT-Token", "")
                if origin != f"http://{expected}" or not secrets.compare_digest(token, state.token):
                    self._json(403, {"error": "The local request could not be verified. Reload the interface and try again."})
                    return False
            return True

        def _route(self):
            path = urllib.parse.urlsplit(self.path).path
            base = f"/{state.token}"
            if path == base or path == base + "/":
                return ("page",)
            if not path.startswith(base + "/api/"):
                return None
            return tuple(path[len(base + "/api/"):].split("/"))

        def do_GET(self):
            if not self._local_request():
                return
            route = self._route()
            if route == ("page",):
                page = _PAGE.replace("__TOKEN__", state.token).encode()
                self._send(200, page, "text/html; charset=utf-8")
                return
            if route and len(route) == 3 and route[0] == "jobs" and route[2] == "status":
                job = self._get_job(route[1])
                if job is None:
                    self._json(404, {"error": "Analysis session not found."})
                    return
                self._json(200, {"status": job["status"], "demo": job.get("demo", False),
                                 "stage": job.get("stage", ""),
                                 "version": __version__, "python": platform.python_version(),
                                 "os": platform.platform(terse=True),
                                 "log": _tail(job["directory"] / "run.log"), "table": job.get("table"),
                                 "report": job.get("report"), "archive": job.get("archive"),
                                 "truth": job.get("truth"), "error": job.get("error", "")})
                return
            if route and len(route) == 4 and route[0] == "jobs" and route[2] == "file":
                self._serve_result(route[1], route[3])
                return
            self._json(404, {"error": "Not found."})

        def do_POST(self):
            if not self._local_request(mutation=True):
                return
            route = self._route()
            if route == ("jobs",):
                job_id = secrets.token_urlsafe(18)
                directory = state.root / job_id
                with state.lock:
                    if state.closing:
                        self._json(503, {"error": "The local interface is stopping."})
                        return
                    (directory / "input").mkdir(parents=True)
                    state.jobs[job_id] = {"id": job_id, "directory": directory, "uploads": {}, "status": "ready"}
                self._json(201, {"job_id": job_id})
                return
            if route == ("demo",):
                self._start_demo()
                return
            if route and len(route) == 3 and route[0] == "jobs" and route[2] == "run":
                self._start_job(route[1])
                return
            if route and len(route) == 3 and route[0] == "jobs" and route[2] == "preflight":
                self._preflight_job(route[1])
                return
            if route and len(route) == 3 and route[0] == "jobs" and route[2] == "cancel":
                self._cancel_job(route[1])
                return
            self._json(404, {"error": "Not found."})

        def do_PUT(self):
            if not self._local_request(mutation=True):
                return
            route = self._route()
            if route and len(route) == 4 and route[0] == "jobs" and route[2] == "upload":
                self._upload(route[1], route[3])
                return
            self._json(404, {"error": "Not found."})

        def _get_job(self, job_id: str):
            with state.lock:
                return state.jobs.get(job_id)

        def _start_demo(self):
            job_id = secrets.token_urlsafe(18)
            directory = state.root / job_id
            with state.lock:
                if state.closing:
                    self._json(503, {"error": "The local interface is stopping."})
                    return
                (directory / "input").mkdir(parents=True)
                state.jobs[job_id] = {
                    "id": job_id, "directory": directory, "uploads": {}, "status": "queued", "demo": True,
                    "stage": "Queued",
                }
                thread = threading.Thread(target=_run_demo_job, args=(state, job_id), daemon=True)
                state.workers.append(thread)
                thread.start()
            self._json(202, {"job_id": job_id, "status": "running", "demo": True})

        def _upload(self, job_id: str, slot: str):
            job = self._get_job(job_id)
            if job is None:
                self._json(404, {"error": "Analysis session not found."})
                return
            if job["status"] != "ready":
                self._json(409, {"error": "Inputs cannot be changed after analysis starts."})
                return
            if slot not in _FILE_SLOTS:
                self._json(400, {"error": "Unsupported input file type."})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
            except ValueError:
                self._json(400, {"error": "The upload size is invalid."})
                return
            if length < 1:
                self._json(400, {"error": "The selected file is empty."})
                return
            free = shutil.disk_usage(state.root).free
            if length > max(0, free - 64 * 1024 * 1024):
                self._json(413, {"error": "There is not enough free disk space for this file."})
                return
            filename = self.headers.get("X-File-Name", "input-file")
            filename = urllib.parse.unquote(filename).replace("\\", "/").split("/")[-1][:180] or "input-file"
            extension = "".join(Path(filename).suffixes)[-24:]
            uploads = job["uploads"]
            if slot in _SINGLE_FILE_SLOTS and uploads.get(slot):
                self._json(400, {"error": f"Choose only one {slot} file."})
                return
            if slot == "classifications" and len(uploads.get(slot, [])) >= 20:
                self._json(400, {"error": "Choose no more than 20 classification files."})
                return
            index = len(uploads.get(slot, []))
            destination = job["directory"] / "input" / f"{slot.replace('-', '_')}_{index}{extension}"
            remaining = length
            try:
                with destination.open("xb") as output:
                    while remaining:
                        chunk = self.rfile.read(min(1024 * 1024, remaining))
                        if not chunk:
                            raise OSError("The upload ended before the full file arrived.")
                        output.write(chunk)
                        remaining -= len(chunk)
            except OSError as problem:
                destination.unlink(missing_ok=True)
                self._json(500, {"error": f"Could not save {filename} locally: {problem}"})
                return
            uploads.setdefault(slot, []).append({"path": destination, "name": filename})
            self._json(201, {"uploaded": filename, "bytes": length})

        def _preflight_job(self, job_id: str):
            job = self._get_job(job_id)
            if job is None:
                self._json(404, {"error": "Analysis session not found."})
                return
            if job["status"] != "ready":
                self._json(409, {"error": "Inputs can only be checked before analysis starts."})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                options = json.loads(self.rfile.read(length)) if length else {}
                if not isinstance(options, dict):
                    raise ValueError("Analysis options must be an object.")
            except (json.JSONDecodeError, TypeError, ValueError) as problem:
                self._json(400, {"error": str(problem)})
                return
            self._json(200, _preflight(job, options))

        def _cancel_job(self, job_id: str):
            with state.lock:
                job = state.jobs.get(job_id)
                if job is None:
                    self._json(404, {"error": "Analysis session not found."})
                    return
                if job["status"] not in {"queued", "running", "cancelling"}:
                    self._json(409, {"error": "This analysis is no longer running."})
                    return
                job["cancel_requested"] = True
                job["status"] = "cancelling"
                job["stage"] = "Stopping analysis"
                process = job.get("process")
            if process:
                _terminate_process(process)
            self._json(202, {"status": "cancelling"})

        def _start_job(self, job_id: str):
            job = self._get_job(job_id)
            if job is None:
                self._json(404, {"error": "Analysis session not found."})
                return
            try:
                length = int(self.headers.get("Content-Length", "0"))
                options = json.loads(self.rfile.read(length)) if length else {}
                if not isinstance(options, dict):
                    raise ValueError("Analysis options must be an object.")
                command, prefix = _build_command(job, options)
            except SystemExit:
                self._json(400, {"error": "One or more numeric options have an invalid value. Check the analysis settings."})
                return
            except (json.JSONDecodeError, TypeError, ValueError, OSError) as problem:
                self._json(400, {"error": str(problem)})
                return
            with state.lock:
                if state.closing:
                    self._json(503, {"error": "The local interface is stopping."})
                    return
                if job["status"] != "ready":
                    self._json(409, {"error": "This analysis has already been started."})
                    return
                job["status"] = "queued"
                job["stage"] = "Queued"
                thread = threading.Thread(target=_run_job, args=(state, job_id, command, prefix), daemon=True)
                state.workers.append(thread)
                thread.start()
            self._json(202, {"status": "running"})

        def _serve_result(self, job_id: str, name: str):
            job = self._get_job(job_id)
            if job is None or job["status"] != "complete" or name not in job.get("files", []):
                self._json(404, {"error": "Result file not available."})
                return
            path = job["directory"] / "results" / name
            if not path.is_file() or path.parent != job["directory"] / "results":
                self._json(404, {"error": "Result file not available."})
                return
            if path.suffix == ".html":
                self._send_file(path, "text/html; charset=utf-8")
                return
            content_type = "application/zip" if path.suffix == ".zip" else "text/tab-separated-values; charset=utf-8"
            self._send_file(path, content_type, {"Content-Disposition": f'attachment; filename="{path.name}"'})

    return Handler


def launch(port: int = 0, no_browser: bool = False, on_ready=None, stop_event=None) -> None:
    """Start the local browser interface; temporary inputs are removed on exit."""
    if not 0 <= port <= 65535:
        raise ValueError("Port must be between 0 and 65535.")
    with tempfile.TemporaryDirectory(prefix="hgt-site-gui-") as folder:
        token = secrets.token_urlsafe(32)
        state = _GUIState(Path(folder), token, port)
        server = http.server.ThreadingHTTPServer(("127.0.0.1", port), _handler(state))
        server.daemon_threads = True
        state.port = server.server_address[1]
        url = f"http://127.0.0.1:{state.port}/{token}/"
        print(f"HGT-Site local interface: {url}", file=sys.stderr, flush=True)
        stop_message = ("Close the desktop window to stop it and remove temporary input files."
                        if stop_event is not None else
                        "Press Ctrl+C in this terminal to stop it and remove temporary input files.")
        print(stop_message, file=sys.stderr, flush=True)
        if on_ready is not None:
            on_ready(url)
        serving = threading.Thread(target=server.serve_forever, daemon=True)
        serving.start()
        try:
            if not no_browser:
                try:
                    webbrowser.open(url)
                except webbrowser.Error:
                    pass
            if stop_event is None:
                serving.join()
            else:
                while not stop_event.wait(0.25):
                    if not serving.is_alive():
                        break
        except KeyboardInterrupt:
            pass
        finally:
            with state.lock:
                state.closing = True
                workers = list(state.workers)
                processes = [job.get("process") for job in state.jobs.values() if job.get("process")]
            for process in processes:
                if process.poll() is None:
                    _terminate_process(process)
            for worker in workers:
                worker.join(timeout=5)
            for process in processes:
                if process.poll() is None:
                    try:
                        process.wait(timeout=2)
                    except subprocess.TimeoutExpired:
                        _terminate_process(process, force=True)
                        process.wait()
            for worker in workers:
                worker.join(timeout=2)
            server.shutdown()
            serving.join(timeout=2)
            server.server_close()

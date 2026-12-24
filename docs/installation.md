# Installation

## Run it in a browser, with no local installation

hgt-site is available on [usegalaxy.eu](https://usegalaxy.eu/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fiuc%2Fhgt_site%2Fhgt_site_call), so you can run it through a web interface without using a command line or installing software on your computer. In Galaxy, provide a host-aligned BAM or SAM and either per-read taxonomic classifications or a known donor FASTA; the tool returns a candidate-sites table, BED, and VCF. You can also install the wrapper on another Galaxy server from the [Galaxy Tool Shed](https://toolshed.g2.bx.psu.edu/view/iuc/hgt_site).

Follow the [Galaxy quickstart](galaxy-quickstart.md) to try the interface with the wrapper's small synthetic example, or print the [one-page lab handout](lab-handout.pdf).

## Run in a browser on your computer

If you want a browser interface for your own files without uploading them to a Galaxy server, install hgt-site locally and run:

```bash
hgt-site gui
```

hgt-site opens a local page where you can either click **Try synthetic demo** or choose a BAM, CRAM or SAM alignment and provide existing per-read classifications, a donor FASTA, or a local Kraken2 database. The demo generates a small example with known insertion sites and needs no input files or database; its results include the known sites as a BED file. You can also add optional reference, annotation, control and exclusion files for your own analysis. The interface calls the same `hgt-site call` or `hgt-site run` command as the terminal workflow; the scientific method and defaults are unchanged. Kraken2 must be installed and available on `PATH` when using a database.

For HGT into bacteria, choose **Bacterial recipient**, enter the recipient's NCBI taxid, and provide per-read classifications for unmapped reads (or a donor FASTA). The result's `top_taxid` identifies the main classified foreign taxon supporting each site. If related bacteria in the sample can map to the recipient reference, the optional `--max-anchor-divergence` setting can filter divergent anchors; it stays off by default. See the [bacterial-host guidance](usage.md#a-bacterial-host-or-anything-related-to-the-host-in-the-sample) before using it.

Before analysis starts, the interface checks that it can read the alignment and classifier inputs and validates the selected options. It shows any issues to fix, plus a warning when an alignment index is missing. During a run it displays the current stage and log; use **Cancel analysis** to stop the active command and its child processes.

The interface listens on `127.0.0.1` only. Selected files are streamed to a temporary folder on your computer, analysis runs locally, and the results are offered as a ZIP bundle, TSV and searchable HTML report. Stop the interface with Ctrl+C in the terminal; temporary inputs and outputs are removed when it exits. Use `hgt-site gui --no-browser` to print the local URL without opening it, or `hgt-site gui --port 8080` to choose a port.

After a run, an optional feedback link opens the project's GitHub form. Nothing is sent automatically; the interface can copy the HGT-Site version, Python version and operating system for you to paste if you choose.

## Launch the local interface as a desktop app

The desktop app is a downloadable, click-to-launch version of HGT-Site. It starts the analysis service on your computer and opens the interface in your browser; you do not need to open a terminal.

1. Open [GitHub Releases](https://github.com/iraajgangavaram/hgt-site/releases/latest).
2. Download the asset for your operating system:
   - **macOS:** `hgt-site-desktop-macos.zip`. Open the ZIP, then open `hgt-site-desktop.app`.
   - **Linux:** `hgt-site-desktop-linux.tar.gz`. Extract it, then launch `hgt-site-desktop` from the extracted folder. If your file manager asks, choose **Run**.
3. In the small HGT-Site window, choose **Open HGT-Site**. The interface opens in your browser. Close the HGT-Site window to stop the local service.

The app includes the HGT-Site analysis worker. Your input files are processed on your computer. A synthetic demo is available from the **Try synthetic demo** button and needs no input files or Kraken2 database.

Desktop builds are provided for macOS and Linux. Native Windows builds are not currently available because HGT-Site depends on `pysam`, which does not currently support Windows. On Windows, use a Galaxy server or run HGT-Site within WSL instead.

### Install the paired-FASTQ workflow tools together

The `raw-run` command also needs minimap2, Kraken2, and a Kraken2 database. Native Windows is not supported by HGT-Site's current `pysam` dependency; use this environment on macOS, Linux, or WSL. Download the included [raw-run environment file](https://raw.githubusercontent.com/iraajgangavaram/hgt-site/main/environment-raw-run.yml), then run these commands from the folder where you saved it:

```bash
conda env create -f environment-raw-run.yml
conda activate hgt-site-raw-run
```

The environment file pins HGT-Site to version 0.7.0. Download or build a Kraken2 database separately; it is not included in the environment. The diagnostic checks for the expected Kraken2 database files, but does not validate their contents. Check the setup before a run with:

```bash
hgt-site doctor --raw-run --kraken-db /path/to/kraken2-db
```

Then follow the [`raw-run` command example](usage.md#start-from-paired-fastq-reads).

## Performance at a glance

In the published benchmark, the site-calling step took a median of 2.7 seconds on a 2.1-million-read sample after host alignment; running Kraken2 on the unmapped reads brought the measured post-alignment total to 15 seconds. These timings came from five runs on one 2-core machine, so your results will vary with the input and hardware. The [benchmark page](benchmarks.md#speed) includes the scaling measurements and full setup.

## From PyPI

```bash
pip install hgt-site
```

## From Bioconda

```bash
conda install -c conda-forge -c bioconda hgt-site
```

The Bioconda package comes with a container built automatically, so hgt-site can be run with nothing installed:

```bash
docker run --rm quay.io/biocontainers/hgt-site:0.5.0--pyhdfd78af_0 hgt-site --help
```

The exact tag for a release is listed on its [Bioconda page](https://bioconda.github.io/recipes/hgt-site/README.html), and the matching Singularity image is on the [Galaxy depot](https://depot.galaxyproject.org/singularity/).

Bioconda packages are built and tested on their own infrastructure before they
are published, so a successful install is also a check that the package works
on a clean machine.

## From source

```bash
git clone https://github.com/iraajgangavaram/hgt-site.git
cd hgt-site
pip install .
```

## Requirements

- Python 3.10 or newer.
- pysam, installed as a dependency. It is needed for BAM and CRAM input; plain SAM files can be read without it.

## Checking the install

```bash
hgt-site --version
```

## Check it works

```bash
hgt-site selftest
```

hgt-site builds a small dataset with known insertion sites, calls it, and checks that what comes back is what went in. It needs no data, no Kraken2 database and no network, and it leaves nothing behind. If it prints that hgt-site is working, the installation is sound and any later problem is in the inputs rather than the install.

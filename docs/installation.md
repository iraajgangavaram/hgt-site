# Installation

## Run it in a browser, with no local installation

hgt-site is available on [usegalaxy.eu](https://usegalaxy.eu/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fiuc%2Fhgt_site%2Fhgt_site_call), so you can run it through a web interface without using a command line or installing software on your computer. In Galaxy, provide a host-aligned BAM or SAM and either per-read taxonomic classifications or a known donor FASTA; the tool returns a candidate-sites table, BED, and VCF. You can also install the wrapper on another Galaxy server from the [Galaxy Tool Shed](https://toolshed.g2.bx.psu.edu/view/iuc/hgt_site).

Follow the [Galaxy quickstart](galaxy-quickstart.md) to try the interface with the wrapper's small synthetic example, or print the [one-page lab handout](lab-handout.pdf).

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

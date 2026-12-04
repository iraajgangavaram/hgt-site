# Try hgt-site in Galaxy

![Three-step illustrated overview of opening hgt-site, selecting a synthetic BAM and matching classifier output, and reviewing the result table in Galaxy. This is an illustration, not a screen recording.](images/galaxy-walkthrough.gif)

This short walkthrough runs the Galaxy version of hgt-site on the project's
small synthetic example. It needs no local installation and uses no real
sequencing data. The example is for learning the interface and interpreting
the outputs; it does not validate performance on biological samples.

## 1. Open the tool

Open [hgt-site on usegalaxy.eu](https://usegalaxy.eu/?tool_id=toolshed.g2.bx.psu.edu%2Frepos%2Fiuc%2Fhgt_site%2Fhgt_site_call).
You can use the tool without signing in, but an account is needed to save work
between browser sessions. Check the [UseGalaxy.eu data policy](https://usegalaxy-eu.github.io/gdpr/)
before uploading any private or sensitive data.

## 2. Load the example files

Download both small files from the `v0.5.0` test fixture, then use Galaxy's
**Upload** panel and **Choose local file** to add them to your history:

- [Host-aligned synthetic BAM](https://raw.githubusercontent.com/iraajgangavaram/hgt-site/v0.5.0/galaxy/tools/hgt_site/test-data/sim.bam)
- [Synthetic per-read taxonomic calls](https://raw.githubusercontent.com/iraajgangavaram/hgt-site/v0.5.0/galaxy/tools/hgt_site/test-data/sim.kraken2.txt)

The reads and calls were generated for the Galaxy wrapper's test, not taken
from a biological sample. Keep the data types as BAM and tabular. The
classification file must contain per-read calls whose read names match those
in the alignment; a Kraken2 report is not the right input. If Galaxy does not
recognize the BAM automatically, set its datatype to `bam`.

## 3. Set the parameters

In the tool form, choose:

1. **Reads aligned to the host genome:** the synthetic BAM.
2. **How the foreign reads are identified:** the classifier option.
3. **Per-read taxonomic calls:** the synthetic tabular file.
4. **NCBI taxonomy ID of the host:** `9606` for the human host in this example.
5. Leave the matched control and advanced settings at their defaults.

Select **Run Tool**. The example is small; Galaxy queues it just like any other
tool job. The example is designed to report two passing sites. The exact
junction can be less precise if a coordinate-sorted BAM index is not available.

## 4. Read the outputs

Galaxy adds three datasets to the history:

- **Candidate sites table:** every candidate, with the evidence and a `PASS`
  value or the reasons it did not pass.
- **BED:** only sites that passed all filters.
- **VCF:** all candidates, with the pass or filter status.

A passing row is a candidate for follow-up, not proof of an integration. Open
the table and compare `n_pairs` with `expected_pairs`, check the q-value and
taxon fraction, and look for split reads. See [Reading the results](interpreting.md)
for a fuller explanation.

## If something blocks the first run

Check that Galaxy recognized the alignment as BAM and the calls as tabular,
that the classifier output is per-read rather than a summary report, and that
both files came from the same sample. For general first-run feedback, use the
[optional feedback form](https://github.com/iraajgangavaram/hgt-site/issues/new?template=first_run_feedback.yml).
It does not ask for sequence files, sample identifiers, or contact details.

[Download the one-page lab handout](lab-handout.pdf).

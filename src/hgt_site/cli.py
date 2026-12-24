import argparse
import logging
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

from . import __version__
from .call import DEFAULTS, call_sites, write_bed, write_multiqc, write_table, write_vcf
from .classifiers import FORMATS
from .cohort import COMMON_FRACTION
from .cohort import WINDOW as COHORT_WINDOW
from .donor import SYNTHETIC_CONSTRUCT as DONOR_TAXID
from .sites import site_filter

THRESHOLD_HELP = {
    "min_mapq": "Minimum mapping quality for a read to count as an anchor",
    "max_gap": "Maximum gap in bp between neighbouring anchors in one site",
    "max_span": "Maximum width in bp of one site",
    "window": "Window in bp used for the enrichment test and the split-read search",
    "min_support": "Minimum number of supporting pairs for a site to pass",
    "min_taxon_fraction": "Minimum share of pairs from the main taxon before MIXED_TAXA is considered",
    "max_other_pvalue": "P-value below which pairs from other taxa count as an excess (MIXED_TAXA)",
    "min_mean_mapq": "Minimum mean mapping quality of the anchors (LOW_MAPQ)",
    "min_complexity": "Minimum mean 3-mer entropy of the unmapped mates (LOW_COMPLEXITY)",
    "max_qvalue": "Maximum q-value of the enrichment test (NOT_ENRICHED)",
}


def _add_common(
    parser, kraken_required, *, include_bam=True, reference_required=False,
    include_long_reads=True, include_classifier=True, include_index=True,
):
    if include_bam:
        parser.add_argument("--bam", required=True, help="Paired-end reads aligned to the host (BAM, CRAM or SAM)")
    if kraken_required:
        # Not required by argparse, because --donor is the other way to supply
        # the same information. _call checks that exactly one was given.
        parser.add_argument(
            "--classifications", "--kraken", dest="kraken", nargs="+",
            help="Per-read taxonomic calls for the unmapped reads, from Kraken2, KrakenUniq, Kaiju, "
                 "Centrifuge, DIAMOND or BLAST, or any two-column file of read name and taxid "
                 "(one or more files, gzipped or not). Use this or --donor",
        )
        parser.add_argument(
            "--donor",
            help="FASTA of the donor sequence, gzipped or not, for a vector, transgene or viral "
                 "genome you already know. The unmapped reads are matched against it directly, so "
                 "no classifier and no classifier database are needed. Use this or --classifications",
        )
        parser.add_argument(
            "--donor-taxid", type=int, default=DONOR_TAXID,
            help=f"Taxid to report donor reads under (default {DONOR_TAXID}, NCBI's synthetic construct)",
        )
    parser.add_argument("--host-taxid", required=True, type=int, help="NCBI taxid of the host, e.g. 9606")
    parser.add_argument("--nodes", help="NCBI nodes.dmp, so the whole host lineage is excluded")
    parser.add_argument(
        "--exclude-taxid", type=int, action="append", default=[],
        help="Extra taxid to ignore, repeatable. With --nodes it covers the whole clade, so "
             "excluding a family ignores every species in it. Use it when the host has "
             "relatives in the sample, whose reads map to conserved host genes and look like "
             "junctions"
    )
    if include_classifier:
        parser.add_argument(
            "--classifier", default="auto", choices=FORMATS,
            help="Which classifier wrote the per-read calls (default: work it out from the file)",
        )
    parser.add_argument(
        "--exclude-regions",
        help="BED file of positions to leave out, gzipped or not. A candidate overlapping one is "
             "reported with EXCLUDED in the filter column instead of passing. Use it for the "
             "artefacts a protocol or a reference produces in every sample",
    )
    parser.add_argument(
        "--local-background", action="store_true",
        help="Estimate the expected number of chance chimeras at a site from host coverage near "
             "that site rather than from one genome-wide rate. Worth using where coverage is "
             "uneven, as in a tumour with copy-number changes, an amplified library or RNA-seq",
    )
    parser.add_argument("--reference", required=reference_required,
                        help="Reference FASTA, needed for CRAM input")
    parser.add_argument(
        "--control",
        help="An hgt-site table from a matched control, such as the normal tissue beside a "
             "tumour. A candidate the control also has is flagged IN_CONTROL rather than "
             "passing, since the same person's own tissue says what the background looks like",
    )
    parser.add_argument(
        "--control-min-pairs", type=int, metavar="N",
        help="Supporting reads a control candidate needs before it counts as present "
             "(default 5). A control makes thousands of weak candidates from chance "
             "chimeras, so counting every one of them rejects almost everything",
    )
    parser.add_argument(
        "--control-window", type=int, metavar="BP",
        help="How far a control candidate may sit from a site and still count as the same "
             "position (default 300)",
    )
    parser.add_argument(
        "--max-anchor-divergence", type=float, metavar="FRACTION",
        help="Reject an anchored read whose mismatches and indels exceed this fraction of its "
             "aligned bases. Use it when something in the sample is homologous to the host, as "
             "with a bacterial host and its relatives: such a read maps to a conserved host gene "
             "at good quality but carries the mismatches of the distance between the two "
             "organisms, where a read genuinely from the host carries almost none. Needs the "
             "aligner's NM tag. Off by default",
    )
    if include_long_reads:
        parser.add_argument(
            "--long-reads",
            action="store_true",
            help="The alignment is long reads (Nanopore or PacBio). The junction is read off the "
                 "clipped tail of a single read instead of from a pair, so this needs --donor "
                 "rather than a classifier",
        )
    if include_index:
        parser.add_argument(
            "--index",
            help="Index of the alignment, if it is not in the usual place beside it. "
                 "Without an index the junctions are estimated from read pairs instead of "
                 "being read off split reads",
        )
    parser.add_argument(
        "--annotation",
        help="GTF or GFF3 file of gene annotations, gzipped or not. Each site is reported with the gene "
             "it falls in, or the nearest gene within --max-gene-distance",
    )
    parser.add_argument(
        "--max-gene-distance", type=int, default=100_000, metavar="BP",
        help="How far from a gene a site can be and still have it reported as the nearest (default 100000)",
    )
    parser.add_argument("--threads", type=int, default=1, help="Threads for reading files and for Kraken2 (default 1)")
    parser.add_argument(
        "--no-split-reads", action="store_true",
        help="Do not look for split reads at the junctions (they are only used with indexed BAM or CRAM, or SAM)",
    )
    parser.add_argument("-o", "--output", required=True, help="Output TSV")
    parser.add_argument("--bed", help="Also write the sites that passed every filter as a BED file")
    parser.add_argument(
        "--vcf",
        help="Also write every candidate site as a VCF file, with PASS or the failing flags in FILTER. "
             "A name ending in .gz is block compressed and indexed with tabix",
    )
    parser.add_argument("--multiqc", help="Also write a summary table for MultiQC (name it <something>_mqc.json)")
    parser.add_argument("--sample-name", help="Sample name for the MultiQC table (default: the alignment file name)")
    limits = parser.add_argument_group("thresholds")
    for key, value in DEFAULTS.items():
        limits.add_argument(
            f"--{key.replace('_', '-')}", type=type(value), default=None,
            help=f"{THRESHOLD_HELP[key]} (default {value})",
        )


def build_parser():
    parser = argparse.ArgumentParser(
        prog="hgt-site",
        description="Call candidate horizontal gene transfer sites from host alignments and Kraken2 read calls.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    run = sub.add_parser(
        "run",
        help="Classify the unmapped reads with Kraken2 and call sites, in one step",
        description="Pull the unmapped reads out of a host alignment, classify them with Kraken2, and call "
                    "candidate sites. Needs kraken2 on PATH and a Kraken2 database.",
    )
    _add_common(run, kraken_required=False)
    run.add_argument("--kraken-db", required=True, help="Kraken2 database directory")
    run.add_argument(
        "--workdir",
        help="Where to keep the unmapped reads and the Kraken2 output (default: a temporary folder, deleted after)",
    )
    run.add_argument(
        "--kraken-arg", action="append", default=[], metavar="ARG",
        help="Extra argument passed on to Kraken2, such as --confidence=0.1 (repeatable)",
    )

    raw_run = sub.add_parser(
        "raw-run",
        help="Align paired FASTQ reads, classify unmapped reads, and call sites",
        description="Align paired short reads to a host reference with minimap2, classify unmapped reads "
                    "with Kraken2, and call candidate sites using the existing HGT-Site method.",
    )
    _add_common(
        raw_run, kraken_required=False, include_bam=False, reference_required=True,
        include_long_reads=False, include_classifier=False, include_index=False,
    )
    raw_run.add_argument("--reads1", required=True, help="Forward paired-end FASTQ (gzipped or plain)")
    raw_run.add_argument("--reads2", required=True, help="Reverse paired-end FASTQ (gzipped or plain)")
    raw_run.add_argument("--kraken-db", required=True, help="Kraken2 database directory")
    raw_run.add_argument(
        "--workdir",
        help="Where to keep the host alignment and Kraken2 intermediates (default: temporary, deleted after)",
    )
    raw_run.add_argument(
        "--kraken-arg", action="append", default=[], metavar="ARG",
        help="Extra argument passed on to Kraken2, such as --confidence=0.1 (repeatable)",
    )

    call = sub.add_parser("call", help="Call candidate sites from an alignment and existing Kraken2 output")
    _add_common(call, kraken_required=True)

    cohort = sub.add_parser(
        "cohort",
        help="Combine the sites called in several samples and flag the recurrent ones",
        description="Merge the per-sample tables hgt-site writes into one, so a position seen in "
                    "every sample, which is usually an artefact, can be told from one seen in a "
                    "few. Reads the output of calling, so samples called at different times can "
                    "be combined without rerunning anything.",
    )
    cohort.add_argument("sites", nargs="+", help="Per-sample hgt-site TSV files, one per sample")
    cohort.add_argument(
        "--names", nargs="+",
        help="Sample names, in the same order as the files (default: taken from the file names)",
    )
    cohort.add_argument("-o", "--output", required=True, help="Output TSV of merged positions")
    cohort.add_argument("--matrix", help="Also write a position by sample presence grid")
    cohort.add_argument(
        "--window", type=int, default=COHORT_WINDOW, metavar="BP",
        help=f"Positions this far apart or closer count as the same site (default {COHORT_WINDOW})",
    )
    cohort.add_argument(
        "--common-fraction", type=float, default=COMMON_FRACTION, metavar="F",
        help=f"Flag a site as COMMON when it appears in this share of the samples (default {COMMON_FRACTION})",
    )
    cohort.add_argument(
        "--include-failed", action="store_true",
        help="Use every candidate site, not only the ones that passed every filter",
    )

    report = sub.add_parser(
        "report",
        help="Create a searchable, standalone HTML report from a result table",
        description="Summarize an hgt-site result table in a browser-readable report without rerunning the analysis.",
    )
    report.add_argument("sites", help="hgt-site result TSV")
    report.add_argument("-o", "--output", required=True, help="Output HTML report")

    sub.add_parser(
        "selftest",
        help="Check the installation by calling a dataset whose answers are known",
        description="Build a small dataset with known insertion sites, call it, and check the "
                    "sites that come back are the ones that were put in. Needs no data and no "
                    "database, and leaves nothing behind.",
    )

    sim = sub.add_parser("simulate", help="Write a small simulated dataset with known insertion sites")
    sim.add_argument("-o", "--output-prefix", required=True)
    sim.add_argument("--seed", type=int, default=1)

    doctor = sub.add_parser(
        "doctor",
        help="Check the HGT-Site installation and optional raw-run requirements",
        description="Check Python and pysam, and optionally verify minimap2, Kraken2 and a Kraken2 database.",
    )
    doctor.add_argument("--raw-run", action="store_true", help="Check minimap2 and Kraken2 on PATH")
    doctor.add_argument("--kraken-db", help="Also check a Kraken2 database directory (implies --raw-run)")

    gui = sub.add_parser(
        "gui",
        help="Run HGT-Site from a browser on this computer",
        description="Start a browser interface bound to this computer only. Uploaded inputs are kept in a temporary "
                    "local folder and removed when the interface stops.",
    )
    gui.add_argument("--port", type=int, default=0, help="Local port to use (default: choose an available port)")
    gui.add_argument("--no-browser", action="store_true", help="Print the local URL without opening a browser")
    return parser


def _write_outputs(args, sites, summary):
    write_table(sites, args.output)
    sample = args.sample_name or Path(args.bam).name.split(".")[0]
    if args.bed:
        write_bed(sites, args.bed)
    if args.vcf:
        write_vcf(
            sites, args.vcf, __version__,
            contigs=summary.get("contig_lengths"),
            command=args.command_line,
            settings=summary.get("settings"),
            sample=sample,
            reference=args.reference,
        )
    if args.multiqc:
        write_multiqc(sites, args.multiqc, sample, summary)
    passed = sum(1 for s in sites if site_filter(s) == "PASS")
    print(f"{len(sites)} candidate sites, {passed} passed filters -> {args.output}", file=sys.stderr)


def _call(args, kraken):
    opts = {k: getattr(args, k) for k in DEFAULTS}
    summary = {}
    donor = getattr(args, "donor", None)
    sites = call_sites(
        args.bam, kraken, args.host_taxid, args.nodes, args.exclude_taxid, args.reference,
        threads=args.threads, split_reads=not args.no_split_reads, annotation=args.annotation,
        max_gene_distance=args.max_gene_distance, classifier=getattr(args, "classifier", "kraken2"),
        exclude_regions=args.exclude_regions, donor=donor,
        donor_taxid=getattr(args, "donor_taxid", DONOR_TAXID),
        local_background=args.local_background, index=getattr(args, "index", None),
        long_reads=getattr(args, "long_reads", False),
        control=getattr(args, "control", None),
        control_min_pairs=getattr(args, "control_min_pairs", None),
        control_window=getattr(args, "control_window", None),
        max_anchor_divergence=getattr(args, "max_anchor_divergence", None),
        summary=summary, **opts
    )
    _write_outputs(args, sites, summary)


def _run_raw_reads(args):
    """Align paired short reads, then reuse the established Kraken2/caller path."""
    import tempfile

    from .prepare import ToolMissing, prepare

    minimap2 = shutil.which("minimap2")
    if minimap2 is None:
        raise ToolMissing(
            "minimap2 was not found on PATH. Install it with "
            "'conda install -c conda-forge -c bioconda minimap2'."
        )
    if shutil.which("kraken2") is None:
        raise ToolMissing(
            "kraken2 was not found on PATH. Install it with "
            "'conda install -c conda-forge -c bioconda kraken2'."
        )
    if not Path(args.kraken_db).is_dir():
        raise ToolMissing(f"The Kraken2 database {args.kraken_db} is not a directory.")
    for option in ("reference", "reads1", "reads2"):
        path = Path(getattr(args, option))
        if not path.is_file():
            raise ValueError(f"--{option.replace('_', '-')} input file not found: {path}")

    temporary = None
    if args.workdir:
        workdir = Path(args.workdir)
        workdir.mkdir(parents=True, exist_ok=True)
    else:
        temporary = tempfile.TemporaryDirectory(prefix="hgt-site-raw-")
        workdir = Path(temporary.name)

    try:
        partial_sam = workdir / "host.sam.partial"
        partial_bam = workdir / "host.bam.partial"
        bam = workdir / "host.bam"
        command = [
            minimap2, "-ax", "sr", "-t", str(args.threads), "-o", str(partial_sam),
            str(args.reference), str(args.reads1), str(args.reads2),
        ]
        logging.getLogger(__name__).info("Aligning paired reads to the host reference with minimap2.")
        result = subprocess.run(command, check=False)
        if result.returncode:
            raise ValueError(f"minimap2 exited with status {result.returncode}; see its error output above.")
        if not partial_sam.is_file() or partial_sam.stat().st_size == 0:
            raise ValueError("minimap2 completed without producing an alignment.")
        import pysam

        logging.getLogger(__name__).info("Sorting and indexing the host alignment for exact junction refinement.")
        try:
            pysam.sort("-@", str(args.threads), "-o", str(partial_bam), str(partial_sam))
            pysam.index("-@", str(args.threads), str(partial_bam))
        except pysam.utils.SamtoolsError as problem:
            raise ValueError(f"Could not sort or index the host alignment: {problem}") from problem
        index_partial = Path(f"{partial_bam}.bai")
        if not partial_bam.is_file() or not index_partial.is_file():
            raise ValueError("The sorted host alignment or its index was not created.")
        partial_sam.unlink()
        partial_bam.replace(bam)
        index_partial.replace(Path(f"{bam}.bai"))

        args.bam = str(bam)
        args.classifier = "kraken2"
        if not args.sample_name:
            sample = Path(args.reads1).name
            for suffix in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
                if sample.lower().endswith(suffix):
                    sample = sample[:-len(suffix)]
                    break
            args.sample_name = sample
        kraken = prepare(args.bam, args.kraken_db, workdir, args.reference, args.threads, args.kraken_arg)
        _call(args, [str(kraken)])
    finally:
        if temporary is not None:
            temporary.cleanup()


def _selftest():
    """Call a dataset with known answers and report whether they came back.

    This exists so that someone can tell a broken installation from a broken
    input before they spend time on their own data.
    """
    import tempfile

    from .evaluate import evaluate, read_truth
    from .simulate import SimConfig, simulate

    with tempfile.TemporaryDirectory(prefix="hgt-site-selftest-") as folder:
        prefix = str(Path(folder) / "selftest")
        truth = simulate(prefix, SimConfig(seed=1))
        print(f"Built a dataset with {len(truth)} known insertions.", file=sys.stderr)
        sites = call_sites(f"{prefix}.sam", [f"{prefix}.kraken2.txt"], 9606)
        passed = [s for s in sites if site_filter(s) == "PASS"]
        calls = [(s.chrom, s.start, s.end) for s in passed]
        score = evaluate(calls, read_truth(f"{prefix}.truth.bed"))

    print(
        f"Called {len(sites)} candidate sites, of which {len(passed)} passed every filter.",
        file=sys.stderr,
    )
    print(
        f"Of those, {score['true_calls']} are real insertions, and "
        f"{score['recovered']} of the {score['truth']} insertions were found.",
        file=sys.stderr,
    )
    if score["true_calls"] == len(passed) and score["recovered"] == score["truth"]:
        print(f"hgt-site {__version__} is working.", file=sys.stderr)
        return 0
    print(
        "This installation did not reproduce the expected result. Please report it at "
        "https://github.com/iraajgangavaram/hgt-site/issues with this output and your "
        "Python version.",
        file=sys.stderr,
    )
    return 1


def _same_path(left, right):
    """Whether two paths identify the same location, including symlinks/hard links."""
    if Path(left).resolve() == Path(right).resolve():
        return True
    try:
        return os.path.samefile(left, right)
    except FileNotFoundError:
        return False


def _validate_options(args):
    """Reject numeric options outside the ranges the caller and model support."""

    def at_least(option, value, minimum):
        if value < minimum:
            raise ValueError(f"{option} must be at least {minimum} (got {value}).")

    def between(option, value, minimum, maximum):
        if not minimum <= value <= maximum:
            raise ValueError(f"{option} must be between {minimum} and {maximum} (got {value}).")

    if args.command in ("call", "run", "raw-run"):
        at_least("--host-taxid", args.host_taxid, 1)
        for taxid in args.exclude_taxid:
            at_least("--exclude-taxid", taxid, 1)
        at_least("--threads", args.threads, 1)
        for option in ("min_mapq", "min_mean_mapq"):
            value = getattr(args, option)
            if value is None:
                value = DEFAULTS[option]
            between(f"--{option.replace('_', '-')}", value, 0, 255)
        for option in ("max_gap", "max_span"):
            value = getattr(args, option)
            if value is None:
                value = DEFAULTS[option]
            at_least(f"--{option.replace('_', '-')}", value, 0)
        for option, minimum in (("window", 1), ("min_support", 1)):
            value = getattr(args, option)
            if value is None:
                value = DEFAULTS[option]
            at_least(f"--{option.replace('_', '-')}", value, minimum)
        for option in ("min_taxon_fraction", "max_other_pvalue", "min_complexity", "max_qvalue"):
            value = getattr(args, option)
            if value is None:
                value = DEFAULTS[option]
            between(f"--{option.replace('_', '-')}", value, 0, 1)
        for option in ("control_min_pairs", "control_window", "max_gene_distance"):
            value = getattr(args, option, None)
            if value is not None:
                at_least(f"--{option.replace('_', '-')}", value, 0 if option != "control_min_pairs" else 1)
        divergence = args.max_anchor_divergence
        if divergence is not None and (not math.isfinite(divergence) or divergence < 0):
            raise ValueError(
                f"--max-anchor-divergence must be a finite, non-negative number (got {divergence})."
            )
        donor_taxid = getattr(args, "donor_taxid", None)
        if donor_taxid is not None:
            at_least("--donor-taxid", donor_taxid, 1)
    elif args.command == "cohort":
        at_least("--window", args.window, 0)
        between("--common-fraction", args.common_fraction, 0, 1)


def _validate_paths(args):
    """Reject output paths that could overwrite another output or an input."""
    if args.command in ("call", "run", "raw-run"):
        outputs = [("--output", args.output)]
        for option in ("bed", "vcf", "multiqc"):
            path = getattr(args, option, None)
            if path:
                outputs.append((f"--{option}", path))

        inputs = []
        if args.command == "raw-run":
            inputs.extend((("--reads1", args.reads1), ("--reads2", args.reads2)))
            if _same_path(args.reads1, args.reads2):
                raise ValueError("--reads1 and --reads2 must be different files.")
        else:
            inputs.append(("--bam", args.bam))
        for option in ("reference", "nodes", "exclude_regions", "control", "annotation", "donor"):
            path = getattr(args, option, None)
            if path:
                inputs.append((f"--{option.replace('_', '-')}", path))
        for path in getattr(args, "kraken", None) or ():
            inputs.append(("--classifications", path))
        if args.command in ("run", "raw-run"):
            inputs.append(("--kraken-db", args.kraken_db))
            if args.workdir:
                intermediates = ["unmapped.fq", "kraken2.txt", "kraken2.report"]
                if args.command == "raw-run":
                    intermediates.extend(("host.sam.partial", "host.bam", "host.bam.bai", "host.bam.partial",
                                          "host.bam.partial.bai"))
                    for name in intermediates:
                        intermediate = Path(args.workdir) / name
                        for input_option, input_path in inputs:
                            if input_option != "--workdir intermediate" and _same_path(intermediate, input_path):
                                raise ValueError(
                                    f"--workdir would overwrite {input_option} input: {intermediate}."
                                )
                inputs.extend(
                    ("--workdir intermediate", Path(args.workdir) / name)
                    for name in intermediates
                )
    elif args.command == "cohort":
        outputs = [("--output", args.output)]
        if args.matrix:
            outputs.append(("--matrix", args.matrix))
        inputs = [("input site table", path) for path in args.sites]
    elif args.command == "report":
        outputs = [("--output", args.output)]
        inputs = [("input site table", args.sites)]
    else:
        return

    for index, (option, path) in enumerate(outputs):
        for other_option, other_path in outputs[:index]:
            if _same_path(path, other_path):
                raise ValueError(
                    f"{other_option} and {option} must refer to different files (same path: {path})."
                )
        for input_option, input_path in inputs:
            if _same_path(path, input_path):
                raise ValueError(f"{option} would overwrite {input_option} input: {path}.")


def main(argv=None):
    given = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(given)
    # Recorded in the VCF header. Taken from what was parsed rather than from
    # sys.argv, so an embedded call records its own arguments and not the
    # arguments of whatever program called it.
    args.command_line = " ".join(["hgt-site", *given])
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s", stream=sys.stderr)
    try:
        _validate_options(args)
        _validate_paths(args)
    except (OSError, ValueError) as problem:
        print(f"ERROR: {problem}", file=sys.stderr)
        return 1
    if args.command == "call":
        if bool(args.kraken) == bool(args.donor):
            print(
                "ERROR: give either --classifications, for output from a classifier, or --donor, "
                "for a FASTA of the sequence you are looking for, but not both.",
                file=sys.stderr,
            )
            return 1
        try:
            _call(args, args.kraken)
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
    elif args.command == "raw-run":
        from .prepare import ToolMissing

        try:
            _run_raw_reads(args)
        except ToolMissing as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
    elif args.command == "run":
        import tempfile

        from .prepare import ToolMissing, prepare

        temporary = None
        if args.workdir:
            workdir = args.workdir
        else:
            temporary = tempfile.TemporaryDirectory(prefix="hgt-site-")
            workdir = temporary.name
        try:
            kraken = prepare(
                args.bam, args.kraken_db, workdir, args.reference, args.threads, args.kraken_arg
            )
            _call(args, [str(kraken)])
        except ToolMissing as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        finally:
            if temporary is not None:
                temporary.cleanup()
    elif args.command == "cohort":
        from .cohort import build, write_cohort, write_matrix

        try:
            rows, names = build(
                args.sites, args.names, args.window, args.common_fraction, args.include_failed
            )
            write_cohort(rows, args.output)
            if args.matrix:
                write_matrix(rows, names, args.matrix)
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        common = sum(1 for r in rows if "COMMON" in r["flags"])
        print(
            f"{len(rows)} positions across {len(names)} samples, {common} of them in most samples "
            f"-> {args.output}",
            file=sys.stderr,
        )
    elif args.command == "report":
        from .report import write_report

        try:
            count = write_report(args.sites, args.output)
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        print(f"Wrote HTML report for {count} candidate sites -> {args.output}", file=sys.stderr)
    elif args.command == "selftest":
        try:
            return _selftest()
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
    elif args.command == "simulate":
        from .simulate import SimConfig, simulate

        try:
            truth = simulate(args.output_prefix, SimConfig(seed=args.seed))
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
        print(
            f"Wrote {args.output_prefix}.sam, .kraken2.txt, .truth.bed and .host.fa ({len(truth)} insertions)",
            file=sys.stderr,
        )
    elif args.command == "doctor":
        from .diagnostics import doctor

        return doctor(raw_run=args.raw_run, kraken_db=args.kraken_db)
    elif args.command == "gui":
        from .gui import launch

        try:
            launch(args.port, args.no_browser)
        except (OSError, ValueError) as problem:
            print(f"ERROR: {problem}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())

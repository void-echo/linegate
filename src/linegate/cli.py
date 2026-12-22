"""Console entry point for linegate (with backward-compatible celltag alias)."""

import argparse
import json
import math
import shutil
import subprocess
import sys
import tarfile
import tempfile
from contextlib import ExitStack
from pathlib import Path
from threading import Lock
from zipfile import BadZipFile

from . import __version__
from .count import _competitive_bam_species, count_run, input_file
from .fmix import estimate
from .formats import Counts, atomic_output, load_alleles, normalize_assembly
from .qc import (
    DEFAULT_MARKERS,
    TRANSITION_SKEW_MIN_ALT,
    TRANSITION_SKEW_MIN_DEPTH,
    TRANSITION_SKEW_MIN_SITES,
    assess_transition_skew,
    assess_transition_skew_from_mask,
    load_species_markers,
    screen_fastq_files,
    screen_fastq_iter,
)
from .rangeproxy import cached_run
from .rebuild import rebuild_panel
from .reference import Reference, build_reference, read_mask, read_optional_mask
from .score import score_claim


def positive(value):
    n = int(value)
    if n < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return n


def assembly_arg(value):
    try:
        return normalize_assembly(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def parser():
    root = argparse.ArgumentParser(
        prog="linegate",
        description="Open-world single-reference identity verification for human cell line sequencing runs.",
    )
    root.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = root.add_subparsers(dest="command", required=True)

    count = sub.add_parser("count", help="count reads at human panel SNPs (GRCh37 or GRCh38)")
    source = count.add_mutually_exclusive_group(required=True)
    source.add_argument("--sra", metavar="ACC", help="public SRA run accession")
    source.add_argument("--fastq", nargs="+", metavar="FASTQ", help="one FASTQ or two mate FASTQs, optionally gzipped")
    source.add_argument("--bam", type=Path, help="local BAM aligned to the panel assembly")
    count.add_argument("--fasta", required=True, type=Path, help="reference genome FASTA")
    count.add_argument("--panel", required=True, type=Path, help="SNP panel_sites.npz")
    count.add_argument("--assembly", type=assembly_arg, default="GRCh37", help="genome assembly: GRCh37 or GRCh38 (default: GRCh37)")
    count.add_argument("--sites", type=Path, help="existing bcftools CHROM/POS targets (default: use panel coordinates)")
    count.add_argument("--index", type=Path, help="prebuilt minimap2 .mmi index (default: index FASTA in memory with -k 14 -w 5)")
    count.add_argument("--dna", action="store_true", help="use short-read genomic minimap2 preset (-ax sr -k 14 -w 5) for DNA/chromatin runs")
    count.add_argument("--spots", type=positive, default=2_000_000, help="SRA spot budget (default: 2000000)")
    count.add_argument("--segments", action="store_true", help="sample ten evenly spaced SRA spot windows")
    count.add_argument("--threads", "-t", type=positive, default=4, help="alignment threads (default: 4)")
    count.add_argument("--sample-id", help="stable run ID for seeded sampling (default: accession or input basename)")
    count.add_argument("--metrics", type=Path, help="write JSON with SRA archive and explicitly fetched RefSeq bytes")
    count.add_argument("--refseq-dir", type=Path, help="reuse local VDB RefSeq objects offline when decoding cSRA")
    count.add_argument("--species-markers", type=Path, help="optional custom 25-mer species marker NPZ")
    count.add_argument("--no-species-screen", action="store_true", help="skip fast human-vs-mouse k-mer screen")
    count.add_argument("-o", "--output", required=True, type=Path, help="output counts NPZ")

    build = sub.add_parser("build-ref", help="build a genotype matrix and strict homozygous masks")
    build.add_argument("--panel", required=True, type=Path, help="SNP panel_sites.npz")
    build.add_argument("--manifest", required=True, type=Path, help="TSV with id and counts columns")
    build.add_argument("--assembly", type=assembly_arg, default="GRCh37", help="genome assembly: GRCh37 or GRCh38")
    build.add_argument("-o", "--output", required=True, type=Path, help="output reference NPZ")

    rebuild = sub.add_parser("rebuild-panel", help="rebuild the extended cell-line reference")
    rebuild.add_argument("--birdseed-tar", help="local Birdseed tar.gz or URL (default: Broad archive)")
    rebuild.add_argument("--public-bundle", required=True, type=Path, help="public reference bundle directory")
    rebuild.add_argument("--preserve-benchmark-groups", action="store_true",
                         help="restore all frozen rows, IDs and donor groups")
    rebuild.add_argument("--threads", "-t", type=positive, default=1, help="Birdseed parsing workers")
    rebuild.add_argument("-o", "--output", required=True, type=Path, help="output reference NPZ")

    score = sub.add_parser("score", help="score the claimed identity against references")
    score.add_argument("--reference", "--ref", required=True, type=Path, help="reference matrix NPZ")
    score.add_argument("--alleles", type=Path, help="optional REF/ALT site alleles (NPZ, VCF/VCF.GZ, or TSV) for transition-skew diagnostics")
    score.add_argument("--compact", action="store_true", help="omit full per-reference score dictionary from JSON")

    mix = sub.add_parser("f", help="estimate the foreign fraction of reads at the claimed line's strict sites")
    mix.add_argument("--mask", "--reference", required=True, type=Path, help="strict mask NPZ or build-ref output")
    mix.add_argument("--panel", type=Path, help="original panel_sites.npz for masks without embedded key/af")
    mix.add_argument("--sample-id", help="override the run ID used for thinning and bootstrap seeds")

    skew = sub.add_parser("transition-skew", help="six-channel strand-folded transition asymmetry diagnostic (4sU/ADAR/CBE)")
    skew.add_argument("--reference", "--ref", "--mask", dest="reference", required=True, type=Path,
                      help="reference matrix or strict homozygous mask NPZ")
    skew.add_argument("--panel", type=Path, help="panel_sites.npz for standalone masks or embedded REF/ALT alleles")
    skew.add_argument("--alleles", type=Path, help="optional external REF/ALT site alleles (NPZ, VCF/VCF.GZ, or TSV)")
    skew.add_argument("--min-depth", type=positive, default=TRANSITION_SKEW_MIN_DEPTH,
                      help=f"minimum homozygous site depth (default: {TRANSITION_SKEW_MIN_DEPTH})")
    skew.add_argument("--min-alt", type=positive, default=TRANSITION_SKEW_MIN_ALT,
                      help=f"minimum non-claimed allele reads (default: {TRANSITION_SKEW_MIN_ALT})")
    skew.add_argument("--min-sites", type=positive, default=TRANSITION_SKEW_MIN_SITES,
                      help=f"minimum mismatch sites to evaluate skew warning (default: {TRANSITION_SKEW_MIN_SITES})")

    for cmd in (score, mix, skew):
        cmd.add_argument("--counts", required=True, type=Path, help="run counts NPZ")
        cmd.add_argument("--claim", required=True, help="claimed reference ID")
        cmd.add_argument("--assembly", type=assembly_arg, default="GRCh37", help="genome assembly: GRCh37 or GRCh38")
        cmd.add_argument("-o", "--output", type=Path, help="write JSON to this path (default: stdout)")

    sp = sub.add_parser("species", help="fast human-vs-mouse cross-species screen on FASTQ, SRA or competitive BAM")
    sp_src = sp.add_mutually_exclusive_group(required=True)
    sp_src.add_argument("--sra", metavar="ACC", help="public SRA run accession")
    sp_src.add_argument("--fastq", nargs="+", metavar="FASTQ", help="one or two FASTQ files")
    sp_src.add_argument("--bam", type=Path, help="competitive hs_/mm_ BAM or aligned BAM")
    sp.add_argument("--markers", type=Path, help="species 25-mer NPZ (default: packaged species_kmers25.npz)")
    sp.add_argument("--max-reads", type=positive, default=50_000, help="maximum reads to inspect (default: 50000)")
    sp.add_argument("-o", "--output", type=Path, help="write JSON to this path (default: stdout)")
    return root


def _run_species_cmd(args):
    marker_path = args.markers or (DEFAULT_MARKERS if DEFAULT_MARKERS.is_file() else None)
    if args.fastq:
        if marker_path is None:
            raise ValueError("species --fastq requires packaged species_kmers25.npz or --markers")
        files = [input_file(p) for p in args.fastq]
        return screen_fastq_files(files, load_species_markers(marker_path), max_reads=args.max_reads)
    if args.bam:
        bam = input_file(args.bam)
        if shutil.which("samtools") is None:
            raise ValueError("missing executable(s) on PATH: samtools")
        with tempfile.TemporaryDirectory() as work:
            comp = _competitive_bam_species(bam, Path(work))
            if comp is not None:
                return comp
            if marker_path is None:
                raise ValueError("BAM has no competitive mm_ contigs and no species k-mer markers were supplied")
            proc = subprocess.Popen(["samtools", "fastq", "-F", "0x900", str(bam)],
                                    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
            try:
                seqs = []
                for i, line in enumerate(proc.stdout):
                    if i % 4 == 1:
                        seqs.append(line.rstrip(b"\r\n"))
                        if len(seqs) >= args.max_reads:
                            break
            finally:
                proc.stdout.close()
                proc.kill()
                proc.wait()
            return screen_fastq_iter(seqs, load_species_markers(marker_path), max_reads=args.max_reads)
    # SRA mode
    if shutil.which("fastq-dump") is None:
        raise ValueError("missing executable(s) on PATH: fastq-dump (fastq-dump is part of the SRA Toolkit)")
    if marker_path is None:
        raise ValueError("species --sra requires packaged species_kmers25.npz or --markers")
    with ExitStack() as stack:
        url = stack.enter_context(cached_run(args.sra))
        proc = subprocess.Popen(["fastq-dump", "-X", str(args.max_reads), "--stdout", "--split-spot",
                                 "--skip-technical", "--minReadLen", "30", url],
                                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL)
        try:
            seqs = [line.rstrip(b"\r\n") for i, line in enumerate(proc.stdout) if i % 4 == 1]
        finally:
            proc.stdout.close()
            proc.kill()
            proc.wait()
    return screen_fastq_iter(seqs, load_species_markers(marker_path), max_reads=args.max_reads)


def _run_transition_skew_cmd(args):
    import numpy as np

    with np.load(args.reference, allow_pickle=False) as z:
        has_mask = f"idx|{args.claim}" in z.files and f"g|{args.claim}" in z.files
        has_matrix = "G" in z.files and "ids" in z.files

    if has_mask:
        panel, strict_mask = read_mask(args.reference, args.claim, args.panel, assembly=args.assembly)
        counts = Counts.read(args.counts, panel)
        alleles = load_alleles(args.alleles, panel, assembly=args.assembly) if args.alleles else (
            (panel.ref, panel.alt) if panel.ref is not None and panel.alt is not None else None
        )
        if alleles is None:
            raise ValueError("transition-skew requires REF/ALT alleles embedded in --reference/--panel or supplied via --alleles")
        ts = assess_transition_skew_from_mask(
            counts, strict_mask, alleles[0], alleles[1],
            min_depth=args.min_depth, min_alt=args.min_alt, min_mismatch_sites=args.min_sites,
        )
        site_source = "strict_homozygous_mask"
    elif has_matrix:
        ref = Reference.read(args.reference, assembly=args.assembly)
        panel = ref.panel
        if args.claim not in ref.usable:
            raise ValueError(f"claimed reference {args.claim!r} is not usable in {args.reference}")
        counts = Counts.read(args.counts, panel)
        alleles = load_alleles(args.alleles, panel, assembly=args.assembly) if args.alleles else (
            (panel.ref, panel.alt) if panel.ref is not None and panel.alt is not None else None
        )
        if alleles is None and args.panel is not None:
            alleles = load_alleles(args.panel, panel, assembly=args.assembly)
        if alleles is None:
            raise ValueError("transition-skew requires REF/ALT alleles embedded in --reference/--panel or supplied via --alleles")
        row_idx = ref.ids.index(args.claim)
        claimed_gt = np.asarray(ref.G[row_idx, counts.idx])
        ts = assess_transition_skew(
            counts.idx, counts.r, counts.a, claimed_gt, alleles[0], alleles[1],
            min_depth=args.min_depth, min_alt=args.min_alt, min_mismatch_sites=args.min_sites,
        )
        site_source = "reference_homozygous_genotypes"
    else:
        raise ValueError(f"no strict homozygous mask or genotype matrix found for reference {args.claim!r}")

    return {
        "sample_id": counts.sample_id,
        "claim": args.claim,
        "assembly": counts.assembly or panel.assembly,
        "site_source": site_source,
        **ts,
    }


def main(argv=None):
    root = parser()
    args = root.parse_args(argv)
    try:
        if args.command == "count":
            downloaded = 0
            lock = Lock()

            def save_metrics():
                with atomic_output(args.metrics, "w") as handle:
                    json.dump({"downloaded_bytes": downloaded}, handle)
                    handle.write("\n")

            def add_bytes(size):
                nonlocal downloaded
                with lock:
                    downloaded += size
                    save_metrics()

            if args.metrics and args.metrics.resolve() == args.output.resolve():
                raise ValueError("--metrics must use a different path from the counts output")
            if args.metrics:
                save_metrics()
            count_run(panel_path=args.panel, fasta=args.fasta, output=args.output, sra=args.sra,
                      fastq=args.fastq, bam=args.bam, sites=args.sites, index=args.index,
                      spots=args.spots, threads=args.threads, sample_id=args.sample_id,
                      sample_segments=args.segments, on_download=add_bytes if args.metrics else None,
                      refseq_dir=args.refseq_dir, assembly=args.assembly,
                      species_markers=args.species_markers,
                      enable_species_screen=not args.no_species_screen,
                      dna=args.dna)
            return 0
        if args.command == "build-ref":
            build_reference(args.panel, args.manifest, args.output, assembly=args.assembly)
            return 0
        if args.command == "rebuild-panel":
            rebuild_panel(args.public_bundle, args.output, args.birdseed_tar,
                          args.preserve_benchmark_groups, args.threads)
            return 0
        if args.command == "species":
            result = _run_species_cmd(args)
        elif args.command == "transition-skew":
            result = _run_transition_skew_cmd(args)
        elif args.command == "score":
            ref = Reference.read(args.reference, assembly=args.assembly)
            counts = Counts.read(args.counts, ref.panel)
            alleles = load_alleles(args.alleles, ref.panel, assembly=args.assembly) if args.alleles else None
            has_alleles = alleles is not None or (ref.panel.ref is not None and ref.panel.alt is not None)
            strict_mask = read_optional_mask(args.reference, args.claim, ref.panel) if (has_alleles and args.claim in ref.usable) else None
            result = score_claim(counts, ref, args.claim, include_scores=not args.compact,
                                 alleles=alleles, strict_mask=strict_mask)
        else:
            panel, mask = read_mask(args.mask, args.claim, args.panel, assembly=args.assembly)
            result = estimate(Counts.read(args.counts, panel), panel, mask, args.claim, args.sample_id)
            result = {k: None if isinstance(v, float) and math.isnan(v) else v for k, v in result.items()}
            result.setdefault("pi_hat", None)
        content = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.output:
            with atomic_output(args.output, "w") as handle:
                handle.write(content)
        else:
            sys.stdout.write(content)
    except (OSError, ValueError, KeyError, RuntimeError, BadZipFile, tarfile.TarError) as error:
        root.exit(1, f"linegate {args.command}: {error}\n")
    return 0

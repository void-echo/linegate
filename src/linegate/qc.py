"""Built-in quality-control guards for linegate:
1. Reference-bias / variant-depleted archive artifact guard (low_het_archive_flag),
   separating genuine near-haploid / extreme-LOH human cell lines (which retain ~15-35%
   homozygous ALT sites) from reference-allele capture bias or variant-stripped archives
   (such as short single-end runs mapped with long seeds, where both het and hom-ALT
   collapse simultaneously).
2. Fast human-vs-mouse cross-species screen (mouse_fraction / species_flag), supporting both
   competitive alignment contig tallies (hs_*/mm_*) and a compact 2-bit 25-mer housekeeping
   transcriptome lookup table.
3. Six-channel strand-folded homozygous transition-skew diagnostic (assess_transition_skew),
   quantifying |S_skew| = |share(A>G/T>C) - share(C>T/G>A)| at homozygous claimed-line sites
   to warn against unilateral base-conversion artifacts (4sU/SLAM-seq, ADAR, APOBEC/CBE,
   bisulfite) rather than germline cross-cell-line replacements.
"""

import gzip
from pathlib import Path

import numpy as np

from .formats import BASE_TO_CODE, encode_bases

# Common-SNP window and calibrated thresholds separating reference-bias artifacts
# from genuine near-haploid or extreme-LOH cell lines.
COMMON_AF_LO = 0.20
COMMON_AF_HI = 0.80
MIN_DEPTH_QC = 4
MIN_COMMON_SITES = 50
LOW_HET_THRESHOLD = 0.04
LOW_HOM_ALT_THRESHOLD = 0.03
LOW_ALT_READ_THRESHOLD = 0.05
NEAR_HAPLOID_HET_THRESHOLD = 0.03

# Calibrated competitive/k-mer species thresholds.
MOUSE_MIX_THRESHOLD = 0.05
MOUSE_PURE_THRESHOLD = 0.50
MIN_SPECIES_HITS = 50

# Six-channel strand-folded homozygous substitution spectrum (transition-skew diagnostic).
COMP_BASE = {"A": "T", "T": "A", "C": "G", "G": "C"}
SUB_CHANNELS = ("A>G", "C>T", "A>C", "A>T", "C>A", "C>G")
CHANNEL_TO_INDEX = {channel: i for i, channel in enumerate(SUB_CHANNELS)}
TRANSITION_SKEW_MIN_DEPTH = 4
TRANSITION_SKEW_MIN_ALT = 2
TRANSITION_SKEW_MIN_SITES = 50
TRANSITION_SKEW_MIN_DOMINANT_SHARE = 0.62
TRANSITION_SKEW_MIN_ASYMMETRY = 0.35

KMER_K = 25
DEFAULT_MARKERS = Path(__file__).resolve().parent / "data" / "species_kmers25.npz"


def fold_substitution(ref_base, alt_base):
    """Fold any single-base DNA substitution into its six canonical strand-folded channels."""
    r = str(ref_base).upper()
    a = str(alt_base).upper()
    if r not in COMP_BASE or a not in COMP_BASE or r == a:
        return None
    if r in ("T", "G"):
        r, a = COMP_BASE[r], COMP_BASE[a]
    return f"{r}>{a}"


_PAIR_TO_CHANNEL = np.full((4, 4), -1, dtype=np.int8)
for _b1, _i1 in BASE_TO_CODE.items():
    for _b2, _i2 in BASE_TO_CODE.items():
        if _b1 != _b2:
            _PAIR_TO_CHANNEL[_i1, _i2] = CHANNEL_TO_INDEX[fold_substitution(_b1, _b2)]


def assess_transition_skew(
    idx,
    r,
    a,
    claimed_gt,
    ref_bases,
    alt_bases,
    *,
    min_depth=TRANSITION_SKEW_MIN_DEPTH,
    min_alt=TRANSITION_SKEW_MIN_ALT,
    min_mismatch_sites=TRANSITION_SKEW_MIN_SITES,
):
    """Compute six-channel strand-folded transition asymmetry at homozygous claimed-line sites.

    Tallies non-claimed mismatch sites with depth >= `min_depth` and foreign allele reads >= `min_alt`
    at claimed homozygous sites (gt == 0: REF->ALT; gt == 2: ALT->REF). Evaluates
    |S_skew| = |share(A>G/T>C) - share(C>T/G>A)| and flags unilateral base-conversion skew
    when n_mismatch_sites >= `min_mismatch_sites`, max(A>G/T>C, C>T/G>A) >= 0.62, and normalized
    transition asymmetry >= 0.35.
    """
    idx = np.asarray(idx, dtype=np.int64)
    r = np.asarray(r, dtype=np.int64)
    a = np.asarray(a, dtype=np.int64)
    claimed_gt = np.asarray(claimed_gt, dtype=np.int8)
    ref_codes = encode_bases(ref_bases, "ref", allow_missing=True)
    alt_codes = encode_bases(alt_bases, "alt", allow_missing=True)

    d = r + a
    if len(idx):
        rb = ref_codes[idx]
        ab = alt_codes[idx]
        valid = (rb >= 0) & (ab >= 0) & (rb != ab)
        m0 = valid & (claimed_gt == 0) & (d >= min_depth) & (a >= min_alt)
        m2 = valid & (claimed_gt == 2) & (d >= min_depth) & (r >= min_alt)
        c6 = np.bincount(_PAIR_TO_CHANNEL[rb[m0], ab[m0]], minlength=6) + np.bincount(
            _PAIR_TO_CHANNEL[ab[m2], rb[m2]], minlength=6
        )
    else:
        c6 = np.zeros(6, dtype=np.int64)

    tot = int(c6.sum())
    channel_counts = {channel: int(c6[i]) for i, channel in enumerate(SUB_CHANNELS)}
    if tot == 0:
        return {
            "n_mismatch_sites": 0,
            "channel_counts": channel_counts,
            "ag_tc_share": 0.0,
            "ct_ga_share": 0.0,
            "ac_tg_share": 0.0,
            "at_ta_share": 0.0,
            "ca_gt_share": 0.0,
            "cg_gc_share": 0.0,
            "ti_tv_ratio": None,
            "transition_skew_signed": None,
            "transition_skew_abs": None,
            "transition_asymmetry": None,
            "dominant_transition_channel": None,
            "base_conversion_warning": False,
            "transition_skew_status": "insufficient_sites",
            "base_conversion_note": None,
        }

    shares = c6.astype(np.float64) / tot
    ag_share = float(shares[0])
    ct_share = float(shares[1])
    ti = int(c6[0] + c6[1])
    tv = int(tot - ti)
    ti_tv = float(ti / max(tv, 1))
    s_skew_signed = float(ag_share - ct_share)
    s_skew_abs = float(abs(s_skew_signed))
    ti_asym = float(s_skew_abs / max(ag_share + ct_share, 1e-6))
    dominant = "A>G/T>C" if ag_share >= ct_share else "C>T/G>A"

    if tot < min_mismatch_sites:
        warning = False
        status = "insufficient_sites"
        note = None
    elif max(ag_share, ct_share) >= TRANSITION_SKEW_MIN_DOMINANT_SHARE and ti_asym >= TRANSITION_SKEW_MIN_ASYMMETRY:
        warning = True
        status = "base_conversion_skew_warning"
        if dominant == "A>G/T>C":
            note = (
                "Extreme unilateral A>G/T>C transition skew at homozygous sites "
                "(consistent with 4sU/SLAM-seq or ADAR RNA editing rather than cross-line replacement)"
            )
        else:
            note = (
                "Extreme unilateral C>T/G>A transition skew at homozygous sites "
                "(consistent with APOBEC/CBE base editing or bisulfite conversion rather than cross-line replacement)"
            )
    else:
        warning = False
        status = "ok"
        note = None

    return {
        "n_mismatch_sites": tot,
        "channel_counts": channel_counts,
        "ag_tc_share": ag_share,
        "ct_ga_share": ct_share,
        "ac_tg_share": float(shares[2]),
        "at_ta_share": float(shares[3]),
        "ca_gt_share": float(shares[4]),
        "cg_gc_share": float(shares[5]),
        "ti_tv_ratio": ti_tv,
        "transition_skew_signed": s_skew_signed,
        "transition_skew_abs": s_skew_abs,
        "transition_asymmetry": ti_asym,
        "dominant_transition_channel": dominant,
        "base_conversion_warning": warning,
        "transition_skew_status": status,
        "base_conversion_note": note,
    }


def assess_transition_skew_from_mask(counts, strict_mask, ref_bases, alt_bases, **kwargs):
    """Evaluate six-channel transition skew restricted to a claimed line's strict homozygous mask."""
    midx, mg = strict_mask
    idx = np.asarray(counts.idx, dtype=np.int64)
    r = np.asarray(counts.r, dtype=np.int64)
    a = np.asarray(counts.a, dtype=np.int64)
    order = np.argsort(idx, kind="stable")
    idx, r, a = idx[order], r[order], a[order]
    com, ir, im = np.intersect1d(idx, midx, assume_unique=False, return_indices=True)
    return assess_transition_skew(com, r[ir], a[ir], mg[im], ref_bases, alt_bases, **kwargs)


def assess_het_qc(idx, r, a, af):
    """Evaluate apparent heterozygosity and reference-allele bias on covered common SNPs."""
    idx = np.asarray(idx, dtype=np.int64)
    r = np.asarray(r, dtype=np.int64)
    a = np.asarray(a, dtype=np.int64)
    d = r + a
    site_af = af[idx]
    common = (site_af >= COMMON_AF_LO) & (site_af <= COMMON_AF_HI) & (d >= 1)
    n_common_cov = int(common.sum())
    alt_read_frac = float(a[common].sum() / d[common].sum()) if n_common_cov > 0 else None

    c4 = common & (d >= MIN_DEPTH_QC)
    n_c4 = int(c4.sum())
    if n_c4 == 0:
        return {
            "n_common_d4": 0,
            "apparent_het_rate": None,
            "apparent_hom_alt_rate": None,
            "alt_read_fraction": alt_read_frac,
            "low_het_archive_flag": False,
            "het_qc_status": "insufficient_sites",
        }

    het_rate = float(((r[c4] >= 2) & (a[c4] >= 2)).sum() / n_c4)
    hom_alt_rate = float((r[c4] == 0).sum() / n_c4)
    if n_c4 < MIN_COMMON_SITES:
        flag = False
        status = "insufficient_sites"
    elif het_rate < LOW_HET_THRESHOLD and (
        hom_alt_rate < LOW_HOM_ALT_THRESHOLD
        or (alt_read_frac is not None and alt_read_frac < LOW_ALT_READ_THRESHOLD)
    ):
        flag = True
        status = "low_het_reference_bias_artifact"
    elif het_rate < NEAR_HAPLOID_HET_THRESHOLD:
        flag = False
        status = "near_haploid_or_extreme_loh"
    else:
        flag = False
        status = "ok"

    return {
        "n_common_d4": n_c4,
        "apparent_het_rate": het_rate,
        "apparent_hom_alt_rate": hom_alt_rate,
        "alt_read_fraction": alt_read_frac,
        "low_het_archive_flag": flag,
        "het_qc_status": status,
    }


def classify_species(n_human, n_mouse, min_hits=MIN_SPECIES_HITS):
    """Classify species composition from informative human and mouse read/k-mer counts."""
    n_human = int(n_human)
    n_mouse = int(n_mouse)
    total = n_human + n_mouse
    if total == 0:
        return {"n_human_markers": 0, "n_mouse_markers": 0, "mouse_fraction": None, "species_flag": "undeterminable"}
    frac = float(n_mouse / total)
    if total < min_hits:
        flag = "undeterminable"
    elif frac >= MOUSE_PURE_THRESHOLD:
        flag = "mouse"
    elif frac >= MOUSE_MIX_THRESHOLD:
        flag = "human_mouse_mixture"
    else:
        flag = "human"
    return {
        "n_human_markers": n_human,
        "n_mouse_markers": n_mouse,
        "mouse_fraction": frac,
        "species_flag": flag,
    }


_BASE_LUT = np.full(256, -1, dtype=np.int8)
_BASE_LUT[ord("A")] = _BASE_LUT[ord("a")] = 0
_BASE_LUT[ord("C")] = _BASE_LUT[ord("c")] = 1
_BASE_LUT[ord("G")] = _BASE_LUT[ord("g")] = 2
_BASE_LUT[ord("T")] = _BASE_LUT[ord("t")] = 3


def canonical_kmers_from_seq(seq_bytes, k=KMER_K):
    """Extract canonical 2-bit encoded k-mers from an ASCII nucleotide byte string."""
    arr = _BASE_LUT[np.frombuffer(seq_bytes, dtype=np.uint8)]
    n = len(arr)
    if n < k:
        return np.empty(0, dtype=np.uint64)
    valid = arr >= 0
    u = np.maximum(arr, 0).astype(np.uint64)
    rc = (3 - u).astype(np.uint64)
    mask = (np.uint64(1) << np.uint64(2 * k)) - np.uint64(1)
    fwd = np.zeros(n - k + 1, dtype=np.uint64)
    rev = np.zeros(n - k + 1, dtype=np.uint64)
    ok = np.ones(n - k + 1, dtype=bool)
    for offset in range(k):
        sl = slice(offset, offset + n - k + 1)
        ok &= valid[sl]
        fwd = ((fwd << np.uint64(2)) | u[sl]) & mask
        rev |= rc[sl] << np.uint64(2 * offset)
    canon = np.minimum(fwd, rev)
    return canon[ok]


def load_species_markers(marker_path=None):
    """Load sorted canonical 25-mer arrays (human_kmers, mouse_kmers) if available."""
    path = Path(marker_path) if marker_path is not None else DEFAULT_MARKERS
    if not path.is_file():
        return None
    with np.load(path, allow_pickle=False) as z:
        hk = np.asarray(z["human_kmers"], dtype=np.uint64)
        mk = np.asarray(z["mouse_kmers"], dtype=np.uint64)
        k = int(z["k"].item()) if "k" in z.files else KMER_K
    return hk, mk, k


def screen_fastq_iter(seq_iter, markers, max_reads=50_000):
    """Count reads hitting disjoint human-specific vs mouse-specific canonical k-mers."""
    hk, mk, k = markers
    n_human = 0
    n_mouse = 0
    n_seen = 0
    chunks = []
    for seq in seq_iter:
        if n_seen >= max_reads:
            break
        s = seq.strip()
        if len(s) >= k:
            chunks.append(s)
        n_seen += 1
        if len(chunks) >= 4000:
            h, m = _score_read_batch(chunks, hk, mk, k)
            n_human += h
            n_mouse += m
            chunks.clear()
    if chunks:
        h, m = _score_read_batch(chunks, hk, mk, k)
        n_human += h
        n_mouse += m
    return classify_species(n_human, n_mouse)


def _score_read_batch(seqs, hk, mk, k):
    """Vectorized per-read classification over a list of byte sequences."""
    sep = b"N"
    joined = sep.join(seqs)
    arr = _BASE_LUT[np.frombuffer(joined, dtype=np.uint8)]
    n = len(arr)
    if n < k:
        return 0, 0
    read_id = np.empty(len(joined), dtype=np.int32)
    pos = 0
    for i, s in enumerate(seqs):
        ln = len(s)
        read_id[pos:pos + ln] = i
        pos += ln
        if i + 1 < len(seqs):
            read_id[pos] = -1
            pos += 1
    valid = arr >= 0
    u = np.maximum(arr, 0).astype(np.uint64)
    rc = (3 - u).astype(np.uint64)
    mask = (np.uint64(1) << np.uint64(2 * k)) - np.uint64(1)
    m_len = n - k + 1
    fwd = np.zeros(m_len, dtype=np.uint64)
    rev = np.zeros(m_len, dtype=np.uint64)
    ok = np.ones(m_len, dtype=bool)
    for offset in range(k):
        sl = slice(offset, offset + m_len)
        ok &= valid[sl]
        fwd = ((fwd << np.uint64(2)) | u[sl]) & mask
        rev |= rc[sl] << np.uint64(2 * offset)
    if not np.any(ok):
        return 0, 0
    canon = np.minimum(fwd[ok], rev[ok])
    rids = read_id[:m_len][ok]

    h_pos = np.searchsorted(hk, canon)
    h_hit = (h_pos < len(hk)) & (hk[np.minimum(h_pos, max(0, len(hk) - 1))] == canon) if len(hk) else np.zeros(len(canon), bool)
    m_pos = np.searchsorted(mk, canon)
    m_hit = (m_pos < len(mk)) & (mk[np.minimum(m_pos, max(0, len(mk) - 1))] == canon) if len(mk) else np.zeros(len(canon), bool)

    n_reads = len(seqs)
    h_per = np.bincount(rids[h_hit], minlength=n_reads) if np.any(h_hit) else np.zeros(n_reads, int)
    m_per = np.bincount(rids[m_hit], minlength=n_reads) if np.any(m_hit) else np.zeros(n_reads, int)
    return int((h_per > m_per).sum()), int((m_per > h_per).sum())


def iter_fastq_sequences(path, max_reads=50_000):
    """Yield raw sequence lines (bytes) from plain or gzipped FASTQ."""
    path = Path(path)
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rb") as handle:
        for i, line in enumerate(handle):
            if i % 4 == 1:
                yield line.rstrip(b"\r\n")
                if (i // 4) + 1 >= max_reads:
                    break


def screen_fastq_files(paths, markers, max_reads=50_000):
    """Screen one or two FASTQ files with canonical species k-mers."""
    per_file = max(1, max_reads // max(1, len(paths)))
    h_tot, m_tot = 0, 0
    for p in paths:
        res = screen_fastq_iter(iter_fastq_sequences(p, max_reads=per_file), markers, max_reads=per_file)
        h_tot += res["n_human_markers"]
        m_tot += res["n_mouse_markers"]
    return classify_species(h_tot, m_tot)


def _tee_species_stream(out_json, marker_path, max_reads=50_000):
    """Pass-through FASTQ stdin->stdout while screening the first max_reads records."""
    import json
    import sys
    from .formats import atomic_output

    markers = load_species_markers(marker_path)
    seqs = []
    stdin = sys.stdin.buffer
    stdout = sys.stdout.buffer
    line_no = 0
    try:
        for line in stdin:
            if line_no % 4 == 1 and len(seqs) < max_reads:
                seqs.append(line.rstrip(b"\r\n"))
            line_no += 1
            stdout.write(line)
        stdout.flush()
    except BrokenPipeError:
        pass
    res = screen_fastq_iter(seqs, markers, max_reads=max_reads) if markers is not None else classify_species(0, 0)
    with atomic_output(out_json, "w") as handle:
        json.dump(res, handle)
        handle.write("\n")


def _main(argv=None):
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("--tee-species", required=True, type=Path)
    ap.add_argument("--markers", required=True, type=Path)
    ap.add_argument("--max-reads", type=int, default=50_000)
    ns = ap.parse_args(argv)
    _tee_species_stream(ns.tee_species, ns.markers, ns.max_reads)


if __name__ == "__main__":
    _main()

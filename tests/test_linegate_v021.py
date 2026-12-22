"""Tests for linegate v0.2.1: package/CLI branding, celltag alias compatibility,
--dna genomic preset, --refseq-dir offline mode, transition-skew diagnostics, and offline demo fixtures.
"""

import gzip
import json
import subprocess
import sys
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pytest

import celltag
import linegate
from celltag import count as celltag_count, fmix as celltag_fmix, qc as celltag_qc, score as celltag_score
from linegate import count as count_mod, fmix, qc, score
from linegate.cli import main
from linegate.formats import Panel, load_alleles, save_npz
from linegate.qc import COMP_BASE, SUB_CHANNELS, assess_transition_skew, fold_substitution

DEMO_DIR = Path(__file__).with_name("fixtures") / "demo"


def test_package_version_and_celltag_backward_compatibility():
    assert linegate.__version__ == "0.2.1"
    assert celltag.__version__ == linegate.__version__
    assert celltag_score is score
    assert celltag_fmix is fmix
    assert celltag_count is count_mod
    assert celltag_qc is qc


def test_cli_version_and_module_entry_points():
    for module in ("linegate", "celltag"):
        proc = subprocess.run(
            [sys.executable, "-m", module, "--version"],
            capture_output=True,
            text=True,
            check=True,
        )
        assert f"linegate {linegate.__version__}" in proc.stdout


@pytest.mark.parametrize("use_index", [False, True])
def test_count_dna_preset_uses_sr_and_short_seeds_for_fasta(tmp_path, monkeypatch, use_index):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nACGTACGT\n", encoding="ascii")
    Path(f"{fasta}.fai").write_text("chr1\t8\t6\t8\t9\n", encoding="ascii")
    fq = tmp_path / "chip.fq"
    fq.write_text("@r1\nACGT\n+\n!!!!\n", encoding="ascii")
    mmi = tmp_path / "ref_dna.mmi"
    mmi.write_bytes(b"MMI\x02")
    panel_path = tmp_path / "panel.npz"
    save_npz(panel_path, key=(1 << 29) + np.array([2], dtype=np.int64), af=np.array([0.5]))

    seen = []

    def fake_pipeline(commands, work, consume=None):
        seen.append(commands)
        if consume is not None:
            return consume([b"chr1\t2\t6,2\n"])
        return None

    monkeypatch.setattr(count_mod, "require_tools", lambda *args, **kwargs: None)
    monkeypatch.setattr(count_mod, "pipeline", fake_pipeline)
    out = tmp_path / "dna_counts.npz"
    argv = [
        "count",
        "--fastq", str(fq),
        "--fasta", str(fasta),
        "--panel", str(panel_path),
        "--dna",
        "--threads", "2",
        "--no-species-screen",
        "-o", str(out),
    ]
    if use_index:
        argv.extend(["--index", str(mmi)])
    assert main(argv) == 0
    mm2_cmd = seen[0][0]
    if use_index:
        assert mm2_cmd == ["minimap2", "-ax", "sr", "-t", "2", "--secondary=no", mmi.resolve(), fq.resolve()]
    else:
        assert mm2_cmd == [
            "minimap2", "-ax", "sr", "-k", "14", "-w", "5", "-t", "2", "--secondary=no",
            fasta.resolve(), fq.resolve(),
        ]


def test_count_sra_refseq_dir_offline_configuration(tmp_path, monkeypatch):
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nACGTACGT\n", encoding="ascii")
    Path(f"{fasta}.fai").write_text("chr1\t8\t6\t8\t9\n", encoding="ascii")
    panel_path = tmp_path / "panel.npz"
    save_npz(panel_path, key=(1 << 29) + np.array([2], dtype=np.int64), af=np.array([0.5]))
    refseq_dir = tmp_path / "local_refseq"
    refseq_dir.mkdir()
    local_ref = refseq_dir / "NC_000001.10"
    local_ref.write_bytes(b"vdb_refseq_blob")

    observed = {}

    @contextmanager
    def fake_cached_run(acc, **kwargs):
        yield f"http://127.0.0.1:9999/{acc}.sra"

    def fake_pipeline(commands, work, consume=None):
        if consume is None:
            mkfg = work / "user-settings.mkfg"
            observed["mkfg_exists"] = mkfg.is_file()
            observed["mkfg_text"] = mkfg.read_text() if mkfg.is_file() else ""
            observed["linked_ref"] = (work / "sra-repo" / "refseq" / "NC_000001.10").resolve()
            observed["commands"] = commands
            return None
        return consume([b"chr1\t2\t5,0\n"])

    monkeypatch.setattr(count_mod, "require_tools", lambda *args, **kwargs: None)
    monkeypatch.setattr(count_mod, "cached_run", fake_cached_run)
    monkeypatch.setattr(count_mod, "pipeline", fake_pipeline)
    out = tmp_path / "sra_offline.npz"
    assert main([
        "count", "--sra", "SRR123456", "--fasta", str(fasta), "--panel", str(panel_path),
        "--refseq-dir", str(refseq_dir), "--no-species-screen", "--dna", "-o", str(out),
    ]) == 0
    assert observed["mkfg_exists"] is True
    assert "sra-repo" in observed["mkfg_text"]
    assert observed["linked_ref"] == local_ref.resolve()
    assert observed["commands"][1][0:3] == ["minimap2", "-ax", "sr"]


def test_strand_folding_symmetry_all_twelve_substitutions():
    for b1 in "ACGT":
        for b2 in "ACGT":
            if b1 == b2:
                assert fold_substitution(b1, b2) is None
            else:
                f1 = fold_substitution(b1, b2)
                f2 = fold_substitution(COMP_BASE[b1], COMP_BASE[b2])
                assert f1 in SUB_CHANNELS
                assert f1 == f2
    assert fold_substitution("A", "G") == "A>G"
    assert fold_substitution("T", "C") == "A>G"
    assert fold_substitution("C", "T") == "C>T"
    assert fold_substitution("G", "A") == "C>T"


def test_transition_skew_distinguishes_germline_swap_from_4su_adar_and_cbe():
    rng = np.random.default_rng(20261223)
    n = 600
    idx = np.arange(n, dtype=np.int64)
    # 100 sites per canonical channel with REF->ALT when gt == 0 and ALT->REF when gt == 2
    pair_list = [("A", "G"), ("T", "C"), ("C", "T"), ("G", "A"), ("A", "C"), ("A", "T"), ("C", "A"), ("C", "G")]
    ref_b = np.array([pair_list[i % len(pair_list)][0] for i in range(n)], dtype="U1")
    alt_b = np.array([pair_list[i % len(pair_list)][1] for i in range(n)], dtype="U1")
    gt = np.zeros(n, dtype=np.int8)

    # 1. Symmetric germline swap (~36% A>G/T>C, ~40% C>T/G>A, ~24% transversions)
    r_swap = np.full(n, 2, dtype=np.int64)
    a_swap = np.zeros(n, dtype=np.int64)
    # Trigger mismatches at 36 A>G/T>C, 40 C>T/G>A, 24 transversions
    ag_idx = np.where((ref_b == "A") & (alt_b == "G") | (ref_b == "T") & (alt_b == "C"))[0][:36]
    ct_idx = np.where((ref_b == "C") & (alt_b == "T") | (ref_b == "G") & (alt_b == "A"))[0][:40]
    tv_idx = np.where(~np.isin(np.arange(n), np.r_[ag_idx, ct_idx]) & ~(((ref_b == "A") & (alt_b == "G")) | ((ref_b == "T") & (alt_b == "C")) | ((ref_b == "C") & (alt_b == "T")) | ((ref_b == "G") & (alt_b == "A"))))[0][:24]
    sel_swap = np.r_[ag_idx, ct_idx, tv_idx]
    a_swap[sel_swap] = 8
    ts_swap = assess_transition_skew(idx, r_swap, a_swap, gt, ref_b, alt_b)
    assert ts_swap["n_mismatch_sites"] == 100
    assert ts_swap["base_conversion_warning"] is False
    assert ts_swap["transition_skew_status"] == "ok"
    assert ts_swap["transition_skew_abs"] == pytest.approx(0.04)

    # 2. 4sU / ADAR unilateral A>G/T>C skew (95% A>G/T>C, 3% C>T/G>A, 2% transversions)
    a_ag = np.zeros(n, dtype=np.int64)
    a_ag[np.where(((ref_b == "A") & (alt_b == "G")) | ((ref_b == "T") & (alt_b == "C")))[0][:95]] = 5
    a_ag[ct_idx[:3]] = 5
    a_ag[tv_idx[:2]] = 5
    ts_ag = assess_transition_skew(idx, np.full(n, 10), a_ag, gt, ref_b, alt_b)
    assert ts_ag["n_mismatch_sites"] == 100
    assert ts_ag["base_conversion_warning"] is True
    assert ts_ag["transition_skew_status"] == "base_conversion_skew_warning"
    assert ts_ag["dominant_transition_channel"] == "A>G/T>C"
    assert ts_ag["transition_skew_abs"] == pytest.approx(0.92)
    assert ts_ag["base_conversion_note"] is not None

    # 3. APOBEC / CBE unilateral C>T/G>A skew (94% C>T/G>A, 4% A>G/T>C, 2% transversions)
    a_ct = np.zeros(n, dtype=np.int64)
    a_ct[np.where(((ref_b == "C") & (alt_b == "T")) | ((ref_b == "G") & (alt_b == "A")))[0][:94]] = 5
    a_ct[ag_idx[:4]] = 5
    a_ct[tv_idx[:2]] = 5
    ts_ct = assess_transition_skew(idx, np.full(n, 10), a_ct, gt, ref_b, alt_b)
    assert ts_ct["base_conversion_warning"] is True
    assert ts_ct["dominant_transition_channel"] == "C>T/G>A"
    assert ts_ct["transition_skew_signed"] == pytest.approx(-0.90)

    # 4. Below minimum mismatch site threshold (<50 sites)
    a_few = np.zeros(n, dtype=np.int64)
    a_few[ag_idx[:20]] = 5
    ts_few = assess_transition_skew(idx, np.full(n, 10), a_few, gt, ref_b, alt_b)
    assert ts_few["n_mismatch_sites"] == 20
    assert ts_few["base_conversion_warning"] is False
    assert ts_few["transition_skew_status"] == "insufficient_sites"


def test_load_alleles_npz_tsv_and_vcf_gz(tmp_path):
    key = (1 << 29) + np.array([100, 200, 300, 400], dtype=np.int64)
    panel = Panel(key, np.full(4, 0.4, dtype=np.float32))

    # NPZ
    al_npz = tmp_path / "alleles.npz"
    save_npz(al_npz, ref=np.array(["A", "C", "G", "T"]), alt=np.array(["G", "T", "A", "C"]), panel_id=panel.identifier)
    r1, a1 = load_alleles(al_npz, panel)
    np.testing.assert_array_equal(r1, [0, 1, 2, 3])
    np.testing.assert_array_equal(a1, [2, 3, 0, 1])

    # TSV by idx
    al_tsv = tmp_path / "alleles.tsv"
    al_tsv.write_text("idx\tref\talt\n0\tA\tG\n2\tG\tA\n", encoding="utf-8")
    r2, a2 = load_alleles(al_tsv, panel)
    np.testing.assert_array_equal(r2, [0, -1, 2, -1])
    np.testing.assert_array_equal(a2, [2, -1, 0, -1])

    # VCF.GZ by CHROM/POS
    al_vcf = tmp_path / "sites.vcf.gz"
    with gzip.open(al_vcf, "wt", encoding="utf-8") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        fh.write("chr1\t100\t.\tA\tG\t.\tPASS\t.\n")
        fh.write("chr1\t300\t.\tG\tA\t.\tPASS\t.\n")
        fh.write("chr1\t999\t.\tC\tT\t.\tPASS\t.\n")
    r3, a3 = load_alleles(al_vcf, panel)
    np.testing.assert_array_equal(r3, [0, -1, 2, -1])
    np.testing.assert_array_equal(a3, [2, -1, 0, -1])


def test_offline_demo_fixtures_end_to_end(capsys):
    ref = DEMO_DIR / "demo_reference.npz"

    # 1. Authentic match
    assert main(["score", "--counts", str(DEMO_DIR / "demo_match.npz"), "--reference", str(ref), "--claim", "DEMO_A", "--compact"]) == 0
    s_match = json.loads(capsys.readouterr().out)
    assert s_match["call"] == "consistent"
    assert s_match["n_claimed"] == 3200
    assert s_match["llr_claimed"] > 1000
    assert s_match["base_conversion_warning"] is False
    assert s_match["species_flag"] == "human"

    # 2. 30% mixture
    assert main(["f", "--counts", str(DEMO_DIR / "demo_mixture.npz"), "--reference", str(ref), "--claim", "DEMO_A"]) == 0
    f_mix = json.loads(capsys.readouterr().out)
    assert f_mix["f_class"] == "mixture"
    assert 0.20 <= f_mix["f_hat"] <= 0.40
    assert f_mix["det"] is True

    # 3. Complete replacement (germline swap -> no base-conversion skew warning)
    assert main(["score", "--counts", str(DEMO_DIR / "demo_swap.npz"), "--reference", str(ref), "--claim", "DEMO_A", "--compact"]) == 0
    s_swap = json.loads(capsys.readouterr().out)
    assert s_swap["call"] == "rejected"
    assert s_swap["identity_ref"] == "DEMO_B"
    assert s_swap["base_conversion_warning"] is False
    assert s_swap["transition_skew_abs"] < 0.20

    assert main(["f", "--counts", str(DEMO_DIR / "demo_swap.npz"), "--reference", str(ref), "--claim", "DEMO_A"]) == 0
    f_swap = json.loads(capsys.readouterr().out)
    assert f_swap["f_class"] == "replacement"
    assert f_swap["f_hat"] >= 0.90

    # 4. Extreme unilateral A>G/T>C skew (4sU/ADAR warning)
    assert main(["transition-skew", "--counts", str(DEMO_DIR / "demo_4su_skew.npz"), "--reference", str(ref), "--claim", "DEMO_A"]) == 0
    ts_4su = json.loads(capsys.readouterr().out)
    assert ts_4su["base_conversion_warning"] is True
    assert ts_4su["dominant_transition_channel"] == "A>G/T>C"
    assert ts_4su["transition_skew_abs"] > 0.90
    assert ts_4su["site_source"] == "strict_homozygous_mask"

    # 5. Species k-mer screen on synthetic human FASTQ using packaged markers
    assert main(["species", "--fastq", str(DEMO_DIR / "demo_reads.fq.gz")]) == 0
    sp = json.loads(capsys.readouterr().out)
    assert sp["species_flag"] == "human"
    assert sp["n_human_markers"] >= 150
    assert sp["mouse_fraction"] < 0.05

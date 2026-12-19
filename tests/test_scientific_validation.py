import gzip
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from collections import Counter

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tests.sandbox import TEST_DATA_ROOT  # noqa: E402

from dash import dcc, dash_table  # noqa: E402

from layouts.metrics_functions import parse_svbenchmark_report_text  # noqa: E402
from layouts.svbenchmark_functions import (  # noqa: E402
    build_svbenchmark_comparison_outputs,
    parse_svbenchmark_distances,
    resolve_svbenchmark_env_and_cmd,
    run_svbenchmark_pipeline,
)

HG38_FASTA = os.environ.get(
    "SV_EVIZ_TEST_FASTA", os.path.join(REPO_ROOT, "uploaded_files", "reference_files", "hg38.p12.fa")
)
EX_ROOT = os.path.join(REPO_ROOT, "example_data")
HG002_TRUTH = os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG002-T2TQ100-V1.0_stvar.vcf")
HG002_MANTA = os.path.join(EX_ROOT, "comparison", "truvari", "HG002_manta.vcf")
HG002_BED = os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG2-T2TQ100-V1.1_stvar.benchmark.bed")
HG00514_TRUTH = os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_GRCh38_truthset.vcf")
HG00514_MANTA = os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_Manta.vcf")

_CREATED_RUN_DIRS = set()


def _track(run_dir):
    if run_dir and os.path.isdir(run_dir):
        _CREATED_RUN_DIRS.add(os.path.abspath(run_dir))


def _write_chr_bed(src_bed, dst_bed, chroms, crlf=False):
    eol = "\r\n" if crlf else "\n"
    with open(src_bed, "r", encoding="utf-8") as fin, open(dst_bed, "w", encoding="utf-8", newline="") as fout:
        for ln in fin:
            s = ln.rstrip("\r\n")
            if not s.strip() or s.startswith("#"):
                continue
            if s.split("\t", 1)[0] in chroms:
                fout.write(s + eol)


def _write_chr_vcf(src_vcf, dst_vcf, chroms, crlf=False):
    eol = "\r\n" if crlf else "\n"
    with open(src_vcf, "r", encoding="utf-8") as fin, open(dst_vcf, "w", encoding="utf-8", newline="") as fout:
        for ln in fin:
            s = ln.rstrip("\r\n")
            if s.startswith("#"):
                fout.write(s + eol)
                continue
            if not s.strip():
                continue
            if s.split("\t", 1)[0] in chroms:
                fout.write(s + eol)


def _read_vcf_body(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        return [ln.rstrip("\r\n") for ln in fh if ln.strip() and not ln.startswith("#")]


def _svlen_abs_value(fields):
    import re
    m = re.search(r"SVLEN=-?(\d+)", fields[7])
    if m:
        return int(m.group(1))
    return abs(len(fields[3]) - len(fields[4]))


def _replay_native_dtp_ptp_from_distances(
    vcf_test,
    vcf_truth,
    distances_path,
    bed_path=None,
    testfilter=None,
    truthfilter=None,
    minsize=0,
    normshift=1.0,
    normsizediff=1.0,
    normdist=1.0,
):
    """
    Independently replay SVbenchmark v0.36 calculate_distance_matrix() + write_fp_fn_variants()
    on (sorted) test/truth streams using ONLY the emitted .distances matrix to verify
    exact individual variant identity in derived_dtp.vcf and derived_ptp.vcf.
    """
    cmd_base, env = resolve_svbenchmark_env_and_cmd(require_bedtools=bool(bed_path))

    def _sorted_lines(vcf_path, flt):
        if bed_path:
            p1 = subprocess.run(
                ["bedtools", "intersect", "-a", vcf_path, "-b", bed_path, "-u", "-wa"],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                env=env,
                check=True,
            )
            lines = [l for l in p1.stdout.splitlines() if l.strip() and "#" not in l]
        else:
            with open(vcf_path, "r", encoding="utf-8") as fh:
                lines = [l for l in fh.read().splitlines() if l.strip() and "#" not in l]
        if flt:
            lines = [l for l in lines if l.split("\t")[6] == flt]
        p2 = subprocess.run(
            ["sort", "-k1,1", "-k2,2n"],
            input="\n".join(lines) + ("\n" if lines else ""),
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=env,
            check=True,
        )
        return [l for l in p2.stdout.splitlines() if l.strip()]

    dist_df = parse_svbenchmark_distances(distances_path)
    adj = {}
    for _, row in dist_df.iterrows():
        adj.setdefault(row["ID1"], []).append(
            (row["ID2"], float(row["RELSHIFT"]), float(row["RELSIZEDIFF"]), float(row["RELDIST"]))
        )

    matched_truth_ids = set()
    ptp_lines, fp_lines = [], []
    cur_test_id = 1
    for ln in _sorted_lines(vcf_test, testfilter):
        fields = ln.split("\t")
        tid = fields[2]
        if tid == ".":
            tid = f"testsv_{cur_test_id}"
            cur_test_id += 1
        sz = _svlen_abs_value(fields)
        if not minsize or sz > minsize:
            hits = [
                tr_id
                for (tr_id, rs, rsz, rd) in adj.get(tid, [])
                if rs <= normshift and rsz <= normsizediff and rd <= normdist
            ]
            if hits:
                ptp_lines.append(ln)
                matched_truth_ids.update(hits)
            else:
                fp_lines.append(ln)

    dtp_lines, fn_lines = [], []
    cur_truth_id = 1
    for ln in _sorted_lines(vcf_truth, truthfilter):
        fields = ln.split("\t")
        tr_id = fields[2]
        if tr_id == ".":
            tr_id = f"truesv_{cur_truth_id}"
            cur_truth_id += 1
        sz = _svlen_abs_value(fields)
        if not minsize or sz >= minsize:
            if tr_id in matched_truth_ids:
                dtp_lines.append(ln)
            else:
                fn_lines.append(ln)

    return Counter(dtp_lines), Counter(ptp_lines), Counter(fn_lines), Counter(fp_lines)


def _flatten_text(comp):
    if comp is None:
        return ""
    if isinstance(comp, (str, int, float)):
        return str(comp)
    ch = getattr(comp, "children", None)
    if isinstance(ch, (list, tuple)):
        return " ".join(_flatten_text(x) for x in ch)
    return _flatten_text(ch)


def _collect(root, cls):
    out = []
    if isinstance(root, cls):
        out.append(root)
    ch = getattr(root, "children", None)
    if isinstance(ch, (list, tuple)):
        for c in ch:
            out.extend(_collect(c, cls))
    elif ch is not None and not isinstance(ch, (str, bytes, int, float)):
        out.extend(_collect(ch, cls))
    return out


def tearDownModule():
    for d in sorted(_CREATED_RUN_DIRS):
        if os.path.isdir(d) and "uploaded_files" in d:
            shutil.rmtree(d, ignore_errors=True)


class TestScientificValidation(unittest.TestCase):
    def test_01_individual_variant_dtp_ptp_identity_hg002_and_hg00514(self):
        """Prove variant-level multiset equality between distance-graph replay and derived DTP/PTP."""
        with tempfile.TemporaryDirectory() as tmpd:
            # 1) Sequence-resolved + BED-restricted HG002 chr22
            bed22 = os.path.join(tmpd, "hg002_chr22.bed")
            _write_chr_bed(HG002_BED, bed22, {"chr22"})
            status_div, paths = run_svbenchmark_pipeline(
                "custom",
                HG002_TRUTH,
                HG002_MANTA,
                HG38_FASTA,
                params={
                    "--includebed": bed22,
                    "--testfilter": "PASS",
                    "--minsize": 50,
                    "--maxdist": 100000,
                    "--normshift": 1.0,
                    "--normsizediff": 1.0,
                    "--normdist": 1.0,
                },
            )
            self.assertIsNotNone(paths, _flatten_text(status_div))
            _track(paths["run_dir"])

            run_dir = paths["run_dir"]
            re_dtp, re_ptp, re_fn, re_fp = _replay_native_dtp_ptp_from_distances(
                os.path.join(run_dir, "test.prepared.vcf"),
                os.path.join(run_dir, "truth.prepared.vcf"),
                paths["distances"],
                bed_path=os.path.join(run_dir, "include.prepared.bed"),
                testfilter="PASS",
                minsize=50,
            )
            self.assertEqual(Counter(_read_vcf_body(paths["dtp"])), re_dtp)
            self.assertEqual(Counter(_read_vcf_body(paths["ptp"])), re_ptp)
            self.assertEqual(Counter(_read_vcf_body(paths["fn"])), re_fn)
            self.assertEqual(Counter(_read_vcf_body(paths["fp"])), re_fp)

            # 2) Symbolic <DEL> (END=) + unaligned BND/DUP/INS (HG00514 chr22)
            t514 = os.path.join(tmpd, "t514_22.vcf")
            m514 = os.path.join(tmpd, "m514_22.vcf")
            _write_chr_vcf(HG00514_TRUTH, t514, {"chr22"})
            _write_chr_vcf(HG00514_MANTA, m514, {"chr22"})
            s2, sym_paths = run_svbenchmark_pipeline(
                "custom", t514, m514, HG38_FASTA, params={"--minsize": 50}
            )
            self.assertIsNotNone(sym_paths, _flatten_text(s2))
            _track(sym_paths["run_dir"])
            re_dtp2, re_ptp2, re_fn2, re_fp2 = _replay_native_dtp_ptp_from_distances(
                os.path.join(sym_paths["run_dir"], "test.prepared.vcf"),
                os.path.join(sym_paths["run_dir"], "truth.prepared.vcf"),
                sym_paths["distances"],
                minsize=50,
            )
            self.assertEqual(Counter(_read_vcf_body(sym_paths["dtp"])), re_dtp2)
            self.assertEqual(Counter(_read_vcf_body(sym_paths["ptp"])), re_ptp2)
            self.assertEqual(Counter(_read_vcf_body(sym_paths["fn"])), re_fn2)
            self.assertEqual(Counter(_read_vcf_body(sym_paths["fp"])), re_fp2)

    def test_02_preprocessing_scientific_invariance_vs_raw_cli(self):
        """Raw on-reference VCFs run with native CLI must match pipeline 1:1 with zero SVLEN mutation."""
        with tempfile.TemporaryDirectory() as tmpd:
            raw_truth = os.path.join(tmpd, "raw_truth_22.vcf")
            raw_test = os.path.join(tmpd, "raw_test_22.vcf")
            raw_bed = os.path.join(tmpd, "raw_22.bed")
            _write_chr_vcf(HG002_TRUTH, raw_truth, {"chr22"})
            _write_chr_vcf(HG002_MANTA, raw_test, {"chr22"})
            _write_chr_bed(HG002_BED, raw_bed, {"chr22"})

            cmd_base, env = resolve_svbenchmark_env_and_cmd(require_bedtools=True)
            cli_prefix = os.path.join(tmpd, "raw_cli")
            subprocess.run(
                cmd_base + [
                    "--ref", HG38_FASTA,
                    "--truth", raw_truth,
                    "--test", raw_test,
                    "--includebed", raw_bed,
                    "--testfilter", "PASS",
                    "--minsize", "50",
                    "--prefix", cli_prefix,
                ],
                env=env,
                check=True,
                capture_output=True,
                text=True,
            )

            _, p_paths = run_svbenchmark_pipeline(
                "custom",
                raw_truth,
                raw_test,
                HG38_FASTA,
                params={"--includebed": raw_bed, "--testfilter": "PASS", "--minsize": 50},
            )
            self.assertIsNotNone(p_paths)
            _track(p_paths["run_dir"])

            with open(cli_prefix + ".report", "r", encoding="utf-8") as rf_cli:
                m_cli = parse_svbenchmark_report_text(rf_cli.read())
            with open(p_paths["report"], "r", encoding="utf-8") as rf_pip:
                m_pip = parse_svbenchmark_report_text(rf_pip.read())
            d_cli = dict(zip(m_cli["Metric"], m_cli["Value"]))
            d_pip = dict(zip(m_pip["Metric"], m_pip["Value"]))
            for k in ("DTP", "PTP", "FP", "FN", "precision", "recall", "f1"):
                self.assertAlmostEqual(d_cli[k], d_pip[k], places=9)

            self.assertEqual(
                Counter(_read_vcf_body(cli_prefix + ".falsepositives.vcf")),
                Counter(_read_vcf_body(p_paths["fp"])),
            )
            self.assertEqual(
                Counter(_read_vcf_body(cli_prefix + ".falsenegatives.vcf")),
                Counter(_read_vcf_body(p_paths["fn"])),
            )

    def test_05_filter_zero_is_native_unset_on_both_sides(self):
        with tempfile.TemporaryDirectory() as directory:
            truth = os.path.join(directory, "truth.vcf")
            test = os.path.join(directory, "test.vcf")
            _write_chr_vcf(HG002_TRUTH, truth, {"chr22"})
            _write_chr_vcf(HG002_MANTA, test, {"chr22"})
            cli_prefix = os.path.join(directory, "native")
            command, env = resolve_svbenchmark_env_and_cmd()
            subprocess.run(
                command + [
                    "--ref", HG38_FASTA, "--truth", truth, "--test", test,
                    "--testfilter", "0", "--truthfilter", "0", "--prefix", cli_prefix,
                ],
                env=env, check=True, capture_output=True,
            )
            _, paths = run_svbenchmark_pipeline(
                "custom", truth, test, HG38_FASTA,
                params={"--testfilter": "0", "--truthfilter": "0"},
            )
            self.assertIsNotNone(paths)
            _track(paths["run_dir"])
            for suffix, key in (("falsepositives.vcf", "fp"), ("falsenegatives.vcf", "fn")):
                self.assertEqual(Counter(_read_vcf_body(f"{cli_prefix}.{suffix}")), Counter(_read_vcf_body(paths[key])))
            with open(f"{cli_prefix}.report", encoding="utf-8") as native, open(paths["report"], encoding="utf-8") as app:
                self.assertEqual(native.read(), app.read())

    def test_03_crlf_del_no_svlen_mixed_dot_ids_and_id_collisions(self):
        """Verify CRLF VCF+BED, untouched <DEL> without SVLEN, ID sanitization/collisions, and mixed dot-ID safety."""
        with tempfile.TemporaryDirectory() as tmpd:
            # Fetch genuine 150 bp sequence from hg38 chr22:20000000-20000150
            fa_out = subprocess.run(
                ["samtools", "faidx", HG38_FASTA, "chr22:20000000-20000150"],
                capture_output=True, text=True, check=True,
            ).stdout
            seq = "".join(ln.strip() for ln in fa_out.splitlines() if not ln.startswith(">"))
            anchor = seq[0]
            del100_ref = seq[:101]  # 100 bp deletion: len(REF)=101, len(ALT)=1

            # Truth VCF (CRLF, collisions, metachar ID, mixed BND + dot ID, symbolic <DEL> without SVLEN)
            truth_vcf = os.path.join(tmpd, "edge_truth.vcf")
            truth_rows = [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chrUn_decoy\t100\toffref\tA\t<DEL>\t50\tPASS\tSVTYPE=DEL;END=300",
                "chr22\t19999900\ttruesv_1\tN\tN[chr4:500[\t50\tPASS\tSVTYPE=BND",
                "chr22\t19999910\tsvb_truth_1\tN\t<DUP>\t50\tPASS\tSVTYPE=DUP;SVLEN=200",
                f"chr22\t20000000\t.\t{del100_ref}\t{anchor}\t900\tPASS\tSVTYPE=DEL",
                # Symbolic <DEL> with END= and NO SVLEN= (native v0.36 size=abs(1-5)=4, NOT inflated to 200)
                "chr22\t20001000\tdel_no_svlen\tN\t<DEL>\t900\tPASS\tSVTYPE=DEL;END=20001200",
                "chr22\t20001500\tbad;id|x\tN\t<DUP>\t900\tPASS\tSVTYPE=DUP;SVLEN=100",
                "chr22\t20001550\tdup__dup2\tN\t<DUP>\t900\tPASS\tSVTYPE=DUP;SVLEN=100",
                "chr22\t20001600\tdup\tN\t<DUP>\t900\tPASS\tSVTYPE=DUP;SVLEN=100",
                "chr22\t20001650\tdup\tN\t<DUP>\t900\tPASS\tSVTYPE=DUP;SVLEN=100",
            ]
            with open(truth_vcf, "w", encoding="utf-8", newline="") as f:
                for r in truth_rows:
                    f.write(r + "\r\n")

            test_vcf = os.path.join(tmpd, "edge_test.vcf")
            test_rows = [
                "##fileformat=VCFv4.2",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                "chr22\t19999900\t.\tN\t<DUP>\t50\tPASS\tSVTYPE=DUP;SVLEN=200",
                f"chr22\t20000000\t.\t{del100_ref}\t{anchor}\t900\tPASS\tSVTYPE=DEL",
            ]
            with open(test_vcf, "w", encoding="utf-8", newline="") as f:
                for r in test_rows:
                    f.write(r + "\r\n")

            bed_crlf = os.path.join(tmpd, "edge.bed")
            with open(bed_crlf, "w", encoding="utf-8", newline="") as f:
                f.write("chr22\t19990000\t20005000\r\n")
                f.write("chrFake\t1\t1000\r\n")

            # Run with --minsize 100 -> Truth del100 (100>=100) IS evaluated, Test del100 (100>100 False) is EXCLUDED
            # Truth <DEL> without SVLEN has size=4 < 100 -> excluded natively!
            # Truth BND (size=0 < 100) excluded; Truth 2x SVLEN=100 DUPs + dup__dup2 + bad;id|x -> 4 UNALIGNED symbolic DUPs in FN!
            status_div, ep = run_svbenchmark_pipeline(
                "custom", truth_vcf, test_vcf, HG38_FASTA,
                params={"--includebed": bed_crlf, "--minsize": 100},
            )
            self.assertIsNotNone(ep, _flatten_text(status_div))
            _track(ep["run_dir"])
            status_txt = _flatten_text(status_div)
            self.assertIn("dropped 1 off-reference contig", status_txt)
            self.assertIn("BED: dropped 1", status_txt)

            with open(ep["report"], "r", encoding="utf-8") as rfh:
                rep_df = parse_svbenchmark_report_text(rfh.read())
            rep = dict(zip(rep_df["Metric"], rep_df["Value"]))
            # Truth >= 100: svb_truth_1(DUP 200), del100(100), bad_id_x(100), dup__dup2(100), dup(100), dup__dup3(100) -> 6 FNs
            # Test > 100: only <DUP> SVLEN=200 (del100 is 100, NOT > 100!) -> 1 FP, 0 PTP, Precision=0%
            self.assertEqual(int(rep["DTP"]), 0)
            self.assertEqual(int(rep["FN"]), 6)
            self.assertEqual(int(rep["PTP"]), 0)
            self.assertEqual(int(rep["FP"]), 1)

            # Assert ID uniqueness & no shell chars in prepared truth VCF
            prep_ids = [ln.split("\t")[2] for ln in _read_vcf_body(os.path.join(ep["run_dir"], "truth.prepared.vcf"))]
            self.assertEqual(len(prep_ids), len(set(prep_ids)))
            for pid in prep_ids:
                self.assertRegex(pid, r"^[A-Za-z0-9_.:-]+$")

            # Now run with --minsize 99 -> test del100 (100>99 True) IS evaluated and matches truth del100!
            s99, ep99 = run_svbenchmark_pipeline(
                "custom", truth_vcf, test_vcf, HG38_FASTA,
                params={"--includebed": bed_crlf, "--minsize": 99},
            )
            self.assertIsNotNone(ep99, _flatten_text(s99))
            _track(ep99["run_dir"])
            with open(ep99["report"], "r", encoding="utf-8") as rfh99:
                rep99_df = parse_svbenchmark_report_text(rfh99.read())
            rep99 = dict(zip(rep99_df["Metric"], rep99_df["Value"]))
            self.assertEqual(int(rep99["DTP"]), 1)
            self.assertEqual(int(rep99["PTP"]), 1)

    def test_04_empty_vcfs_empty_bed_and_bnd_visual_accuracy(self):
        """Verify empty inputs (NA%), empty-BED failure, BND chart fidelity, and |SVLEN| normalization."""
        with tempfile.TemporaryDirectory() as tmpd:
            # 1) Empty BED must fail loudly instead of silently reporting NA% completion
            v_ok = os.path.join(tmpd, "ok.vcf")
            with open(v_ok, "w") as f:
                f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
            bad_bed = os.path.join(tmpd, "bad.bed")
            with open(bad_bed, "w") as f:
                f.write("NOT_A_CONTIG\t10\t200\n")
            s_bed, p_bed = run_svbenchmark_pipeline(
                "custom", v_ok, v_ok, HG38_FASTA, params={"--includebed": bad_bed}
            )
            self.assertIsNone(p_bed)
            self.assertIn("0 valid genomic intervals", _flatten_text(s_bed))

            # 2) Completely empty VCFs -> NA% report, visuals + ZIP build cleanly without exceptions
            s_empty, p_empty = run_svbenchmark_pipeline("custom", v_ok, v_ok, HG38_FASTA)
            self.assertIsNotNone(p_empty, _flatten_text(s_empty))
            _track(p_empty["run_dir"])
            mp, vb = build_svbenchmark_comparison_outputs(p_empty, create_exports=True)
            self.assertGreaterEqual(len(_collect(mp, dash_table.DataTable)), 1)

            # 3) FP VCF with BND + negative DEL SVLEN + positive DEL SVLEN -> BND kept in chart & |SVLEN| positive
            fp_vcf = os.path.join(tmpd, "fp_bnd.vcf")
            fn_vcf = os.path.join(tmpd, "fn_bnd.vcf")
            dist_file = os.path.join(tmpd, "cand.distances")
            rep_file = os.path.join(tmpd, "cand.report")
            with open(fp_vcf, "w") as f:
                f.write("chr22\t1000\tfp1\tC\tC[chr4:500[\t100\tPASS\tSVTYPE=BND;SVLEN=120\n")
                f.write("chr22\t2000\tfp2\tA\t<DEL>\t200\tPASS\tSVTYPE=DEL;END=2100;SVLEN=-100\n")
            with open(fn_vcf, "w") as f:
                f.write("chr22\t3000\tfn1\tG\t<DEL>\t.\t.\tSVTYPE=DEL;END=3100;SVLEN=100\n")
            with open(rep_file, "w") as f:
                f.write(
                    "RECALL:\n"
                    "Number of detected true variants (DTP): 0\n"
                    "Number of undetected true variants (FN): 1\n"
                    "Recall (DTP/(DTP+FN)):  0.00%\n\n"
                    "PRECISION:\n"
                    "Number of predictions that are true (PTP): 0\n"
                    "Number of false positives (FP): 2\n"
                    "Precision (PTP/(PTP+FP)):  0.00%\n\n"
                    "F1 (2*Recall*Precision/(Recall+Precision): NA\n"
                )
            with open(dist_file, "w") as f:
                f.write("DIST\tID1\tID2\tAVGALTLENGTH\tALTLENGTHDIFF\tAVGSIZE\tSIZEDIFF\tEDITDIST\tMAXSHIFT\tPOSDIFF\tRELSHIFT\tRELSIZEDIFF\tRELDIST\n")
                f.write("DIST\tfp2\tfn1\t100\t0\t100\t0\t120\t20\t1000\t0.2\t0.0\t1.2\n")

            mock_paths = {
                "report": rep_file,
                "fp": fp_vcf,
                "fn": fn_vcf,
                "dtp": os.path.join(tmpd, "empty_dtp.vcf"),
                "ptp": os.path.join(tmpd, "empty_ptp.vcf"),
                "distances": dist_file,
                "run_dir": tmpd,
                "params": {"normshift": 1.0, "normsizediff": 1.0, "normdist": 1.0},
            }
            for p in (mock_paths["dtp"], mock_paths["ptp"]):
                shutil.copy2(v_ok, p)
            _, vis = build_svbenchmark_comparison_outputs(mock_paths, create_exports=False)
            graphs = _collect(vis, dcc.Graph)
            # Ensure FP SVTYPE bar chart preserves BOTH BND=1 and DEL=1, and SVLEN histogram uses positive magnitudes
            sv_bar = [g.figure for g in graphs if "FP vs FN — SVTYPE Distribution" in str(g.figure.layout.title.text)]
            self.assertEqual(len(sv_bar), 1)
            fp_trace = [tr for tr in sv_bar[0].data if tr.name == "FP"][0]
            self.assertEqual(dict(zip(list(fp_trace.x), list(fp_trace.y))), {"BND": 1, "DEL": 1})

            svlen_hist = [g.figure for g in graphs if "FP vs FN — SVLEN Histogram" in str(g.figure.layout.title.text)]
            self.assertEqual(len(svlen_hist), 1)
            for tr in svlen_hist[0].data:
                self.assertTrue(all(float(v) >= 0 for v in tr.x))


if __name__ == "__main__":
    unittest.main(verbosity=2)

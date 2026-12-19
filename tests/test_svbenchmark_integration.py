import base64
import glob
import gzip
import io
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
import zipfile
from collections import Counter
from unittest.mock import patch

# Ensure repository root is importable regardless of working directory.
REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from tests.sandbox import TEST_DATA_ROOT  # noqa: E402

from dash import dcc, dash_table, html  # noqa: E402

import app as sv_app  # noqa: E402
from layouts.workspace_storage import session_path
from layouts.metrics_functions import (  # noqa: E402
    generate_svbenchmark_visuals,
    parse_svbenchmark_file,
    parse_svbenchmark_report_text,
)
from layouts.svbenchmark_functions import (  # noqa: E402
    build_svbenchmark_comparison_outputs,
    build_svbenchmark_circos_data,
    svbenchmark_circos_figure,
    parse_svbenchmark_distances,
    resolve_svbenchmark_env_and_cmd,
    run_svbenchmark_pipeline,
)
from layouts.visualize_functions import (  # noqa: E402
    extract_variant_types,
    load_vcf_dataframe,
    vcf_to_circos_json,
)

FULL_EXAMPLE = os.path.join(REPO_ROOT, "example_data", "comparison", "svbenchmark", "full_genome")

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


def _track_run_dir(run_dir):
    if run_dir and os.path.isdir(run_dir):
        _CREATED_RUN_DIRS.add(os.path.abspath(run_dir))


def _snapshot_output_dirs():
    snap = set()
    for sub in ("svbenchmark_output", "visualization_output", "metrics_output"):
        base = os.path.join(TEST_DATA_ROOT, sub)
        if os.path.isdir(base):
            for entry in os.listdir(base):
                full = os.path.join(base, entry)
                if os.path.isdir(full):
                    snap.add(os.path.abspath(full))
    return snap


def _count_nonheader_lines(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        return sum(1 for line in fh if line.strip() and not line.startswith("#"))


def _read_report_metrics(report_path):
    with open(report_path, "r", encoding="utf-8", errors="replace") as fh:
        df = parse_svbenchmark_report_text(fh.read())
    return {row["Metric"]: row["Value"] for _, row in df.iterrows()}


def _write_chr_bed(src_bed, dst_bed, chroms):
    with open(src_bed, "r", encoding="utf-8", errors="replace") as fin, open(
        dst_bed, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            if not line.strip() or line.startswith("#"):
                continue
            if line.split("\t", 1)[0] in chroms:
                fout.write(line)


def _write_chr_vcf(src_vcf, dst_vcf, chroms, max_records=None):
    kept = 0
    with open(src_vcf, "r", encoding="utf-8", errors="replace") as fin, open(
        dst_vcf, "w", encoding="utf-8"
    ) as fout:
        for line in fin:
            if line.startswith("#"):
                fout.write(line)
                continue
            if not line.strip():
                continue
            if line.split("\t", 1)[0] in chroms:
                fout.write(line)
                kept += 1
                if max_records is not None and kept >= max_records:
                    break
    return kept


def _collect_components(root, target_type):
    found = []
    if isinstance(root, target_type):
        found.append(root)
    children = getattr(root, "children", None)
    if isinstance(children, (list, tuple)):
        for ch in children:
            found.extend(_collect_components(ch, target_type))
    elif children is not None and not isinstance(children, (str, bytes, int, float)):
        found.extend(_collect_components(children, target_type))
    return found


def _flatten_text(root):
    if root is None:
        return ""
    if isinstance(root, (str, int, float)):
        return str(root)
    children = getattr(root, "children", None)
    if isinstance(children, (list, tuple)):
        return " ".join(_flatten_text(ch) for ch in children)
    return _flatten_text(children)


def _find_callback_closure(func_name):
    for meta in sv_app.app.callback_map.values():
        cb = meta.get("callback")
        wrapped = getattr(cb, "__wrapped__", cb)
        if getattr(wrapped, "__name__", None) == func_name:
            return wrapped
    raise KeyError(f"Callback {func_name!r} not found in callback_map")


def tearDownModule():
    for run_dir in sorted(_CREATED_RUN_DIRS):
        if os.path.isdir(run_dir) and "uploaded_files" in run_dir:
            shutil.rmtree(run_dir, ignore_errors=True)


class TestSVBenchmarkIntegration(unittest.TestCase):
    _shared_chr22_paths = None

    @classmethod
    def _ensure_chr22_run(cls):
        if cls._shared_chr22_paths is not None:
            return cls._shared_chr22_paths
        with tempfile.TemporaryDirectory() as tmpd:
            bed_chr22 = os.path.join(tmpd, "hg002_chr22.bed")
            _write_chr_bed(HG002_BED, bed_chr22, {"chr22"})
            status_div, svb_paths = run_svbenchmark_pipeline(
                truth_choice="custom",
                truth_vcf_uploaded=HG002_TRUTH,
                test_vcf=HG002_MANTA,
                reference_fa=HG38_FASTA,
                params={
                    "--includebed": bed_chr22,
                    "--testfilter": "PASS",
                    "--minsize": 50,
                    "--maxdist": 100000,
                    "--normshift": 1.0,
                    "--normsizediff": 1.0,
                    "--normdist": 1.0,
                },
            )
        if not svb_paths:
            raise AssertionError(f"SVbenchmark chr22 run failed: {_flatten_text(status_div)}")
        _track_run_dir(svb_paths.get("run_dir"))
        cls._shared_chr22_paths = svb_paths
        return svb_paths

    def test_01_native_cli_vs_pipeline_equivalence_and_dtp_ptp_parity(self):
        svb_paths = self._ensure_chr22_run()
        run_dir = svb_paths["run_dir"]
        pipe_metrics = _read_report_metrics(svb_paths["report"])

        self.assertGreater(pipe_metrics["DTP"], 0)
        self.assertGreater(pipe_metrics["PTP"], 0)
        self.assertEqual(_count_nonheader_lines(svb_paths["dtp"]), int(pipe_metrics["DTP"]))
        self.assertEqual(_count_nonheader_lines(svb_paths["ptp"]), int(pipe_metrics["PTP"]))
        self.assertEqual(_count_nonheader_lines(svb_paths["fp"]), int(pipe_metrics["FP"]))
        self.assertEqual(_count_nonheader_lines(svb_paths["fn"]), int(pipe_metrics["FN"]))

        dist_df = parse_svbenchmark_distances(svb_paths["distances"])
        self.assertFalse(dist_df.empty)
        self.assertEqual(dist_df.shape[1], 12)
        self.assertIn("RELDIST", dist_df.columns)
        self.assertIn("RELSHIFT", dist_df.columns)
        self.assertIn("RELSIZEDIFF", dist_df.columns)

        # Direct native SVbenchmark execution on the same prepared inputs
        cmd_base, env = resolve_svbenchmark_env_and_cmd(require_bedtools=False)
        with tempfile.TemporaryDirectory() as cli_dir:
            cmd = cmd_base + [
                "--ref",
                HG38_FASTA,
                "--truth",
                os.path.join(run_dir, "truth.prepared.vcf"),
                "--test",
                os.path.join(run_dir, "test.prepared.vcf"),
                "--includebed",
                os.path.join(run_dir, "include.prepared.bed"),
                "--testfilter",
                "PASS",
                "--minsize",
                "50",
                "--maxdist",
                "100000",
                "--normshift",
                "1.0",
                "--normsizediff",
                "1.0",
                "--normdist",
                "1.0",
                "--prefix",
                os.path.join(cli_dir, "native"),
            ]
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True)
            self.assertEqual(proc.returncode, 0, f"Native SVbenchmark failed: {proc.stderr}")

            cli_metrics = _read_report_metrics(os.path.join(cli_dir, "native.report"))
            for key in ("DTP", "PTP", "FP", "FN", "precision", "recall", "f1"):
                self.assertAlmostEqual(
                    pipe_metrics[key],
                    cli_metrics[key],
                    places=9,
                    msg=f"Mismatch on {key}: pipeline={pipe_metrics[key]} vs cli={cli_metrics[key]}",
                )
            self.assertEqual(
                _count_nonheader_lines(os.path.join(cli_dir, "native.falsepositives.vcf")),
                _count_nonheader_lines(svb_paths["fp"]),
            )
            self.assertEqual(
                _count_nonheader_lines(os.path.join(cli_dir, "native.falsenegatives.vcf")),
                _count_nonheader_lines(svb_paths["fn"]),
            )

    def test_02_parameter_and_filter_sensitivity(self):
        with tempfile.TemporaryDirectory() as tmpd:
            truth_sub = os.path.join(tmpd, "truth_chr22.vcf")
            test_sub = os.path.join(tmpd, "test_chr22.vcf")
            bed_sub = os.path.join(tmpd, "chr22.bed")
            _write_chr_bed(HG002_BED, bed_sub, {"chr22"})
            _write_chr_vcf(HG002_TRUTH, truth_sub, {"chr22"})
            _write_chr_vcf(HG002_MANTA, test_sub, {"chr22"})

            # Tight thresholds vs relaxed thresholds
            _, tight_paths = run_svbenchmark_pipeline(
                "custom",
                truth_sub,
                test_sub,
                HG38_FASTA,
                params={
                    "--includebed": bed_sub,
                    "--testfilter": "PASS",
                    "--minsize": 50,
                    "--maxdist": 1000,
                    "--normshift": 0.1,
                    "--normsizediff": 0.1,
                    "--normdist": 0.05,
                },
            )
            self.assertIsNotNone(tight_paths)
            _track_run_dir(tight_paths["run_dir"])

            _, loose_paths = run_svbenchmark_pipeline(
                "custom",
                truth_sub,
                test_sub,
                HG38_FASTA,
                params={
                    "--includebed": bed_sub,
                    "--testfilter": "PASS",
                    "--minsize": 50,
                    "--maxdist": 100000,
                    "--normshift": 2.0,
                    "--normsizediff": 2.0,
                    "--normdist": 2.0,
                },
            )
            self.assertIsNotNone(loose_paths)
            _track_run_dir(loose_paths["run_dir"])

            m_tight = _read_report_metrics(tight_paths["report"])
            m_loose = _read_report_metrics(loose_paths["report"])
            self.assertLessEqual(m_tight["DTP"], m_loose["DTP"])
            self.assertLessEqual(m_tight["PTP"], m_loose["PTP"])
            self.assertEqual(_count_nonheader_lines(tight_paths["dtp"]), int(m_tight["DTP"]))
            self.assertEqual(_count_nonheader_lines(tight_paths["ptp"]), int(m_tight["PTP"]))
            self.assertEqual(_count_nonheader_lines(loose_paths["dtp"]), int(m_loose["DTP"]))
            self.assertEqual(_count_nonheader_lines(loose_paths["ptp"]), int(m_loose["PTP"]))

            # Larger minsize reduces evaluated counts while preserving exact DTP/PTP derivation
            _, big_paths = run_svbenchmark_pipeline(
                "custom",
                truth_sub,
                test_sub,
                HG38_FASTA,
                params={
                    "--includebed": bed_sub,
                    "--testfilter": "PASS",
                    "--minsize": 300,
                    "--maxdist": 100000,
                    "--normshift": 2.0,
                    "--normsizediff": 2.0,
                    "--normdist": 2.0,
                },
            )
            self.assertIsNotNone(big_paths)
            _track_run_dir(big_paths["run_dir"])
            m_big = _read_report_metrics(big_paths["report"])
            self.assertLess(m_big["evaluated truth count"], m_loose["evaluated truth count"])
            self.assertLess(m_big["evaluated test count"], m_loose["evaluated test count"])
            self.assertEqual(_count_nonheader_lines(big_paths["dtp"]), int(m_big["DTP"]))
            self.assertEqual(_count_nonheader_lines(big_paths["ptp"]), int(m_big["PTP"]))

            # --truthfilter PASS on HG002 truth (which uses FILTER=.) yields zero truth variants cleanly (NA% Recall)
            _, filt_paths = run_svbenchmark_pipeline(
                "custom",
                truth_sub,
                test_sub,
                HG38_FASTA,
                params={
                    "--includebed": bed_sub,
                    "--truthfilter": "PASS",
                    "--testfilter": "PASS",
                    "--minsize": 50,
                },
            )
            self.assertIsNotNone(filt_paths)
            _track_run_dir(filt_paths["run_dir"])
            m_filt = _read_report_metrics(filt_paths["report"])
            self.assertEqual(int(m_filt["DTP"]), 0)
            self.assertEqual(int(m_filt["FN"]), 0)
            self.assertEqual(_count_nonheader_lines(filt_paths["dtp"]), 0)
            self.assertEqual(_count_nonheader_lines(filt_paths["ptp"]), int(m_filt["PTP"]))

    def test_03_symbolic_del_vs_unaligned_symbolic_hg00514(self):
        with tempfile.TemporaryDirectory() as tmpd:
            truth_sub = os.path.join(tmpd, "hg00514_truth_chr22.vcf")
            test_sub = os.path.join(tmpd, "hg00514_manta_chr22.vcf")
            _write_chr_vcf(HG00514_TRUTH, truth_sub, {"chr22"})
            _write_chr_vcf(HG00514_MANTA, test_sub, {"chr22"})

            status_div, sym_paths = run_svbenchmark_pipeline(
                "custom",
                truth_sub,
                test_sub,
                HG38_FASTA,
                params={"--minsize": 50, "--maxdist": 100000},
            )
            self.assertIsNotNone(sym_paths, f"HG00514 symbolic run failed: {_flatten_text(status_div)}")
            _track_run_dir(sym_paths["run_dir"])

            metrics = _read_report_metrics(sym_paths["report"])
            self.assertGreater(metrics["DTP"], 0, "Expected symbolic <DEL> with END= to match")
            self.assertGreater(metrics["PTP"], 0)
            self.assertEqual(_count_nonheader_lines(sym_paths["dtp"]), int(metrics["DTP"]))
            self.assertEqual(_count_nonheader_lines(sym_paths["ptp"]), int(metrics["PTP"]))
            self.assertEqual(_count_nonheader_lines(sym_paths["fp"]), int(metrics["FP"]))
            self.assertEqual(_count_nonheader_lines(sym_paths["fn"]), int(metrics["FN"]))

            # Unaligned symbolic records (DUP / BND / INS without sequence) remain safely in FP/FN
            fp_df = load_vcf_dataframe(sym_paths["fp"], "svbenchmark")
            self.assertFalse(fp_df.empty)
            self.assertTrue(any(st in {"BND", "DUP", "INS"} for st in fp_df["SVTYPE"].unique()))

    def test_04_metrics_parser_and_visuals(self):
        ex_report = os.path.join(EX_ROOT, "metrics", "svbenchmark.report")
        with open(ex_report, "rb") as fh:
            b64 = base64.b64encode(fh.read()).decode("ascii")
        df = parse_svbenchmark_file(f"data:text/plain;base64,{b64}")
        m = {r["Metric"]: r["Value"] for _, r in df.iterrows()}
        self.assertEqual(int(m["DTP"]), 377)
        self.assertEqual(int(m["FN"]), 1577)
        self.assertEqual(int(m["PTP"]), 332)
        self.assertEqual(int(m["FP"]), 44)
        self.assertAlmostEqual(m["recall"], 0.1929, places=4)
        self.assertAlmostEqual(m["precision"], 0.8830, places=4)
        self.assertAlmostEqual(m["f1"], 0.31667847383868, places=6)

        vis = generate_svbenchmark_visuals(df)
        self.assertGreaterEqual(len(_collect_components(vis, dash_table.DataTable)), 1)
        self.assertEqual(len(_collect_components(vis, dcc.Graph)), 3)

        # Native NA% / NA and NaN% / NaN edge cases
        for token in ("NA", "NaN"):
            zero_txt = (
                "RECALL:\n"
                "Number of detected true variants (DTP): 0\n"
                "Number of undetected true variants (FN): 0\n"
                f"Recall (DTP/(DTP+FN)): {token}%\n\n"
                "PRECISION:\n"
                "Number of predictions that are true (PTP): 0\n"
                "Number of false positives (FP): 5\n"
                "Precision (PTP/(PTP+FP)): 0.00%\n\n"
                f"F1 (2*Recall*Precision/(Recall+Precision): {token}\n"
            )
            z_df = parse_svbenchmark_report_text(zero_txt)
            zm = {r["Metric"]: r["Value"] for _, r in z_df.iterrows()}
            self.assertEqual(int(zm["FP"]), 5)
            z_vis = generate_svbenchmark_visuals(z_df)
            self.assertEqual(len(_collect_components(z_vis, dcc.Graph)), 3)

        with self.assertRaises(ValueError):
            parse_svbenchmark_report_text("not a valid svbenchmark report")

    def test_05_visualization_parsers_and_circos(self):
        ex_fp_gz = os.path.join(
            EX_ROOT, "visualization", "svbenchmark", "svbenchmark_HG002_manta.falsepositives.vcf.gz"
        )
        options, json_data = extract_variant_types(ex_fp_gz, "svbenchmark")
        svtypes = sorted(o["value"] for o in options)
        self.assertEqual(svtypes, ["ALL", "DEL", "DUP", "INS"])
        df = pd_df = load_vcf_dataframe(ex_fp_gz, "svbenchmark")
        self.assertEqual(len(df), 44)
        self.assertIn("SVTYPE", pd_df.columns)
        self.assertIn("SVLEN", pd_df.columns)

        with tempfile.TemporaryDirectory() as tmpd:
            # Circos on gzipped headerless FP
            cjson_gz = os.path.join(tmpd, "circos_gz.json")
            vcf_to_circos_json(ex_fp_gz, cjson_gz, "svbenchmark")
            self.assertTrue(os.path.exists(cjson_gz))
            with open(cjson_gz, "r", encoding="utf-8") as cf:
                payload = json.load(cf)
            self.assertGreaterEqual(len(payload.get("layout", [])), 3)
            self.assertGreater(len(payload.get("tracks", [])), 0)
            self.assertEqual(payload.get("detected_svtypes"), ["DEL", "DUP", "INS"])

            # Plain uncompressed headerless FP VCF
            plain_fp = os.path.join(tmpd, "plain_fp.vcf")
            with gzip.open(ex_fp_gz, "rb") as gin, open(plain_fp, "wb") as pout:
                shutil.copyfileobj(gin, pout)
            plain_df = load_vcf_dataframe(plain_fp, "svbenchmark")
            self.assertEqual(len(plain_df), 44)

            # Derived headered DTP gzipped VCF
            ex_dtp_gz = os.path.join(
                EX_ROOT,
                "comparison",
                "svbenchmark",
                "precomputed_output_for_example_workflow",
                "derived_dtp.vcf.gz",
            )
            dtp_opts, _ = extract_variant_types(ex_dtp_gz, "svbenchmark")
            self.assertEqual(sorted(o["value"] for o in dtp_opts), ["ALL", "DEL", "INS"])
            dtp_df = load_vcf_dataframe(ex_dtp_gz, "svbenchmark")
            self.assertEqual(len(dtp_df), 377)

    def test_06_comparison_visuals_manhattan_callbacks_and_zip_download(self):
        svb_paths = self._ensure_chr22_run()
        metrics_prev, visuals_block = build_svbenchmark_comparison_outputs(
            svb_paths, create_exports=True
        )
        self.assertGreaterEqual(len(_collect_components(metrics_prev, dash_table.DataTable)), 1)
        self.assertGreater(len(_collect_components(visuals_block, dcc.Graph)), 5)

        # Live Manhattan control population + plot callback
        opts, max_thr, marks = sv_app.update_svb_manhattan_controls(svb_paths, "svbenchmark")
        self.assertTrue(any(o["value"] == "DEL" for o in opts))
        self.assertGreaterEqual(max_thr, 10)
        self.assertIn(0, marks)

        manh_div = sv_app.update_svbenchmark_manhattan(6, ["DEL"], svb_paths)
        self.assertGreaterEqual(len(_collect_components(manh_div, dcc.Graph)), 1)

        # Locate exported ZIP & verify Flask route
        dl_dir = os.path.join(svb_paths["run_dir"], "downloads")
        zips = glob.glob(os.path.join(dl_dir, "*_svbenchmark_exports.zip"))
        self.assertEqual(len(zips), 1)
        zip_path = zips[0]
        run_name = os.path.basename(svb_paths["run_dir"])
        zip_name = os.path.basename(zip_path)

        client = sv_app.app.server.test_client()
        # The native CLI test run predates the HTTP session. Import a copy into
        # the test client's private workspace to exercise the authorized route.
        client.get("/")
        with client:
            client.get("/")
            private_downloads = os.path.join(session_path(sv_app.SVBENCHMARK_OUTPUT_DIR), run_name, "downloads")
            os.makedirs(private_downloads, exist_ok=True)
            shutil.copy2(zip_path, private_downloads)
        resp = client.get(f"/download/run_zip/svbenchmark/{run_name}/{zip_name}")
        try:
            self.assertEqual(resp.status_code, 200)
            bio = io.BytesIO(resp.data)
        finally:
            resp.close()
        self.assertTrue(zipfile.is_zipfile(bio))
        with zipfile.ZipFile(bio, "r") as zf:
            names = zf.namelist()
        self.assertTrue(any(n.endswith("svbenchmark.report") for n in names))
        self.assertTrue(any(n.endswith("svbenchmark.distances") for n in names))
        self.assertTrue(any(n.endswith("derived_dtp.vcf") for n in names))
        self.assertTrue(any(n.endswith("derived_ptp.vcf") for n in names))
        self.assertTrue(any(n == "tables/table_001.csv" for n in names))
        self.assertTrue(any(n == "tables/tables.xlsx" for n in names))
        self.assertTrue(any(n.startswith("figures/") and n.endswith(".html") for n in names))
        self.assertTrue(any(n.startswith("figures/") and n.endswith(".png") for n in names))

    def test_07_example_workflows_all_tabs(self):
        run_cmp_ex = _find_callback_closure("run_svbenchmark_example")
        load_vis_ex = _find_callback_closure("load_visualization_example")
        load_met_ex = _find_callback_closure("load_metrics_example")

        with open(os.path.join(FULL_EXAMPLE, "manifest.json")) as source:
            counts = json.load(source)["counts"]
        before = _snapshot_output_dirs()
        try:
            # 1) Comparison example workflow
            with patch("layouts.example_workflows.EXAMPLE_CREATE_EXPORTS", True):
                status_div, out_list, metrics_prev, visuals_block, paths_store = run_cmp_ex(
                    1, "svbenchmark"
                )
            self.assertIn("example workflow loaded", _flatten_text(status_div))
            self.assertIsInstance(paths_store, dict)
            _track_run_dir(paths_store.get("run_dir"))
            self.assertGreaterEqual(len(_collect_components(metrics_prev, dash_table.DataTable)), 1)
            self.assertGreater(len(_collect_components(visuals_block, dcc.Graph)), 5)

            downloads = glob.glob(os.path.join(paths_store["run_dir"], "downloads", "*.zip"))
            self.assertEqual(len(downloads), 1)
            with zipfile.ZipFile(downloads[0]) as archive:
                self.assertIsNone(archive.testzip())
                members = archive.namelist()
                self.assertIn("svbenchmark_output/circos_dtp_vs_ptp.json", members)
                self.assertIn("svbenchmark_output/svbenchmark.distances.gz", members)
                self.assertIn("tables/tables.xlsx", members)
                self.assertTrue(any(name.endswith(".png") and "Circos" in name for name in members))
                self.assertTrue(any(name.endswith(".html") and "Circos" in name for name in members))

            # 2) Visualization example workflow
            vis_status, vis_files, copied_path, vis_run_dir, vis_opts, svtype_default, vis_json, viz_sel = (
                load_vis_ex(1, "svbenchmark")
            )
            _track_run_dir(vis_run_dir)
            self.assertIn("loaded successfully", _flatten_text(vis_status))
            self.assertIn("svbenchmark.falsepositives.vcf.gz", _flatten_text(vis_files))
            self.assertTrue(os.path.exists(copied_path))
            with open(paths_store["report"], encoding="utf-8") as actual, open(
                os.path.join(FULL_EXAMPLE, "svbenchmark.report"), encoding="utf-8"
            ) as expected:
                self.assertEqual(actual.read(), expected.read())
            self.assertTrue({"ALL", "DEL", "DUP", "INS"} <= {o["value"] for o in vis_opts})
            self.assertEqual(svtype_default, "ALL")
            self.assertEqual(vis_json["path"], copied_path)
            self.assertEqual(vis_json["source"], "svbenchmark")
            self.assertEqual(len(json.loads(vis_json["data"])["SVTYPE"]), counts["FP"])
            self.assertEqual(viz_sel, "basic")

            # 3) Metrics example workflow
            met_status, tru_out, eval_out, svb_out = load_met_ex(1, "svbenchmark")
            self.assertNotIn("Error", _flatten_text(met_status))
            self.assertGreaterEqual(len(_collect_components(svb_out, dash_table.DataTable)), 1)
            self.assertEqual(len(_collect_components(svb_out, dcc.Graph)), 3)
        finally:
            after = _snapshot_output_dirs()
            for new_dir in after - before:
                _track_run_dir(new_dir)


    def test_08_full_genome_circos_records_and_filters(self):
        with open(os.path.join(FULL_EXAMPLE, "manifest.json")) as source:
            manifest = json.load(source)
        data = build_svbenchmark_circos_data(
            [(os.path.join(FULL_EXAMPLE, "derived_dtp.vcf.gz"), "DTP"),
             (os.path.join(FULL_EXAMPLE, "derived_ptp.vcf.gz"), "PTP")],
            manifest["contig_lengths"],
        )
        contigs = {item["id"] for item in data["layout"]}
        counts = {track["name"]: len(track["data"]) for track in data["tracks"]}
        self.assertEqual(counts, {key: manifest["counts"][key] for key in ("DTP", "PTP")})
        self.assertTrue({"chr1", "chr10", "chr20", "chrX"} <= contigs)
        for track in data["tracks"]:
            self.assertEqual(
                {record["chrom"] for record in track["data"]},
                set(manifest["category_contigs"][track["name"]]),
            )
        all_types = {r["svtype"] for track in data["tracks"] for r in track["data"]}
        histogram = svbenchmark_circos_figure(data, contigs, all_types, ["DTP", "PTP"])
        actual = {
            (category, svtype, chrom, start, end): count
            for trace in histogram.data if trace.type == "barpolar"
            for chrom, start, end, count, category, svtype in trace.customdata
        }
        expected_bins = Counter()
        for track in data["tracks"]:
            for row in track["data"]:
                chrom, pos = row["chrom"], row["pos"]
                bin_end = math.ceil(pos / 10_000_000) * 10_000_000
                key = (track["name"], row["svtype"], chrom, bin_end - 9_999_999,
                       min(bin_end, manifest["contig_lengths"][chrom]))
                expected_bins[key] += 1
        self.assertEqual(actual, expected_bins)
        self.assertEqual(sum(actual.values()), counts["DTP"] + counts["PTP"])
        filtered_histogram = svbenchmark_circos_figure(data, ["chr1"], ["INS"], ["PTP"])
        filtered_bars = [bar for trace in filtered_histogram.data if trace.type == "barpolar" for bar in trace.customdata]
        self.assertTrue(filtered_bars)
        self.assertEqual(sum(bar[3] for bar in filtered_bars),
                         sum(count for key, count in actual.items() if key[:3] == ("PTP", "INS", "chr1")))
        self.assertTrue(all((bar[4], bar[5], bar[0]) == ("PTP", "INS", "chr1") for bar in filtered_bars))

        full_figure = svbenchmark_circos_figure(data, contigs, all_types, ["DTP", "PTP"], view="points")
        marker_traces = [trace for trace in full_figure.data if trace.mode == "markers"]
        radii = {trace.name: math.hypot(trace.x[0], trace.y[0]) for trace in marker_traces}
        self.assertEqual(len(radii), len({round(radius, 8) for radius in radii.values()}))
        self.assertEqual(sum(len(trace.x) for trace in marker_traces), counts["DTP"] + counts["PTP"])
        self.assertLess(radii["DTP · DEL"], radii["PTP · DEL"])
        self.assertLess(radii["PTP · INS"], radii["DTP · DEL"])

        figure = svbenchmark_circos_figure(data, ["chr1"], ["DEL"], ["PTP"], view="points")
        points = [
            tuple(row) for trace in figure.data if trace.mode == "markers" for row in trace.customdata
        ]
        expected = [
            ("chr1", str(r["pos"]), str(r["end"]) if r["end"] is not None else "Unavailable", "DEL",
             str(r["svlen"]) if r["svlen"] is not None else "Unavailable", "PTP")
            for track in data["tracks"] if track["name"] == "PTP"
            for r in track["data"] if r["chrom"] == "chr1" and r["svtype"] == "DEL"
        ]
        self.assertTrue(expected)
        self.assertCountEqual(points, expected)
        filtered_trace = next(trace for trace in figure.data if trace.mode == "markers")
        self.assertAlmostEqual(math.hypot(filtered_trace.x[0], filtered_trace.y[0]), radii["PTP · DEL"])

        with tempfile.TemporaryDirectory() as tmp:
            path = os.path.join(tmp, "upload.vcf")
            with open(path, "w", encoding="utf-8") as output:
                output.write(
                    '##contig=<assembly="example,reference",length=500,ID=chrUn>\n'
                    '##contig=<ID=chr1,length=100>\n'
                    'chrUn\t10\t.\tA\tAT\t10\tPASS\t.\n'
                    'chrUn\t10\t.\tAT\tA\t15\tPASS\t.\n'
                    'chr1\t120\t.\tAT\tA\t15\tPASS\t.\n'
                    'chr2\t0\t.\tA\tAT\t10\tPASS\t.\n'
                )
            upload = build_svbenchmark_circos_data([(path, "Uploaded variants")])
        self.assertEqual(
            {item["id"]: (item["len"], item["reference_length_known"]) for item in upload["layout"]},
            {"chrUn": (500, True), "chr1": (121, False)},
        )
        upload_figure = svbenchmark_circos_figure(upload, ["chrUn"], ["DEL", "INS"], ["Uploaded variants"], view="points")
        deletion, insertion = (trace for trace in upload_figure.data if trace.mode == "markers")
        self.assertEqual(deletion.customdata[0][:2], insertion.customdata[0][:2])
        self.assertNotAlmostEqual(math.hypot(deletion.x[0], deletion.y[0]), math.hypot(insertion.x[0], insertion.y[0]))
        self.assertAlmostEqual(math.atan2(deletion.y[0], deletion.x[0]), math.atan2(insertion.y[0], insertion.x[0]))


    def test_09_full_genome_plot_chromosome_coverage(self):
        from layouts.visualize_functions import plot_clustergram, plot_manhattan, plot_sankey, plot_vcf_data

        full = os.path.join(FULL_EXAMPLE, "manifest.json")
        with open(full) as source:
            category_contigs = json.load(source)["category_contigs"]
        with tempfile.TemporaryDirectory() as run_dir:
            report = os.path.join(run_dir, "svbenchmark.report")
            shutil.copy2(os.path.join(FULL_EXAMPLE, "svbenchmark.report"), report)
            pairs = {
                key: os.path.join(FULL_EXAMPLE, file)
                for key, file in (
                    ("dtp", "derived_dtp.vcf.gz"), ("ptp", "derived_ptp.vcf.gz"),
                    ("fp", "svbenchmark.falsepositives.vcf.gz"), ("fn", "svbenchmark.falsenegatives.vcf.gz"),
                )
            }
            _, comparison = build_svbenchmark_comparison_outputs(dict(report=report, **pairs), create_exports=False)
            graphs = [g.figure for g in _collect_components(comparison, dcc.Graph)]

        matched = set(category_contigs["DTP"] + category_contigs["PTP"])
        errors = set(category_contigs["FP"] + category_contigs["FN"])
        comparison_sankey = next(fig for fig in graphs if any(t.type == "sankey" for t in fig.data))
        self.assertEqual(
            {label.split()[0] for label in comparison_sankey.data[0].node.label if label.startswith("chr")},
            matched,
        )

        def heatmap_labels(figures):
            return {label for fig in figures if any(t.type == "heatmap" for t in fig.data)
                    for axis in fig.layout if axis.startswith("yaxis")
                    for label in (fig.layout[axis].ticktext or ())}

        self.assertEqual(heatmap_labels(graphs), matched)
        comp_manhattan = next(fig for fig in graphs if "Manhattan" in (fig.layout.title.text or ""))
        self.assertEqual(set(comp_manhattan.layout.xaxis.ticktext), matched)
        for group, expected in (("TP (DTP vs PTP)", matched), ("FP vs FN", errors)):
            bars = next(fig for fig in graphs if (fig.layout.title.text or "").startswith(
                f"{group} — Chromosome-wise Distribution"
            ))
            self.assertEqual({f"chr{chrom}" for trace in bars.data for chrom in trace.x}, expected)

        fp = set(category_contigs["FP"])
        df = load_vcf_dataframe(pairs["fp"], "svbenchmark")
        single_type = plot_clustergram(df, selected_svtype="DEL", all_chromosomes=True).figure.data[0]
        self.assertEqual(tuple(single_type.x), ("DEL",))
        expected_dels = df[df["SVTYPE"] == "DEL"].groupby("CHROM").size()
        self.assertEqual(
            {chrom: row[0] for chrom, row in zip(single_type.y, single_type.z)},
            {chrom: expected_dels.get(chrom.removeprefix("chr"), 0) for chrom in fp},
        )
        single_chrom = plot_clustergram(df, ["chr1"], selected_svtype="DEL", all_chromosomes=True).figure.data[0]
        self.assertEqual(tuple(single_chrom.y), ("chr1",))
        self.assertEqual(single_chrom.z[0][0], expected_dels["1"])

        for component in (
            plot_sankey(df.copy(), all_chromosomes=True),
            plot_manhattan(df.copy(), None, 6, scaled_qual_label=True),
            plot_clustergram(df.copy(), all_chromosomes=True),
            plot_vcf_data(df.copy(), all_chromosomes=True),
        ):
            figures = [g.figure for g in _collect_components(html.Div(component), dcc.Graph)]
            labels = set()
            for fig in figures:
                if any(t.type == "sankey" for t in fig.data):
                    labels.update(label for label in fig.data[0].node.label if label.startswith("chr"))
                if "Manhattan" in (fig.layout.title.text or ""):
                    labels.update(fig.layout.xaxis.ticktext)
                if (fig.layout.title.text or "").startswith("Chromosome-Wise"):
                    labels.update(chrom for trace in fig.data for chrom in trace.x)
            self.assertEqual(labels | heatmap_labels(figures), fp)


if __name__ == "__main__":
    unittest.main(verbosity=2)

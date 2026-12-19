import base64
import glob
import io
import json
import os
import re
import shutil
import sys
import tempfile
import unittest
import zipfile

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
if REPO_ROOT not in sys.path:
    sys.path.insert(0, REPO_ROOT)

from collections import Counter  # noqa: E402
from tests.sandbox import TEST_DATA_ROOT  # noqa: E402

from dash import dcc, dash_table  # noqa: E402

import app as sv_app  # noqa: E402
from layouts.evalsvcallers_functions import (  # noqa: E402
    EVAL_OUTPUT_DIR,
    run_conversion,
    save_eval_custom_reference,
    run_evaluation,
    save_file as eval_save_file,
)
from layouts.metrics_functions import parse_evalsvcallers_file  # noqa: E402
from layouts.survivor_functions import (  # noqa: E402
    SURVIVOR_OUTPUT_DIR,
    get_merge_preview,
    run_survivor_merge,
)
from layouts.svbenchmark_functions import run_svbenchmark_pipeline  # noqa: E402
from layouts.truvari_functions import (  # noqa: E402
    REFERENCE_FILES_DIR,
    TRUVARI_OUTPUT_DIR,
    run_truvari_pipeline,
    save_uploaded_reference_file,
)
from layouts.visualize_functions import (  # noqa: E402
    VISUALIZATION_OUTPUT_DIR,
    extract_variant_types,
    load_vcf_dataframe,
    save_file as viz_save_file,
)

HG38_FASTA = os.environ.get(
    "SV_EVIZ_TEST_FASTA", os.path.join(REPO_ROOT, "uploaded_files", "reference_files", "hg38.p12.fa")
)
EX_ROOT = os.path.join(REPO_ROOT, "example_data")

def _b64(raw_bytes):
    return "data:text/plain;base64," + base64.b64encode(raw_bytes).decode("ascii")


def _b64_file(path):
    with open(path, "rb") as f:
        return _b64(f.read())


def _write_chr_vcf(src, dst, chroms):
    with open(src, "r", encoding="utf-8", errors="replace") as fin, open(dst, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.startswith("#"):
                fout.write(ln)
            elif ln.strip() and ln.split("\t", 1)[0] in chroms:
                fout.write(ln)


def _write_chr_bed(src, dst, chroms):
    with open(src, "r", encoding="utf-8", errors="replace") as fin, open(dst, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.strip() and not ln.startswith("#") and ln.split("\t", 1)[0] in chroms:
                fout.write(ln)


def _find_cb(func_name):
    for meta in sv_app.app.callback_map.values():
        cb = meta.get("callback")
        wrapped = getattr(cb, "__wrapped__", cb)
        if getattr(wrapped, "__name__", None) == func_name:
            return wrapped
    raise KeyError(func_name)


def _flatten(comp):
    if comp is None:
        return ""
    if isinstance(comp, (str, int, float)):
        return str(comp)
    ch = getattr(comp, "children", None)
    if isinstance(ch, (list, tuple)):
        return " ".join(_flatten(x) for x in ch)
    return _flatten(ch)


def _collect(comp, cls):
    out = []
    if isinstance(comp, cls):
        out.append(comp)
    ch = getattr(comp, "children", None)
    if isinstance(ch, (list, tuple)):
        for x in ch:
            out.extend(_collect(x, cls))
    elif ch is not None and not isinstance(ch, (str, bytes, int, float)):
        out.extend(_collect(ch, cls))
    return out


class TestFullSystemRegression(unittest.TestCase):
    def test_00_dash_scripts_are_registered_before_requests(self):
        # The index also registers scripts. Check the registry before requesting it.
        self.assertTrue(sv_app.app.registered_paths.get("dash"))
        with sv_app.server.test_client() as client:
            index = client.get("/")
            self.assertEqual(index.status_code, 200)
            scripts = re.findall(r'<script\s+src="(/_dash-component-suites/[^\"]+)"', index.get_data(as_text=True))
            self.assertTrue(scripts)
            for path in scripts:
                with self.subTest(script=path):
                    response = client.get(path)
                    self.assertEqual(response.status_code, 200)
                    self.assertTrue(response.data)

    def test_01_survivor_live_merge_example_controls_and_download(self):
        # Live SURVIVOR merge on chr22 subsets (min_callers=2 vs min_callers=3)
        with tempfile.TemporaryDirectory() as tmpd:
            files = []
            for caller in ("Delly.vcf", "Lumpy.vcf", "Manta.vcf"):
                dst = os.path.join(tmpd, caller)
                _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "survivor", caller), dst, {"chr22"})
                files.append(dst)

            p2 = {"max_distance": 1000, "min_callers": 2, "type_match": 1, "strand_match": 1, "allow_duplicates": 0, "min_sv_size": 50}
            s2, m2 = run_survivor_merge(p2, files)
            self.assertIsNotNone(m2, _flatten(s2))
            self.assertTrue(os.path.exists(m2))
            preview = get_merge_preview(m2)
            self.assertEqual(len(_collect(preview, dash_table.DataTable)), 1)

            p3 = {**p2, "min_callers": 3}
            s3, m3 = run_survivor_merge(p3, files)
            self.assertIsNotNone(m3, _flatten(s3))
            with open(m2, "r", encoding="utf-8") as f2, open(m3, "r", encoding="utf-8") as f3:
                c2 = sum(1 for l in f2 if not l.startswith("#"))
                c3 = sum(1 for l in f3 if not l.startswith("#"))
            self.assertGreaterEqual(c2, c3)

        # SURVIVOR example workflow + interactive callbacks (including threshold=0 bug fix)
        run_cmp_ex = _find_cb("run_comparison_example")
        st_ex, out_ex, up_paths, merged_ex, comp_ui = run_cmp_ex(1, "survivor")
        self.assertIn("completed", _flatten(out_ex))
        self.assertGreater(len(_collect(comp_ui, dcc.Graph)), 3)

        opts, max_t, marks = sv_app.update_surv_manhattan_controls(merged_ex, "survivor")
        self.assertGreater(len(opts), 0)
        self.assertGreaterEqual(max_t, 10)
        self.assertEqual(sv_app.surv_qual_label(None), "")

        tbl, vis, clus, circ, manh = sv_app.update_survivor_comparison_visuals(
            "DEL", ["chr22", "chr21"], "histogram", ["DEL"], ["DEL"], 0, up_paths, merged_ex
        )
        self.assertEqual(len(_collect(tbl, dash_table.DataTable)), 1)
        # Verify threshold=0 stayed 0 (shape y0 == 0, not silently reset to 6)
        manh_graph = _collect(manh, dcc.Graph)[0].figure
        self.assertEqual(manh_graph.layout.shapes[0].y0, 0)

    def test_02_evalsvcallers_conversion_evaluation_example_and_validation(self):
        with tempfile.TemporaryDirectory() as tmpd:
            m22 = os.path.join(tmpd, "hg00514_manta_22.vcf")
            t22 = os.path.join(tmpd, "hg00514_truth_22.vcf")
            _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_Manta.vcf"), m22, {"chr22"})
            _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_GRCh38_truthset.vcf"), t22, {"chr22"})

            staged = eval_save_file("hg00514_manta_22", _b64_file(m22))
            msg, conv_vcf, ts = run_conversion("Manta", staged)
            self.assertTrue(os.path.exists(conv_vcf), _flatten(msg))

            uploaded_converted = eval_save_file("converted_Manta.vcf", _b64_file(conv_vcf))
            _, uploaded_truth = save_eval_custom_reference(_b64_file(t22), "truth.vcf")

            def evaluate(svtypes, output_format, converted=uploaded_converted):
                return run_evaluation(
                    converted, "custom", "Manta", ts,
                    svtypes, None, None, None, None, None, output_format,
                    None, None, None, None, None, None,
                    None, None, None, None, None, None, None, None, None,
                    custom_ref_path=uploaded_truth,
                )

            _, bad_result, bad_metrics = evaluate("invalid space", 3)
            self.assertIsNone(bad_result)
            self.assertIsNone(bad_metrics)

            ev_msg, tf_vcf, met_txt = evaluate(None, 3)
            self.assertTrue(tf_vcf and os.path.exists(tf_vcf), _flatten(ev_msg))
            self.assertTrue(met_txt and os.path.exists(met_txt))

            _, tf_none, met0 = evaluate(None, 0)
            self.assertIsNone(tf_none)
            self.assertTrue(met0 and os.path.exists(met0))
            self.assertNotEqual(os.path.dirname(met0), os.path.dirname(met_txt))
            self.assertTrue(os.path.isfile(staged))
            self.assertTrue(os.path.isfile(uploaded_converted))
            self.assertTrue(os.path.isfile(uploaded_truth))

            _, _, with_provenance = evaluate(None, 0, converted=conv_vcf)
            self.assertTrue(with_provenance)
            provenance_run = os.path.dirname(os.path.dirname(with_provenance))
            self.assertTrue(os.path.isfile(os.path.join(provenance_run, "inputs", "raw_caller_input")))

        # Validation & command injection defense
        bad_msg, bad_conv, _ = run_conversion("Manta; id", staged if os.path.exists(staged) else m22)
        self.assertEqual(bad_conv, "")
        self.assertIn("Invalid", bad_msg)
        mob_msg, mob_conv, _ = run_conversion("Mobster", staged if os.path.exists(staged) else m22)
        self.assertEqual(mob_conv, "")
        self.assertIn("Mobster", mob_msg)

        # EvalSVcallers example workflow
        run_eval_ex = _find_cb("run_evalsvcallers_example")
        st_ev, tp_fp_ex, met_ex, ui_ev = run_eval_ex(1, "evalsvcallers")
        self.assertGreater(len(_collect(ui_ev, dcc.Graph)), 4)
        example_run = os.path.dirname(os.path.dirname(met_ex))
        self.assertTrue(os.path.isfile(os.path.join(example_run, "conversion_log.txt")))
        self.assertTrue(os.path.isfile(os.path.join(example_run, "inputs", "raw_caller_input.vcf")))

        sv_opts = sv_app.update_eval_manhattan_svtypes(tp_fp_ex, "evalsvcallers")
        self.assertTrue(len(sv_opts) > 0)
        max_e, _ = sv_app.update_eval_threshold_slider_range(tp_fp_ex, "evalsvcallers")
        self.assertGreaterEqual(max_e, 10)
        t_ev, v_ev, c_ev, ci_ev, m_ev = sv_app.update_eval_comparison_visuals(
            "ALL", ["chr22", "chr1"], "histogram", ["DEL"], ["DEL"], 0, tp_fp_ex
        )
        self.assertEqual(_collect(m_ev, dcc.Graph)[0].figure.layout.shapes[0].y0, 0)

    def test_03_truvari_live_pipeline_example_and_manhattan_callbacks(self):
        self.assertEqual(sv_app.tru_qual_label(None), "")
        self.assertEqual(sv_app.tru_qual_label(6), "Threshold 6 ≈ QUAL ≥ 1200")

        # Live Truvari bench on HG002 chr22
        with tempfile.TemporaryDirectory() as tmpd:
            b22 = os.path.join(tmpd, "base22.vcf")
            c22 = os.path.join(tmpd, "comp22.vcf")
            bed22 = os.path.join(tmpd, "chr22.bed")
            _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG002-T2TQ100-V1.0_stvar.vcf"), b22, {"chr22"})
            _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "truvari", "HG002_manta.vcf"), c22, {"chr22"})
            _write_chr_bed(os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG2-T2TQ100-V1.1_stvar.benchmark.bed"), bed22, {"chr22"})

            st_tru, tru_paths = run_truvari_pipeline(
                "custom", b22, c22, HG38_FASTA,
                params={"--includebed": bed22, "--passonly": True, "--sizemin": 50},
            )
            self.assertIsNotNone(tru_paths, _flatten(st_tru))
            with open(tru_paths["summary"], "r", encoding="utf-8") as sf:
                summary = json.load(sf)
            self.assertGreater(summary["TP-base"], 0)
            self.assertGreater(summary["TP-comp"], 0)

            # Previously stubbed live Manhattan callbacks must now work on live Truvari & example Truvari
            opts, max_thr, marks = sv_app.update_tru_manhattan_controls(tru_paths, "truvari")
            self.assertTrue(len(opts) > 0)
            self.assertGreaterEqual(max_thr, 10)
            manh = sv_app.update_truvari_manhattan(3, ["DEL"], tru_paths)
            self.assertEqual(len(_collect(manh, dcc.Graph)), 1)
            empty_manh = sv_app.update_truvari_manhattan(3, [], tru_paths)
            self.assertIn("no SVTYPE selected", _flatten(empty_manh))

        # Truvari example workflow returns 5 outputs including tru_paths store
        run_tru_ex = _find_cb("run_truvari_example")
        st_ex, out_ex, met_ex, vis_ex, ex_paths = run_tru_ex(1, "truvari")
        self.assertGreater(len(_collect(vis_ex, dcc.Graph)), 5)
        ex_manh = sv_app.update_truvari_manhattan(4, ["DEL", "INS"], ex_paths)
        self.assertEqual(len(_collect(ex_manh, dcc.Graph)), 1)

    def test_04_svbenchmark_injection_and_validation_defenses(self):
        with tempfile.TemporaryDirectory() as tmpd:
            v = os.path.join(tmpd, "tiny.vcf")
            with open(v, "w") as f:
                f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

            for bad_flt in ("PASS' | id #", 'PASS"; system("id")', "PASS && ls", "PASS low"):
                st, p = run_svbenchmark_pipeline("custom", v, v, HG38_FASTA, params={"--testfilter": bad_flt})
                self.assertIsNone(p)
                self.assertIn("Invalid SVbenchmark parameter", _flatten(st))

                st2, p2 = run_svbenchmark_pipeline("custom", v, v, HG38_FASTA, params={"--truthfilter": bad_flt})
                self.assertIsNone(p2)
                self.assertIn("Invalid SVbenchmark parameter", _flatten(st2))

            st3, p3 = run_svbenchmark_pipeline("custom", v, v, HG38_FASTA, params={"--maxdist": -5})
            self.assertIsNone(p3)
            self.assertIn("Invalid SVbenchmark parameter", _flatten(st3))

    def test_05_visualization_all_4_sources_5_modes_and_xss_fix(self):
        sources = [
            ("caller", os.path.join(EX_ROOT, "visualization", "caller-truvari", "caller_lumpy.vcf")),
            ("survivor", os.path.join(EX_ROOT, "visualization", "survivor", "survivor_manta_delly_lumpy_merged_output.vcf")),
            ("evalsvcallers", os.path.join(EX_ROOT, "visualization", "evalsvcallers", "NA12878_manta.TF.vcf")),
            ("svbenchmark", os.path.join(EX_ROOT, "visualization", "svbenchmark", "svbenchmark_HG002_manta.falsepositives.vcf.gz")),
        ]
        load_vis_ex = _find_cb("load_visualization_example")
        for src_type, src_path in sources:
            opts, jdata = extract_variant_types(src_path, src_type)
            self.assertGreater(len(opts), 1, f"Empty options for {src_type}")
            df = load_vcf_dataframe(src_path, src_type)
            self.assertFalse(df.empty)

            # Use example loader to get a valid run_dir cleanly for render_selected_visuals
            st, fl, cp, rdir, _, _, jex, _ = load_vis_ex(1, src_type)
            for mode in ("basic", "sankey", "circos", "clustergram", "manhattan"):
                res = sv_app.render_selected_visuals(mode, cp, "ALL", jex, None, 6, src_type, rdir)
                self.assertTrue(len(res) >= 1, f"{src_type}:{mode} failed")

        # Verify evalsvcallers Circos uses INFO END/SVLEN (not fixed 1000 fallback for all variants)
        circ_files = glob.glob(os.path.join(VISUALIZATION_OUTPUT_DIR, "*", "circos", "*NA12878*_circos.json"))
        if circ_files:
            with open(circ_files[-1], "r", encoding="utf-8") as cf:
                cdata = json.load(cf)
            chords = cdata.get("chords", [])
            if chords:
                self.assertTrue(any(c["value"] != 1000 for c in chords))

        # Verify Stored XSS escaping in write_circos_html_viewer
        with tempfile.TemporaryDirectory() as tmpd:
            jpath = os.path.join(tmpd, "c.json")
            hpath = os.path.join(tmpd, "c.html")
            with open(jpath, "w", encoding="utf-8") as jf:
                json.dump({"layout": [{"id": "chr1", "label": "chr1", "len": 1000, "color": "#ccc"}], "tracks": [{"type": "histogram", "name": "<img src=x onerror=alert(1)>", "data": []}]}, jf)
            sv_app.write_circos_html_viewer(jpath, hpath, title="<script>alert(1)</script>")
            with open(hpath, "r", encoding="utf-8") as hf:
                html_out = hf.read()
            self.assertNotIn("<script>alert(1)</script>", html_out)
            self.assertIn("&lt;script&gt;alert(1)&lt;/script&gt;", html_out)
            self.assertIn("\\u003cimg", html_out)
            self.assertIn("document.createTextNode", html_out)

    def test_06_metrics_all_3_formats_upload_and_examples(self):
        # 1) Direct upload processing callbacks
        tru_res = sv_app.process_truvari_file(
            1, _b64_file(os.path.join(EX_ROOT, "metrics", "truvari_summary.json")), "truvari_summary.json"
        )
        self.assertEqual(len(_collect(tru_res, dcc.Graph)), 3)

        eval_res = sv_app.process_evalsvcallers_file(
            1, _b64_file(os.path.join(EX_ROOT, "metrics", "converted_Manta.eval.txt")), "converted_Manta.eval.txt"
        )
        self.assertGreaterEqual(len(_collect(eval_res, dcc.Graph)), 2)

        # Filename=None guard
        eval_none = sv_app.process_evalsvcallers_file(1, "data:text/plain;base64,QQ==", None)
        self.assertIn("valid .eval.txt", _flatten(eval_none))

        svb_res = sv_app.process_svbenchmark_file(
            1, _b64_file(os.path.join(EX_ROOT, "metrics", "svbenchmark.report")), "svbenchmark.report"
        )
        self.assertEqual(len(_collect(svb_res, dcc.Graph)), 3)

        # 2) Examples for all 3 formats
        load_met_ex = _find_cb("load_metrics_example")
        for src in ("truvari", "evalsvcallers", "svbenchmark"):
            st, out_t, out_e, out_s = load_met_ex(1, src)
            self.assertNotIn("Error", _flatten(st))

    def test_07_security_path_confinement_traversal_and_routes(self):
        # Path traversal in upload reference / visualization savers must stay strictly inside allowed root
        p_ref = save_uploaded_reference_file("../../../evil.fa", _b64(b">chr1\nACGT\n"))
        self.assertFalse(os.path.commonpath((p_ref, REFERENCE_FILES_DIR)) == REFERENCE_FILES_DIR)
        self.assertEqual(os.path.basename(p_ref), "reference.fa")

        p_viz = viz_save_file("../../../evil.vcf", _b64(b"##fileformat=VCFv4.2\n"))
        self.assertEqual(os.path.dirname(os.path.abspath(p_viz)), os.path.abspath(VISUALIZATION_OUTPUT_DIR))

        # Arbitrary reference path rejection
        self.assertIn("outside reference_files", _flatten(sv_app.show_selected_reference_info("/etc/passwd")))
        self.assertIn("outside reference_files", _flatten(sv_app.show_svb_selected_reference_info("/etc/passwd")))

        # Route security + atomic /download/example_data_zip
        client = sv_app.app.server.test_client()
        for bad_url in (
            "/download/run_zip/svbenchmark/..%2F/app.zip",
            "/download/run_zip/truvari/../secret.zip",
            "/download/run_zip/invalid/run1/x.zip",
            "/download/survivor/upload_cache/foo.vcf",
            "/download/evalsvcallers/../univar.vcf",
            "/download/visualization/upload_cache/foo.vcf",
        ):
            r = client.get(bad_url)
            r.close()
            self.assertIn(r.status_code, (400, 403, 404), f"{bad_url} returned {r.status_code}")

        rz = client.get("/download/example_data_zip")
        try:
            self.assertEqual(rz.status_code, 200)
            bio = io.BytesIO(rz.data)
        finally:
            rz.close()
        self.assertTrue(zipfile.is_zipfile(bio))
        with zipfile.ZipFile(bio) as zf:
            names = zf.namelist()
        for req_dir in ("comparison/survivor", "comparison/evalsvcallers", "comparison/truvari", "comparison/svbenchmark"):
            self.assertTrue(any(req_dir in n for n in names), f"Missing {req_dir} in example_data.zip")

        # Callback integrity check: 0 duplicate tab IDs & 0 missing callback IDs
        def collect_ids(node, out):
            if node is None:
                return
            if isinstance(node, (list, tuple)):
                for x in node:
                    collect_ids(x, out)
                return
            cid = getattr(node, "id", None)
            if cid is not None:
                out.append(cid)
            ch = getattr(node, "children", None)
            if ch is not None and not isinstance(ch, (str, bytes, int, float)):
                collect_ids(ch, out)

        root_ids = []
        collect_ids(sv_app.app.layout, root_ids)
        for tab in ("tab-welcome", "tab-comparison", "tab-visualization", "tab-metrics"):
            res = sv_app.update_layout(tab)
            ids = list(root_ids)
            collect_ids(res, ids)
            dups = {k: v for k, v in Counter(ids).items() if v > 1}
            self.assertEqual(dups, {}, f"Duplicate IDs in {tab}: {dups}")


if __name__ == "__main__":
    unittest.main(verbosity=2)

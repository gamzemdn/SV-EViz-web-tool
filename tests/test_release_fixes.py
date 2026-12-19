import base64
import csv
import io
import os
from pathlib import Path
from types import SimpleNamespace
import unittest
from unittest.mock import patch
from zipfile import ZipFile

from tests.sandbox import TEST_DATA_ROOT

from dash import dash_table, dcc
from openpyxl import load_workbook
import plotly.graph_objects as go

import app as sv_app
from layouts.evalsvcallers_functions import save_file
from layouts.export_utils import create_run_export_package
from layouts.truvari_functions import get_reference_options, save_uploaded_reference_file
from layouts.workspace_storage import session_path


def encoded(data):
    return "data:text/plain;base64," + base64.b64encode(data).decode()


class TestReleaseFixes(unittest.TestCase):
    def test_private_files_follow_browser_session(self):
        server = sv_app.server
        owner, visitor = server.test_client(), server.test_client()
        shared = Path(sv_app.REFERENCE_FILES_DIR) / "same.fa"
        shared.write_text(">chr1\nACGT\n")

        with owner:
            owner.get("/")
            first = Path(save_uploaded_reference_file(shared.name, encoded(b">chr1\nAAAA\n")))
            first.with_suffix(".fa.fai").write_text("owner index")
            second = Path(save_uploaded_reference_file(shared.name, encoded(b">chr1\nCCCC\n")))
            run = Path(session_path(sv_app.EVAL_OUTPUT_DIR)) / "run_isolation"
            run.mkdir(parents=True)
            (run / "result.txt").write_text("owned output")
            archive, _ = create_run_export_package(run, [])
            raw_id = Path(save_file("owner.vcf", encoded(b"##fileformat=VCFv4.2\n"), raw=True)).name
            with patch.object(sv_app, "ctx", SimpleNamespace(triggered_id="convert-button")), patch.object(
                sv_app, "run_conversion", return_value=("retry later", "", "")
            ) as convert:
                _, state = sv_app.handle_upload_or_convert(
                    None, None, 1, None, None, None, None, "Manta", {"raw_id": raw_id}
                )
                convert.assert_called_once()
                self.assertIs(state, sv_app.dash.no_update)

        with visitor:
            visitor.get("/")
            other = Path(save_uploaded_reference_file(shared.name, encoded(b">chr1\nGGGG\n")))
            self.assertEqual(get_reference_options()[0]["value"], str(shared))
            with patch.object(sv_app, "ctx", SimpleNamespace(triggered_id="convert-button")), patch.object(
                sv_app, "run_conversion"
            ) as convert:
                sv_app.handle_upload_or_convert(
                    None, None, 1, "owner.vcf", None, None, None, "Manta", {"raw_id": raw_id}
                )
                convert.assert_not_called()

        self.assertEqual(first.read_bytes(), b">chr1\nAAAA\n")
        self.assertEqual(second.read_bytes(), b">chr1\nCCCC\n")
        self.assertEqual(other.read_bytes(), b">chr1\nGGGG\n")
        self.assertEqual(first.with_suffix(".fa.fai").read_text(), "owner index")
        self.assertEqual(shared.read_text(), ">chr1\nACGT\n")
        suffix = os.path.basename(archive)
        links = (f"/download/run_zip/evalsvcallers/{run.name}/{suffix}", f"/download/evalsvcallers/{run.name}/result.txt")
        for link in links:
            with owner.get(link) as response:
                self.assertEqual(response.status_code, 200)
                self.assertTrue(response.cache_control.private)
            with visitor.get(link) as response:
                self.assertEqual(response.status_code, 404)

    def test_eval_upload_validation_preserves_the_callback(self):
        with sv_app.server.test_client() as client:
            client.get("/")
            with patch.object(sv_app, "ctx", SimpleNamespace(triggered_id="eval-upload")):
                for content in ({"invalid": True}, "data:text/plain;base64,???"):
                    status, stores = sv_app.handle_upload_or_convert(
                        content, None, 0, "sample.vcf", None, None, None, "Manta", None
                    )
                    self.assertIn("Could not stage", status.children)
                    self.assertIsNone(stores)

    def test_exports_publish_independent_snapshots(self):
        run = TEST_DATA_ROOT / "test_exports"
        run.mkdir()
        (run / "results.txt").write_text("unaltered")
        table = dash_table.DataTable(data=[{"label": "=1+1", "count": -3}])
        first, _ = create_run_export_package(run, [table])
        fig = go.Figure(go.Bar(x=["calls"], y=[3]))
        second, _ = create_run_export_package(run, [dcc.Graph(figure=fig)])

        self.assertNotEqual(first, second)
        with ZipFile(first) as archive:
            self.assertIsNone(archive.testzip())
            csv_text = archive.read("tables/table_001.csv").decode()
            self.assertEqual(list(csv.reader(io.StringIO(csv_text)))[1], ["'=1+1", "-3"])
            with io.BytesIO(archive.read("tables/tables.xlsx")) as workbook_bytes:
                workbook = load_workbook(workbook_bytes)
                sheet = workbook.active
                self.assertEqual(sheet["A2"].value, "=1+1")
                self.assertEqual(sheet["A2"].data_type, "s")
                self.assertEqual(sheet["B2"].value, -3)
                workbook.close()
        with ZipFile(second) as archive:
            self.assertIsNone(archive.testzip())
            names = archive.namelist()
            self.assertTrue(any(name.startswith("figures/") and name.endswith(".html") for name in names))
            png = next(name for name in names if name.startswith("figures/") and name.endswith(".png"))
            self.assertTrue(archive.read(png).startswith(b"\x89PNG"))
            self.assertFalse(any(name.startswith(("tables/", "downloads/")) for name in names))
            self.assertEqual(archive.read("results.txt"), b"unaltered")

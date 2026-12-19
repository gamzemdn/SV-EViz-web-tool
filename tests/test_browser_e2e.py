import base64
import io
import json
import os
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import unittest
import zipfile

import requests
import websocket

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
EX_ROOT = os.path.join(REPO_ROOT, "example_data")
FULL_SVB = os.path.join(EX_ROOT, "comparison", "svbenchmark", "full_genome")
HG38_FASTA = os.environ.get(
    "SV_EVIZ_TEST_FASTA", os.path.join(REPO_ROOT, "uploaded_files", "reference_files", "hg38.p12.fa")
)
HG38_FAI = HG38_FASTA + ".fai"

PYTHON_BIN = sys.executable


def _free_port():
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


def _write_chr_vcf(src, dst, chroms, *, eval_output=False):
    with open(src, "r", encoding="utf-8", errors="replace") as fin, open(dst, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.startswith("#"):
                fout.write(ln)
            elif ln.strip():
                chromosome = ln.split("\t", 1)[0]
                if eval_output:
                    chromosome = chromosome.split(" ", 1)[-1]
                if chromosome in chroms:
                    fout.write(ln)


def _write_chr_bed(src, dst, chroms):
    with open(src, "r", encoding="utf-8", errors="replace") as fin, open(dst, "w", encoding="utf-8") as fout:
        for ln in fin:
            if ln.strip() and not ln.startswith("#") and ln.split("\t", 1)[0] in chroms:
                fout.write(ln)


class ChromeCDP:
    def __init__(self, base_url):
        self.base_url = base_url
        self.cdp_port = _free_port()
        self.user_dir = tempfile.mkdtemp(prefix="chrome_cdp_")
        self.proc = subprocess.Popen(
            [
                "google-chrome",
                "--headless=new",
                "--no-sandbox",
                "--disable-gpu",
                f"--remote-debugging-port={self.cdp_port}",
                "--remote-allow-origins=*",
                f"--user-data-dir={self.user_dir}",
                "--window-size=1440,1100",
                base_url,
            ],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )
        self.ws = None
        self._msg_id = 0
        self.js_exceptions = []
        self.console_errors = []
        self.http_500s = []

        deadline = time.time() + 25
        ws_url = None
        while time.time() < deadline:
            try:
                r = requests.get(f"http://127.0.0.1:{self.cdp_port}/json/list", timeout=1)
                targets = [t for t in r.json() if t.get("type") == "page"]
                if targets:
                    ws_url = targets[0]["webSocketDebuggerUrl"]
                    break
            except Exception:
                pass
            time.sleep(0.2)
        if not ws_url:
            self.close()
            raise RuntimeError("Failed to connect to headless Chrome CDP page target")

        try:
            self.ws = websocket.create_connection(ws_url, timeout=60)
            self.call("Page.enable")
            self.call("Runtime.enable")
            self.call("DOM.enable")
            self.call("Network.enable")
        except Exception:
            self.close()
            raise

    def _record_event(self, msg):
        method = msg.get("method")
        params = msg.get("params", {})
        if method == "Runtime.exceptionThrown":
            det = params.get("exceptionDetails", {})
            exc = det.get("exception", {}).get("description") or det.get("text")
            self.js_exceptions.append(str(exc))
        elif method == "Runtime.consoleAPICalled" and params.get("type") == "error":
            args = [str(a.get("value") or a.get("description") or "") for a in params.get("args", [])]
            txt = " ".join(args)
            if "favicon.ico" not in txt:
                self.console_errors.append(txt)
        elif method == "Network.responseReceived":
            resp = params.get("response", {})
            if int(resp.get("status", 0)) >= 500:
                self.http_500s.append((resp.get("status"), resp.get("url")))

    def call(self, method, params=None):
        self._msg_id += 1
        mid = self._msg_id
        self.ws.send(json.dumps({"id": mid, "method": method, "params": params or {}}))
        while True:
            raw = self.ws.recv()
            msg = json.loads(raw)
            if msg.get("id") == mid:
                if "error" in msg:
                    raise RuntimeError(f"CDP {method} error: {msg['error']}")
                return msg.get("result", {})
            self._record_event(msg)

    def eval_js(self, expr):
        res = self.call(
            "Runtime.evaluate",
            {"expression": expr, "returnByValue": True, "awaitPromise": True},
        )
        if "exceptionDetails" in res:
            raise AssertionError(f"JS eval error: {res['exceptionDetails']}")
        return res.get("result", {}).get("value")

    def wait_for_js(self, expr, timeout=90, desc="condition"):
        deadline = time.time() + timeout
        last_val = None
        while time.time() < deadline:
            last_val = self.eval_js(expr)
            if last_val:
                return last_val
            time.sleep(0.25)
        raise TimeoutError(f"Timed out waiting for {desc} (last={last_val!r})")

    def click(self, selector, timeout=20):
        self.wait_for_js(
            f"Boolean(document.querySelector({json.dumps(selector)}))",
            timeout=timeout,
            desc=f"element {selector}",
        )
        self.eval_js(
            f"""(() => {{
                const el = document.querySelector({json.dumps(selector)});
                el.scrollIntoView({{block: 'center'}});
                el.click();
            }})()"""
        )

    def click_tab(self, label_text):
        self.wait_for_js(
            f"""(() => {{
                const tabs = Array.from(document.querySelectorAll('#main-tabs .nav-link'));
                const t = tabs.find(el => el.textContent.trim() === {json.dumps(label_text)});
                if (!t) return false;
                t.click();
                return true;
            }})()""",
            timeout=20,
            desc=f"tab {label_text}",
        )

    def select_radio(self, container_id, value):
        val_str = str(value)
        label_aliases = [val_str.strip().lower()]
        if label_aliases[0] == "true":
            label_aliases.append("yes")
        elif label_aliases[0] == "false":
            label_aliases.append("no")
        phrase = label_aliases[0].replace("_", " ")
        self.wait_for_js(
            f"""(() => {{
                const container = document.getElementById({json.dumps(container_id)});
                if (!container) return false;
                let r = container.querySelector('input[type="radio"][value=' + {json.dumps(val_str)} + ']');
                if (!r) {{
                    const aliases = {json.dumps(label_aliases)};
                    const ph = {json.dumps(phrase)};
                    const labels = Array.from(container.querySelectorAll('label'));
                    let lbl = labels.find(l => aliases.includes(l.textContent.trim().toLowerCase()));
                    if (!lbl && ph.length >= 4) {{
                        lbl = labels.find(l => l.textContent.trim().toLowerCase().includes(ph));
                    }}
                    if (lbl) {{
                        r = lbl.querySelector('input[type="radio"]');
                        if (!r && lbl.htmlFor) r = document.getElementById(lbl.htmlFor);
                        if (!r) {{
                            lbl.scrollIntoView({{block: 'center'}});
                            lbl.click();
                            return true;
                        }}
                    }}
                }}
                if (!r) return false;
                r.scrollIntoView({{block: 'center'}});
                r.click();
                return Boolean(r.checked);
            }})()""",
            timeout=20,
            desc=f"radio #{container_id}={value}",
        )

    def set_input(self, input_id, value):
        self.wait_for_js(
            f"Boolean(document.getElementById({json.dumps(input_id)}))",
            timeout=15,
            desc=f"input #{input_id}",
        )
        self.eval_js(
            f"""(() => {{
                const el = document.getElementById({json.dumps(input_id)});
                const setter = Object.getOwnPropertyDescriptor(window.HTMLInputElement.prototype, 'value').set;
                setter.call(el, {json.dumps(str(value))});
                el.dispatchEvent(new Event('input', {{bubbles: true}}));
                el.dispatchEvent(new Event('change', {{bubbles: true}}));
                el.dispatchEvent(new Event('blur', {{bubbles: true}}));
            }})()"""
        )

    def select_dropdown_option(self, container_id, option_text):
        self.wait_for_js(
            f"Boolean(document.querySelector('#{container_id} .Select-control, #{container_id} input'))",
            timeout=20,
            desc=f"dropdown #{container_id}",
        )
        deadline = time.time() + 15
        clicked = False
        while time.time() < deadline:
            clicked = self.eval_js(
                f"""(() => {{
                    const container = document.getElementById({json.dumps(container_id)});
                    if (!container) return false;
                    let opts = Array.from(container.querySelectorAll('.Select-option, .VirtualizedSelectOption'));
                    if (opts.length === 0) {{
                        const ctrl = container.querySelector('.Select-control');
                        if (ctrl) ctrl.dispatchEvent(new MouseEvent('mousedown', {{bubbles: true, cancelable: true}}));
                        opts = Array.from(container.querySelectorAll('.Select-option, .VirtualizedSelectOption'));
                    }}
                    const target = {json.dumps(option_text)};
                    const match = opts.find(o => o.textContent.trim() === target) || opts.find(o => o.textContent.includes(target));
                    if (!match) return false;
                    match.dispatchEvent(new MouseEvent('mousedown', {{bubbles: true, cancelable: true}}));
                    match.click();
                    return true;
                }})()"""
            )
            if clicked:
                break
            time.sleep(0.25)
        if not clicked:
            self.eval_js(
                f"""(() => {{
                    const inp = document.querySelector('#{container_id} input');
                    if (inp) inp.focus();
                }})()"""
            )
            time.sleep(0.15)
            self.call("Input.insertText", {"text": option_text})
            time.sleep(0.2)
            self.call("Input.dispatchKeyEvent", {"type": "keyDown", "key": "Enter", "code": "Enter", "windowsVirtualKeyCode": 13})
            self.call("Input.dispatchKeyEvent", {"type": "keyUp", "key": "Enter", "code": "Enter", "windowsVirtualKeyCode": 13})

    def upload_files(self, upload_id, file_paths):
        self.wait_for_js(
            f"Boolean(document.querySelector('#{upload_id} input[type=\"file\"]'))",
            timeout=20,
            desc=f"upload input #{upload_id}",
        )
        doc = self.call("DOM.getDocument", {"depth": -1})
        root_id = doc["root"]["nodeId"]
        q = self.call(
            "DOM.querySelector",
            {"nodeId": root_id, "selector": f"#{upload_id} input[type='file']"},
        )
        self.call(
            "DOM.setFileInputFiles",
            {"nodeId": q["nodeId"], "files": [os.path.abspath(p) for p in file_paths]},
        )

    def fetch_zip_in_container(self, container_selector, previous_href=None):
        href = self.wait_for_js(
            f"""(() => {{
                const a = document.querySelector({json.dumps(container_selector)} + ' a[href*="/download/run_zip/"]');
                const href = a && a.getAttribute('href');
                return href && href !== {json.dumps(previous_href)} ? href : null;
            }})()""",
            timeout=120,
            desc=f"ZIP download link in {container_selector}",
        )
        url = self.base_url + href
        response_cookies = self.call("Network.getCookies", {"urls": [url]})["cookies"]
        cookies = {cookie["name"]: cookie["value"] for cookie in response_cookies}
        r = requests.get(url, cookies=cookies, timeout=45)
        try:
            assert r.status_code == 200, f"GET {url} returned {r.status_code}"
            bio = io.BytesIO(r.content)
            assert zipfile.is_zipfile(bio), f"Invalid ZIP returned from {url}"
            with zipfile.ZipFile(bio) as zf:
                assert zf.testzip() is None, "The archive contains an invalid member"
                return href, zf.namelist()
        finally:
            r.close()

    def close(self):
        if self.ws:
            try:
                self.ws.close()
            except Exception:
                pass
        if self.proc:
            self.proc.terminate()
            try:
                self.proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                self.proc.kill()
        shutil.rmtree(self.user_dir, ignore_errors=True)


class TestBrowserE2E(unittest.TestCase):
    server_proc = None
    cdp = None
    base_url = None
    tmpdir = None
    fixtures = {}

    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.mkdtemp(prefix="e2e_fixtures_")

        data_dir = os.path.join(cls.tmpdir, "uploaded_files")
        ref_dir = os.path.join(data_dir, "reference_files")
        os.makedirs(ref_dir)

        # Prepare fast chr22 VCF/BED/FASTA fixtures
        cls.fixtures["surv_delly"] = os.path.join(cls.tmpdir, "Delly_22.vcf")
        cls.fixtures["surv_manta"] = os.path.join(cls.tmpdir, "Manta_22.vcf")
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "survivor", "Delly.vcf"), cls.fixtures["surv_delly"], {"chr22"})
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "survivor", "Manta.vcf"), cls.fixtures["surv_manta"], {"chr22"})

        cls.fixtures["eval_manta"] = os.path.join(cls.tmpdir, "HG00514_Manta_22.vcf")
        cls.fixtures["eval_truth"] = os.path.join(cls.tmpdir, "HG00514_Truth_22.vcf")
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_Manta.vcf"), cls.fixtures["eval_manta"], {"chr22"})
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "evalsvcallers", "HG00514_GRCh38_truthset.vcf"), cls.fixtures["eval_truth"], {"chr22"})

        cls.fixtures["tru_base"] = os.path.join(cls.tmpdir, "HG002_truth_22.vcf")
        cls.fixtures["tru_comp"] = os.path.join(cls.tmpdir, "HG002_manta_22.vcf")
        cls.fixtures["tru_bed"] = os.path.join(cls.tmpdir, "HG002_22.bed")
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG002-T2TQ100-V1.0_stvar.vcf"), cls.fixtures["tru_base"], {"chr22"})
        _write_chr_vcf(os.path.join(EX_ROOT, "comparison", "truvari", "HG002_manta.vcf"), cls.fixtures["tru_comp"], {"chr22"})
        _write_chr_bed(os.path.join(EX_ROOT, "comparison", "truvari", "GRCh38_HG2-T2TQ100-V1.1_stvar.benchmark.bed"), cls.fixtures["tru_bed"], {"chr22"})

        # Build standalone ~51 MB chr22.fa (+ .fai via pipeline) for real browser FASTA upload test
        cls.fixtures["chr22_fa"] = os.path.join(cls.tmpdir, "e2e_chr22.fa")
        with open(cls.fixtures["chr22_fa"], "w") as fa_out:
            subprocess.run(["samtools", "faidx", HG38_FASTA, "chr22"], stdout=fa_out, check=True)
        folder_fa = os.path.join(ref_dir, "e2e_folder_chr22.fa")
        shutil.copy2(cls.fixtures["chr22_fa"], folder_fa)
        subprocess.run(["samtools", "faidx", folder_fa], check=True)

        port = _free_port()
        cls.base_url = f"http://127.0.0.1:{port}"
        env = os.environ.copy()
        env["PORT"] = str(port)
        env["SV_EVIZ_DATA_DIR"] = data_dir
        env["PATH"] = os.path.dirname(PYTHON_BIN) + os.pathsep + env.get("PATH", "")

        cls.server_proc = subprocess.Popen(
            [PYTHON_BIN, os.path.join(REPO_ROOT, "app.py")],
            cwd=REPO_ROOT,
            env=env,
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
        )

        deadline = time.time() + 30
        ready = False
        while time.time() < deadline:
            try:
                r = requests.get(cls.base_url, timeout=1)
                if r.status_code == 200:
                    ready = True
                    break
            except Exception:
                pass
            time.sleep(0.3)
        if not ready:
            cls.tearDownClass()
            raise RuntimeError("Dash server failed to start for E2E test")

        try:
            cls.cdp = ChromeCDP(cls.base_url)
            cls.cdp.wait_for_js(
                "document.title === 'SV Evaluation & Visualization' && "
                "document.body?.innerText.includes('Welcome to SV Evaluation & Visualization')",
                timeout=30,
                desc="Welcome page load",
            )
        except Exception:
            cls.tearDownClass()
            raise

    @classmethod
    def tearDownClass(cls):
        if cls.cdp:
            cls.cdp.close()
        if cls.server_proc:
            cls.server_proc.terminate()
            try:
                cls.server_proc.wait(timeout=5)
            except subprocess.TimeoutExpired:
                cls.server_proc.kill()
        if cls.tmpdir:
            shutil.rmtree(cls.tmpdir, ignore_errors=True)

    def test_01_welcome_tab_and_example_zip(self):
        txt = self.cdp.eval_js("document.body.innerText")
        for tool in ("SURVIVOR", "EvalSVcallers", "Truvari", "SVbenchmark"):
            self.assertIn(tool, txt)
        r = requests.get(f"{self.base_url}/download/example_data_zip", timeout=30)
        try:
            self.assertEqual(r.status_code, 200)
            self.assertTrue(zipfile.is_zipfile(io.BytesIO(r.content)))
        finally:
            r.close()

    def test_02_comparison_examples_all_4_tools(self):
        self.cdp.click_tab("Comparison")
        self.cdp.wait_for_js("Boolean(document.getElementById('comparison-type'))", desc="Comparison radio")

        # 1) SURVIVOR example
        self.cdp.select_radio("comparison-type", "survivor")
        self.cdp.click("#run-comparison-example")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#comparison-extra-output .js-plotly-plot').length >= 4 && Boolean(document.getElementById('surv-circos-plot'))",
            timeout=90,
            desc="SURVIVOR example visuals",
        )

        # 2) EvalSVcallers example
        self.cdp.select_radio("comparison-type", "evalsvcallers")
        self.cdp.click("#run-comparison-example")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#evalsvcallers-visuals-container .js-plotly-plot').length >= 5 && Boolean(document.getElementById('eval-circos-plot'))",
            timeout=120,
            desc="EvalSVcallers example visuals",
        )

        # 3) Truvari example + live Manhattan filter
        self.cdp.select_radio("comparison-type", "truvari")
        self.cdp.click("#run-comparison-example")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#truvari-visual-output .js-plotly-plot').length >= 6 && Boolean(document.getElementById('circos-truvari'))",
            timeout=120,
            desc="Truvari example visuals",
        )
        # Interactive Manhattan SVTYPE filtering in browser
        self.cdp.select_dropdown_option("tru-manhattan-selector", "DEL")
        self.cdp.wait_for_js(
            "document.getElementById('tru-manhattan-selector').innerText.includes('DEL') && document.querySelectorAll('#tru-manhattan-output .js-plotly-plot').length === 1",
            timeout=20,
            desc="Truvari live Manhattan re-render",
        )

        # 4) SVbenchmark example + live Manhattan filter
        with open(os.path.join(FULL_SVB, "manifest.json")) as source:
            expected_dtp = str(json.load(source)["counts"]["DTP"])
        self.cdp.select_radio("comparison-type", "svbenchmark")
        self.cdp.click("#run-comparison-example")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#svbenchmark-visual-output .js-plotly-plot').length >= 6 && Boolean(document.getElementById('circos-svbenchmark')) "
            f"&& document.getElementById('svbenchmark-metrics-preview').innerText.includes({json.dumps(expected_dtp)})",
            timeout=120,
            desc="SVbenchmark example visuals",
        )
        self.cdp.select_dropdown_option("svb-manhattan-selector", "DEL")
        self.cdp.wait_for_js(
            "document.getElementById('svb-manhattan-selector').innerText.includes('DEL') && document.querySelectorAll('#svb-manhattan-output .js-plotly-plot').length === 1",
            timeout=20,
            desc="SVbenchmark live Manhattan re-render",
        )

    def test_03_comparison_user_uploads_all_4_tools_and_zip_downloads(self):
        self.cdp.click_tab("Comparison")
        self.cdp.wait_for_js("Boolean(document.getElementById('comparison-type'))", desc="Comparison radio")

        # 1) User-uploaded SURVIVOR
        self.cdp.select_radio("comparison-type", "survivor")
        self.cdp.upload_files("survivor-upload", [self.fixtures["surv_delly"], self.fixtures["surv_manta"]])
        self.cdp.wait_for_js("document.getElementById('survivor-output').innerText.includes('Uploaded')", desc="SURVIVOR upload status")
        self.cdp.click("#merge-button")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#comparison-extra-output .js-plotly-plot').length >= 3",
            timeout=120,
            desc="SURVIVOR user merge visuals",
        )
        _, z1 = self.cdp.fetch_zip_in_container("#comparison-extra-output")
        self.assertTrue(any("survivor_output" in n for n in z1))

        # 2) User-uploaded EvalSVcallers (Convert + Evaluate custom ref)
        self.cdp.select_radio("comparison-type", "evalsvcallers")
        self.cdp.upload_files("eval-upload", [self.fixtures["eval_manta"]])
        self.cdp.wait_for_js("document.getElementById('eval-output-list').innerText.includes('Uploaded raw file')", desc="Eval raw upload")
        self.cdp.select_dropdown_option("caller_tool", "Manta")
        self.cdp.click("#convert-button")
        self.cdp.wait_for_js("document.getElementById('eval-output-list').innerText.includes('Conversion completed')", timeout=60, desc="Eval conversion")
        self.cdp.select_radio("reference_choice", "custom")
        self.cdp.upload_files("dynamic-upload", [self.fixtures["eval_truth"]])
        self.cdp.wait_for_js("document.getElementById('eval-output-ref').innerText.includes('uploaded successfully')", desc="Eval custom ref upload")
        self.cdp.click("#eval-button")
        self.cdp.wait_for_js(
            "document.querySelectorAll('#evalsvcallers-visuals-container .js-plotly-plot').length >= 4",
            timeout=120,
            desc="Eval user run visuals",
        )
        _, z2 = self.cdp.fetch_zip_in_container("#evalsvcallers-visuals-container")
        self.assertTrue(any(".eval.txt" in n for n in z2))

        # 3) User-uploaded Truvari (folder FASTA dropdown + BED upload)
        self.cdp.select_radio("comparison-type", "truvari")
        self.cdp.upload_files("tru-base-upload", [self.fixtures["tru_base"]])
        self.cdp.upload_files("tru-comp-upload", [self.fixtures["tru_comp"]])
        self.cdp.select_radio("tru-bed-mode", "use_bed")
        self.cdp.upload_files("tru-bed-upload", [self.fixtures["tru_bed"]])
        self.cdp.select_radio("tru-ref-input-mode", "folder")
        self.cdp.select_dropdown_option("tru-ref-selector", "e2e_folder_chr22.fa")
        self.cdp.set_input("tru-param-sizemin", "50")
        self.cdp.select_radio("tru-flag-passonly", "true")
        # Wait briefly for uploaded contents stores and selected reference info to propagate
        self.cdp.wait_for_js(
            "document.getElementById('tru-base-upload-info').innerText.includes('uploaded') && document.getElementById('tru-comp-upload-info').innerText.includes('uploaded') && document.getElementById('tru-bed-upload-info').innerText.includes('uploaded') && document.getElementById('tru-ref-selected-info').innerText.includes('e2e_folder_chr22.fa')",
            timeout=30,
            desc="Truvari uploads ready",
        )
        self.cdp.click("#tru-run-btn")
        self.cdp.wait_for_js(
            "(document.getElementById('tru-status').textContent.includes('Truvari bench completed') && document.querySelectorAll('#truvari-visual-output .js-plotly-plot').length >= 4) || document.getElementById('tru-status').textContent.includes('❌')",
            timeout=180,
            desc="Truvari user run",
        )
        tru_status_txt = self.cdp.eval_js("document.getElementById('tru-status').textContent")
        self.assertIn("Truvari bench completed", tru_status_txt, f"Truvari failed: {tru_status_txt}")
        _, z3 = self.cdp.fetch_zip_in_container("#truvari-visual-output")
        self.assertTrue(any("summary.json" in n for n in z3))

        # 4) User-uploaded SVbenchmark (browser FASTA upload + BED upload + --minsize/--testfilter)
        self.cdp.select_radio("comparison-type", "svbenchmark")
        self.cdp.upload_files("svb-truth-upload", [self.fixtures["tru_base"]])
        self.cdp.upload_files("svb-test-upload", [self.fixtures["tru_comp"]])
        self.cdp.select_radio("svb-bed-mode", "use_bed")
        self.cdp.upload_files("svb-bed-upload", [self.fixtures["tru_bed"]])
        self.cdp.select_radio("svb-ref-input-mode", "upload")
        self.cdp.upload_files("svb-ref-upload", [self.fixtures["chr22_fa"]])
        self.cdp.wait_for_js(
            "document.getElementById('svb-ref-upload-info').innerText.includes('uploaded successfully') && document.getElementById('svb-truth-upload-info').innerText.includes('uploaded') && document.getElementById('svb-test-upload-info').innerText.includes('uploaded') && document.getElementById('svb-bed-upload-info').innerText.includes('uploaded')",
            timeout=60,
            desc="SVbenchmark browser uploads ready",
        )
        self.cdp.set_input("svb-param-minsize", "50")
        self.cdp.set_input("svb-param-testfilter", "PASS")
        self.cdp.click("#svb-run-btn")
        self.cdp.wait_for_js(
            "(document.getElementById('svb-status').textContent.includes('SVbenchmark completed') && document.querySelectorAll('#svbenchmark-visual-output .js-plotly-plot').length >= 6 && document.getElementById('svbenchmark-visual-output').textContent.includes('Pairwise Haplotype Alignment Metrics')) || document.getElementById('svb-status').textContent.includes('❌')",
            timeout=180,
            desc="SVbenchmark user run visuals",
        )
        svb_status_txt = self.cdp.eval_js("document.getElementById('svb-status').textContent")
        self.assertIn("SVbenchmark completed", svb_status_txt, f"SVbenchmark failed: {svb_status_txt}")
        _, z4 = self.cdp.fetch_zip_in_container("#svbenchmark-visual-output")
        self.assertTrue(any(n.endswith("svbenchmark.report") for n in z4))
        self.assertTrue(any(n.endswith("derived_dtp.vcf") for n in z4))
        self.assertTrue(any(n.endswith("svbenchmark.distances") for n in z4))

    def test_04_visualization_and_metrics_examples_and_uploads(self):
        # 1) Visualization Tab: example + mode switching + real user upload
        self.cdp.click_tab("Visualization")
        self.cdp.wait_for_js("Boolean(document.getElementById('visualize-input-source'))", desc="Visualization tab")

        sources = (
            ("caller", "caller-truvari/caller_lumpy.vcf"),
            ("survivor", "survivor/survivor_manta_delly_lumpy_merged_output.vcf"),
            ("evalsvcallers", "evalsvcallers/NA12878_manta.TF.vcf"),
            ("svbenchmark", os.path.join("..", "comparison", "svbenchmark", "full_genome", "svbenchmark.falsepositives.vcf.gz")),
        )
        href = None
        for source, relative_path in sources:
            with self.subTest(source=source):
                full_path = os.path.join(EX_ROOT, "visualization", relative_path)
                self.cdp.select_radio("visualize-input-source", source)
                self.cdp.click("#load-visualization-example")
                href, names = self.cdp.fetch_zip_in_container("#visual_output", href)
                self.assertIn(f"inputs/{os.path.basename(full_path)}", names)
                self.assertIn("tables/table_001.csv", names)

                if full_path.endswith(".gz"):
                    upload_path = full_path
                else:
                    upload_path = os.path.join(self.tmpdir, "upload_" + os.path.basename(full_path))
                    _write_chr_vcf(full_path, upload_path, {"chr22", "22"}, eval_output=source == "evalsvcallers")

                self.cdp.upload_files("upload-data", [upload_path])
                self.cdp.wait_for_js(
                    f"document.getElementById('vcf-files-list').textContent.includes({json.dumps(os.path.basename(upload_path) + ' (Uploaded at')})",
                    desc=f"Visualization upload {source}",
                )
                self.cdp.click("#visualize-button")
                self.cdp.wait_for_js("document.getElementById('visualize-status').innerText.includes('extracted')", desc="Variant types")
                self.cdp.select_radio("viz_selector", "circos")
                self.cdp.wait_for_js("Boolean(document.querySelector('#visual_output #circos-plot'))", desc=f"Circos for {source}")
                href, circos_files = self.cdp.fetch_zip_in_container("#visual_output", href)
                self.assertIn(f"inputs/{os.path.basename(upload_path)}", circos_files)
                self.assertTrue(any(n.startswith("circos/") and n.endswith(".html") for n in circos_files))
                self.assertFalse(any(n.startswith("tables/") for n in circos_files))

                self.cdp.select_radio("viz_selector", "basic")
                self.cdp.select_dropdown_option("variant-type-filter", "DEL")
                self.cdp.wait_for_js(
                    "document.getElementById('visual_output').textContent.includes('Filtered VCF File Preview (DEL)')",
                    desc=f"Filtered table for {source}",
                )
                href, names = self.cdp.fetch_zip_in_container("#visual_output", href)
                self.assertIn("tables/tables.xlsx", names)
                self.assertTrue(any(n.startswith("figures/") and n.endswith(".png") for n in names))
                self.assertFalse(any(n.startswith("circos/") for n in names))

        self.cdp.wait_for_js("Boolean(document.querySelector('#visual_output .dash-table-container'))", desc="Filtered table")
        screenshot = self.cdp.call("Page.captureScreenshot", {"format": "png"})
        self.assertTrue(base64.b64decode(screenshot["data"]).startswith(b"\x89PNG"))

        other_browser = ChromeCDP(self.base_url)
        try:
            other_browser.wait_for_js(
                f"location.origin === {json.dumps(self.base_url)} && Boolean(document.body)",
                desc="second browser session",
            )
            result = other_browser.eval_js(f"fetch({json.dumps(self.base_url + href)}).then(response => response.status)")
            self.assertEqual(result, 404)
        finally:
            other_browser.close()

        for mode, selector in (
            ("sankey", "#chromosome-to-svtype-sankey-figure"),
            ("clustergram", "#clustergram-display-area"),
            ("manhattan", "#visual_output .js-plotly-plot"),
        ):
            self.cdp.select_radio("viz_selector", mode)
            self.cdp.wait_for_js(f"Boolean(document.querySelector({json.dumps(selector)}))", desc=mode)
            href, names = self.cdp.fetch_zip_in_container("#visual_output", href)
            self.assertIn("inputs/svbenchmark.falsepositives.vcf.gz", names)

        # 2) Metrics Tab: examples + real user uploads across all 3 formats
        self.cdp.click_tab("Metrics")
        self.cdp.wait_for_js("Boolean(document.getElementById('metrics-input-source'))", desc="Metrics tab")

        # Examples
        for src, out_id in (
            ("truvari", "output-metrics"),
            ("evalsvcallers", "summary-visualization-output"),
            ("svbenchmark", "svbenchmark-metrics-output"),
        ):
            self.cdp.select_radio("metrics-input-source", src)
            self.cdp.click("#load-metrics-example")
            self.cdp.wait_for_js(
                f"document.querySelectorAll('#{out_id} .js-plotly-plot').length >= 2",
                timeout=40,
                desc=f"Metrics example {src}",
            )

        # User uploads
        for src, up_id, st_id, btn_id, fpath, out_id in (
            ("truvari", "upload-tru-file", "upload-tru-txt-status", "process-tru-button", os.path.join(EX_ROOT, "metrics", "truvari_summary.json"), "output-metrics"),
            ("evalsvcallers", "upload-eval-file", "upload-eval-txt-status", "process-eval-button", os.path.join(EX_ROOT, "metrics", "converted_Manta.eval.txt"), "summary-visualization-output"),
            ("svbenchmark", "upload-svb-file", "upload-svb-txt-status", "process-svb-button", os.path.join(FULL_SVB, "svbenchmark.report"), "svbenchmark-metrics-output"),
        ):
            self.cdp.select_radio("metrics-input-source", src)
            self.cdp.wait_for_js(f"Boolean(document.getElementById({json.dumps(up_id)}))", desc=f"Metrics upload input {src}")
            self.cdp.upload_files(up_id, [fpath])
            self.cdp.wait_for_js(f"document.getElementById({json.dumps(st_id)}).innerText.includes('uploaded successfully')", desc=f"Metrics upload status {src}")
            self.cdp.click(f"#{btn_id}")
            self.cdp.wait_for_js(
                f"document.querySelectorAll('#{out_id} .js-plotly-plot').length >= 2",
                timeout=40,
                desc=f"Metrics user plot {src}",
            )
            _, zm = self.cdp.fetch_zip_in_container(f"#{out_id}")
            self.assertTrue(any("tables/table_001.csv" == n for n in zm))

    def test_06_svbenchmark_full_genome_circos(self):
        self.cdp.click_tab("Comparison")
        self.cdp.select_radio("comparison-type", "svbenchmark")
        self.cdp.click("#run-comparison-example")

        def points(selector):
            return (
                f"document.querySelector({json.dumps(selector)})?._fullData"
                "?.filter(t => t.mode === 'markers').flatMap(t => t.customdata) || []"
            )

        def bars(selector):
            return (
                f"(document.querySelector({json.dumps(selector)})?._fullData"
                "?.filter(t => t.type === 'barpolar').flatMap(t => t.customdata) || [])"
            )

        comparison = "#circos-svbenchmark .js-plotly-plot"
        self.cdp.wait_for_js(
            f"{bars(comparison)}.some(r => r[0] === 'chr1' && r[4] === 'DTP' && r[5] === 'DEL')"
            f" && {bars(comparison)}.some(r => r[0] === 'chr22' && r[4] === 'PTP' && r[5] === 'INS')"
            f" && Boolean(document.querySelector({json.dumps(comparison + ' .barlayer .point path')}))",
            timeout=90, desc="rendered full-genome comparison histogram",
        )
        for control, value in (("chromosomes", "chr1"), ("svtypes", "DEL"), ("categories", "PTP")):
            clear_selector = json.dumps(f"#svb-circos-comparison-{control} .Select-clear-zone")
            self.cdp.wait_for_js(f"Boolean(document.querySelector({clear_selector}))",
                                 desc=f"Circos {control} filter ready")
            self.cdp.eval_js(
                f"""(() => {{
                    const clear = document.querySelector({clear_selector});
                    clear.dispatchEvent(new MouseEvent('mousedown', {{bubbles: true, cancelable: true}}));
                    clear.click();
                }})()"""
            )
            self.cdp.select_dropdown_option(f"svb-circos-comparison-{control}", value)
        self.cdp.wait_for_js(
            f"(() => {{const bins = {bars(comparison)}; return bins.length > 0 "
            "&& bins.every(r => r[0] === 'chr1' && r[3] > 0 && r[4] === 'PTP' && r[5] === 'DEL');})()",
            desc="histogram chromosome, SVTYPE, and PTP filters",
        )
        self.cdp.select_radio("svb-circos-comparison-view", "points")
        self.cdp.wait_for_js(
            f"(() => {{const records = {points(comparison)}; return records.length > 0 "
            "&& records.every(r => r[0] === 'chr1' && r[3] === 'DEL' && r[5] === 'PTP');})()",
            desc="chromosome, SVTYPE, and PTP filters",
        )
        self.cdp.eval_js(
            f"""(() => {{
                const graph = document.querySelector({json.dumps(comparison)});
                const trace = graph._fullData.findIndex(t => t.mode === 'markers');
                Plotly.Fx.hover(graph, [{{curveNumber: trace, pointNumber: 0}}]);
            }})()"""
        )
        self.cdp.wait_for_js(
            "(() => {const label = document.querySelector('#circos-svbenchmark .hoverlayer')?.textContent || ''; "
            "return ['Chromosome chr1', 'POS', 'END', 'SVTYPE DEL', 'SVLEN', 'Category PTP'].every(s => label.includes(s));})()",
            desc="individual variant hover",
        )
        x_range = f"document.querySelector({json.dumps(comparison)})._fullLayout.xaxis.range"
        x_span = f"({x_range}[1] - {x_range}[0])"
        initial_span = self.cdp.eval_js(x_span)
        self.cdp.click('#circos-svbenchmark .modebar-btn[data-title="Zoom in"]')
        self.cdp.wait_for_js(f"{x_span} < {initial_span} * 0.9", desc="Circos zoom")
        self.cdp.click('#circos-svbenchmark .modebar-btn[data-title="Reset axes"]')
        self.cdp.wait_for_js(f"Math.abs({x_span} - {initial_span}) < 0.03", desc="Circos reset")

        self.cdp.click_tab("Visualization")
        self.cdp.select_radio("visualize-input-source", "svbenchmark")
        self.cdp.click("#load-visualization-example")
        self.cdp.wait_for_js(
            "document.getElementById('visualization-example-status')?.textContent.includes('loaded successfully')",
            desc="full-genome Visualization example",
        )
        self.cdp.select_radio("viz_selector", "circos")
        visualization = "#visual_output #circos-plot .js-plotly-plot"
        self.cdp.wait_for_js(
            f"{bars(visualization)}.some(r => r[0] === 'chr1' && r[4] === 'FP' && r[5] === 'DEL')"
            f" && {bars(visualization)}.some(r => r[4] === 'FP' && r[5] === 'INS')",
            timeout=120, desc="full-genome FP histogram",
        )
        example_href, members = self.cdp.fetch_zip_in_container("#visual_output")
        self.assertIn("inputs/svbenchmark.falsepositives.vcf.gz", members)
        self.assertTrue(any(name.startswith("circos/") and name.endswith(".json") for name in members))
        self.assertTrue(any(name.startswith("circos/") and name.endswith(".html") for name in members))

        self.cdp.select_radio("viz_selector", "clustergram")
        clustergram = "#clustergram-display-area .js-plotly-plot"
        clustergram_plot = f"document.querySelector({json.dumps(clustergram)})"
        clustergram_title = f"{clustergram_plot}?._fullLayout?.title?.text"
        self.cdp.wait_for_js(f"{clustergram_title} === 'Clustergram Visualization'", desc="example Clustergram")
        self.cdp.select_dropdown_option("variant-type-filter", "DEL")
        heatmap = f"{clustergram_plot}?._fullData?.find(t => t.type === 'heatmap')"
        self.cdp.wait_for_js(f"JSON.stringify({heatmap}?.x) === '[\"DEL\"]'", desc="example Clustergram DEL filter")
        clear_chroms = "document.querySelector('#clustergram-chromosome-selector .Select-clear-zone')"
        self.cdp.wait_for_js(f"Boolean({clear_chroms})", desc="Clustergram chromosome filter ready")
        self.cdp.eval_js(f"""(() => {{
            const clear = {clear_chroms};
            clear.dispatchEvent(new MouseEvent('mousedown', {{bubbles: true, cancelable: true}}));
            clear.click();
        }})()""")
        self.cdp.select_dropdown_option("clustergram-chromosome-selector", "chr1")
        self.cdp.wait_for_js(
            f"JSON.stringify({heatmap}?.x) === '[\"DEL\"]' && JSON.stringify({heatmap}?.y) === '[\"chr1\"]'",
            desc="example Clustergram DEL and chromosome filters",
        )
        self.cdp.select_dropdown_option("variant-type-filter", "ALL")
        self.cdp.wait_for_js(f"{clustergram_title} === 'Clustergram Visualization'", desc="example Clustergram ALL types")

        self.cdp.upload_files("upload-data", [os.path.join(FULL_SVB, "derived_dtp.vcf.gz")])
        self.cdp.wait_for_js(
            "document.getElementById('vcf-files-list')?.textContent.includes('derived_dtp.vcf.gz (Uploaded at')",
            desc="derived DTP upload",
        )
        self.cdp.click("#visualize-button")
        self.cdp.wait_for_js("document.getElementById('visualize-status').innerText.includes('extracted')",
                             desc="DTP upload variant types")
        self.cdp.select_radio("viz_selector", "circos")
        self.cdp.wait_for_js(
            f"{bars(visualization)}.some(r => r[0] === 'chrX' && r[4] === 'DTP')",
            timeout=120, desc="uploaded DTP histogram",
        )
        _, members = self.cdp.fetch_zip_in_container("#visual_output", example_href)
        self.assertIn("inputs/derived_dtp.vcf.gz", members)
        self.assertNotIn("inputs/svbenchmark.falsepositives.vcf.gz", members)

        self.cdp.click_tab("Metrics")
        self.cdp.select_radio("metrics-input-source", "svbenchmark")
        self.cdp.click("#load-metrics-example")
        with open(os.path.join(FULL_SVB, "manifest.json")) as source:
            counts = json.load(source)["counts"]
        self.cdp.wait_for_js(
            f"document.getElementById('svbenchmark-metrics-output')?.textContent.includes({json.dumps(str(counts['DTP']))})",
            desc="full-genome Metrics report",
        )
        self.test_05_zero_js_exceptions_or_http_500s()

    def test_05_zero_js_exceptions_or_http_500s(self):
        # Pump any trailing messages
        time.sleep(0.3)
        self.assertEqual(self.cdp.js_exceptions, [], f"Uncaught JS exceptions: {self.cdp.js_exceptions}")
        self.assertEqual(self.cdp.http_500s, [], f"HTTP 5xx errors: {self.cdp.http_500s}")


if __name__ == "__main__":
    unittest.main(verbosity=2)

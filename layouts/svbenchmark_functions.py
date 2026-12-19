import os
import re
import sys
import gzip
import json
import math
import uuid
import shutil
import base64
import datetime
import subprocess
from pathlib import Path
from collections import defaultdict, Counter

import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from dash import html, dcc, dash_table
import dash_bootstrap_components as dbc
from dash_bio import Clustergram

# Import visualize_functions first so Plotly 6.x array serialization patch is active
from layouts.visualize_functions import load_vcf_dataframe, sort_chromosomes
from layouts.visualize_layout import get_manhattan_controls
from layouts.truvari_functions import (
    chrom_color_map,
    svtype_colors,
    _detect_vcf_extension,
    _copy_input_to_run_folder,
)
from layouts.metrics_functions import (
    parse_svbenchmark_report_text,
    generate_svbenchmark_visuals,
)
from layouts.export_utils import create_run_export_package, make_zip_download_card

from layouts.workspace_storage import DATA_ROOT, session_path, univar_path

APP_ROOT = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(APP_ROOT, ".."))
sys.path.insert(0, REPO_ROOT)

UPLOAD_DIRECTORY = str(DATA_ROOT)
SVBENCHMARK_OUTPUT_DIR = os.path.join(UPLOAD_DIRECTORY, "svbenchmark_output")
os.makedirs(session_path(SVBENCHMARK_OUTPUT_DIR), exist_ok=True)
SVBENCHMARK_UPLOAD_CACHE_DIR = os.path.join(SVBENCHMARK_OUTPUT_DIR, "upload_cache")
os.makedirs(session_path(SVBENCHMARK_UPLOAD_CACHE_DIR), exist_ok=True)

_ATGC_RE = re.compile(r"^[ATGCNatgcn]+$")


def _open_any(path):
    return gzip.open(path, "rt", errors="replace") if str(path).endswith(".gz") else open(path, "r", errors="replace")


def save_svb_uploaded_file(name, content):
    """Save uploaded SVbenchmark input files into a temporary upload cache."""
    os.makedirs(session_path(SVBENCHMARK_UPLOAD_CACHE_DIR), exist_ok=True)
    if not content:
        raise ValueError("No uploaded file content received.")
    if not name:
        raise ValueError("Uploaded file name is missing.")

    data = content.encode("utf8").split(b";base64,")[1]
    safe_name = os.path.basename(name)
    if safe_name in ("", ".", ".."):
        raise ValueError("Invalid uploaded file name.")
    filepath = os.path.abspath(
        os.path.join(session_path(SVBENCHMARK_UPLOAD_CACHE_DIR), f"{uuid.uuid4().hex[:8]}_{safe_name}")
    )
    with open(filepath, "wb") as f:
        f.write(base64.b64decode(data))
    return filepath


def _remove_from_svb_upload_cache(path):
    """Delete temporary uploaded file from svbenchmark upload_cache after staging into run/inputs."""
    try:
        if not path:
            return
        path = os.path.abspath(path)
        cache_dir = os.path.abspath(session_path(SVBENCHMARK_UPLOAD_CACHE_DIR))
        if os.path.exists(path) and os.path.commonpath([path, cache_dir]) == cache_dir:
            os.remove(path)
    except Exception:
        pass


def _run_cmd(cmd, logf, env=None, cwd=None, timeout=1800):
    logf.write(" ".join(cmd) + "\n")
    logf.flush()
    res = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        env=env,
        cwd=cwd,
        timeout=timeout,
    )
    if res.stdout:
        logf.write(res.stdout + "\n")
        logf.flush()
    res.check_returncode()
    return res


def _validate_svbenchmark_params(params):
    """Validate SVbenchmark CLI arguments against safe numeric bounds and filter tokens."""
    if not params:
        return {}

    cleaned = {}
    for int_key in ("--maxdist", "--minsize"):
        if int_key in params and params[int_key] not in (None, ""):
            raw = params[int_key]
            try:
                if isinstance(raw, bool):
                    raise ValueError
                fval = float(raw)
                if not math.isfinite(fval) or not fval.is_integer():
                    raise ValueError
                val = int(fval)
            except (ValueError, TypeError):
                raise ValueError(f"{int_key} must be a non-negative integer.")
            if val < 0:
                raise ValueError(f"{int_key} must be >= 0 (got {val}).")
            cleaned[int_key] = val

    for float_key in ("--normshift", "--normsizediff", "--normdist"):
        if float_key in params and params[float_key] not in (None, ""):
            raw = params[float_key]
            try:
                if isinstance(raw, bool):
                    raise ValueError
                val = float(raw)
            except (ValueError, TypeError):
                raise ValueError(f"{float_key} must be a finite number.")
            if not math.isfinite(val) or val < 0.0:
                raise ValueError(f"{float_key} must be a finite number >= 0.")
            cleaned[float_key] = val

    for flt_key in ("--testfilter", "--truthfilter"):
        if flt_key in params and params[flt_key] not in (None, ""):
            flt_val = str(params[flt_key]).strip()
            if flt_val not in ("", "0"):
                if not re.fullmatch(r"[A-Za-z0-9._-]+", flt_val):
                    raise ValueError(
                        f"{flt_key} accepts a single exact FILTER token matching [A-Za-z0-9._-]+ "
                        f"(e.g., PASS)."
                    )
                cleaned[flt_key] = flt_val

    if params.get("--includebed"):
        cleaned["--includebed"] = params["--includebed"]

    return cleaned


def _write_svbenchmark_input_manifest(
    manifest_path,
    truth_original,
    truth_run,
    test_original,
    test_run,
    reference_fa,
    bed_original=None,
    bed_run=None,
):
    with open(manifest_path, "w", encoding="utf-8") as f:
        f.write("SVbenchmark Run Input Manifest\n")
        f.write("==============================\n\n")
        f.write("[TRUTH VCF]\n")
        f.write(f"Original path: {truth_original}\n")
        f.write(f"Run copy:      {truth_run}\n\n")
        f.write("[TEST VCF]\n")
        f.write(f"Original path: {test_original}\n")
        f.write(f"Run copy:      {test_run}\n\n")
        f.write("[REFERENCE FASTA]\n")
        f.write(f"Path used:     {reference_fa}\n")
        f.write("Note: The reference FASTA is not copied into each run folder to avoid duplicating large genome files.\n\n")
        f.write("[BED FILE]\n")
        if bed_original and bed_run:
            f.write(f"Original path: {bed_original}\n")
            f.write(f"Run copy:      {bed_run}\n")
        else:
            f.write("No BED file was used.\n")


def _candidate_bin_dirs():
    dirs = []
    env_bin = os.environ.get("SVANALYZER_BIN_DIR")
    if env_bin:
        dirs.append(env_bin)

    for exe in ("SVbenchmark", "svanalyzer"):
        found = shutil.which(exe)
        if found:
            dirs.append(os.path.dirname(os.path.abspath(found)))

    conda_prefix = os.environ.get("CONDA_PREFIX")
    if conda_prefix:
        dirs.append(os.path.join(conda_prefix, "bin"))

    home = os.path.expanduser("~")
    for base in (
        os.path.join(home, "anaconda3", "envs", "svanalyzer", "bin"),
        os.path.join(home, "miniconda3", "envs", "svanalyzer", "bin"),
        os.path.join(home, "mambaforge", "envs", "svanalyzer", "bin"),
        "/opt/conda/envs/svanalyzer/bin",
    ):
        dirs.append(base)

    seen = set()
    unique = []
    for d in dirs:
        if d and os.path.isdir(d) and d not in seen:
            seen.add(d)
            unique.append(d)
    unique.append("")
    return unique


def _check_perl_log4perl(env):
    perl_bin = shutil.which("perl", path=env.get("PATH"))
    if not perl_bin:
        return None
    chk = subprocess.run(
        [perl_bin, "-MLog::Log4perl", "-e", "1"],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
    )
    return perl_bin if chk.returncode == 0 else None


def resolve_svbenchmark_env_and_cmd(require_bedtools=False):
    """
    Resolve a working SVbenchmark v0.36 execution command and sanitized C-locale environment.
    Forces LC_ALL=C and LANG=C so shell `sort -k1,1 -k2,2n` matches Perl `lt` comparisons.
    """
    bundled_script = os.path.join(REPO_ROOT, "SVanalyzer", "scripts", "SVbenchmark")
    bundled_lib = os.path.join(REPO_ROOT, "SVanalyzer", "lib")

    last_issues = []
    for bin_dir in _candidate_bin_dirs():
        env = os.environ.copy()
        if bin_dir:
            env["PATH"] = bin_dir + os.pathsep + env.get("PATH", "")
        env["LC_ALL"] = "C"
        env["LANG"] = "C"

        edlib_bin = shutil.which("edlib-aligner", path=env.get("PATH"))
        if not edlib_bin:
            last_issues.append("edlib-aligner not found in PATH")
            continue

        if require_bedtools and not shutil.which("bedtools", path=env.get("PATH")):
            last_issues.append("bedtools not found in PATH (required for --includebed)")
            continue

        perl_bin = _check_perl_log4perl(env)
        if not perl_bin:
            last_issues.append("Perl module Log::Log4perl not available")
            continue

        svb_in_dir = os.path.join(bin_dir, "SVbenchmark") if bin_dir else shutil.which("SVbenchmark", path=env.get("PATH"))
        explicit_env_dir = os.environ.get("SVANALYZER_BIN_DIR")
        if explicit_env_dir and bin_dir == explicit_env_dir and svb_in_dir and os.path.isfile(svb_in_dir):
            return [perl_bin, svb_in_dir] if not os.access(svb_in_dir, os.X_OK) else [svb_in_dir], env

        # Prefer vendored SVanalyzer v0.36 to prevent host PATH version drift
        if os.path.isfile(bundled_script):
            existing_perl5lib = env.get("PERL5LIB", "")
            env["PERL5LIB"] = (bundled_lib + os.pathsep + existing_perl5lib).strip(os.pathsep)
            return [perl_bin, "-I", bundled_lib, bundled_script], env

        if svb_in_dir and os.path.isfile(svb_in_dir):
            return [perl_bin, svb_in_dir] if not os.access(svb_in_dir, os.X_OK) else [svb_in_dir], env

    detail = "; ".join(dict.fromkeys(last_issues)) if last_issues else "SVbenchmark executable not found"
    raise RuntimeError(
        f"SVbenchmark runtime dependencies are unavailable ({detail}). "
        "Ensure SVanalyzer, Perl Log::Log4perl, edlib-aligner, samtools, and bedtools are installed "
        "or set SVANALYZER_BIN_DIR."
    )


def _read_fai_contigs(fai_path):
    contigs = {}
    with open(fai_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split("\t")
            contigs[parts[0]] = int(parts[1])
    return contigs


def _map_chrom_to_fai(chrom, fai_contigs):
    chrom = str(chrom).strip()
    if chrom in fai_contigs:
        return chrom
    if chrom.startswith("chr") and chrom[3:] in fai_contigs:
        return chrom[3:]
    if not chrom.startswith("chr") and f"chr{chrom}" in fai_contigs:
        return f"chr{chrom}"
    return None


def _parse_info_kv(info_str):
    info = {}
    if not info_str or info_str == ".":
        return info
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            info[k] = v
    return info


def _is_svbenchmark_v036_alignable(ref, alt, info):
    if _ATGC_RE.fullmatch(ref) and _ATGC_RE.fullmatch(alt):
        return True
    if re.search(r"SVTYPE=BND|SVTYPE=UNK", info):
        return False
    if alt.upper() == "<DEL>" and re.search(r"(?:^|;)END=\d+(?:;|$)", info):
        return True
    return False


def prepare_vcf_for_svbenchmark(input_vcf, output_vcf, fai_contigs, role_prefix, logf):
    """
    Prepare a plain-text VCF for SVbenchmark v0.36:
    - Strip CRLF line endings cleanly and sanitize internal spaces in cols 1-8.
    - Normalize CHROM names to match reference .fai contigs and drop off-reference contigs
      (preventing GTB::FASTA / Comp.pm crashes).
    - Drop out-of-bounds coordinates (pos < 1, pos > chrom_len, <DEL> with pos < 2 or END > chrom_len,
      or sequence-resolved REF extending past chrom_len).
    - Preserve headers and INFO tags cleanly (no SVLEN mutation) so native --minsize matches CLI.
    - Sanitize non-'.' IDs with strict [A-Za-z0-9_.:-] allowlist (blocking Comp.pm backtick shell issues)
      and disambiguate duplicate IDs without colliding with existing/autogenerated IDs.
    """
    headers = []
    raw_records = []
    has_dot_id = False
    has_unaligned = False
    has_native_dot_collision = False
    reserved_ids = set()

    dropped_off_ref = 0
    dropped_oob = 0
    dropped_malformed = 0

    with _open_any(input_vcf) as fin:
        for line in fin:
            clean_ln = line.rstrip("\r\n")
            if clean_ln.startswith("#"):
                headers.append(clean_ln)
                continue
            if not clean_ln.strip():
                continue
            parts = clean_ln.split("\t")
            if len(parts) < 8:
                dropped_malformed += 1
                continue

            # Replace any internal whitespace in core VCF cols so SVbenchmark line regex (\S+) never fails
            parts = [re.sub(r"\s+", "_", p.strip()) if p.strip() else "." for p in parts[:8]] + parts[8:]

            mapped_chrom = _map_chrom_to_fai(parts[0], fai_contigs)
            if not mapped_chrom:
                dropped_off_ref += 1
                continue

            try:
                pos = int(parts[1])
            except ValueError:
                dropped_malformed += 1
                continue

            chrom_len = fai_contigs[mapped_chrom]
            if pos < 1 or pos > chrom_len:
                dropped_oob += 1
                continue

            ref = parts[3]
            alt = parts[4]
            info_str = parts[7]
            if re.search(r"SVTYPE=BND|SVTYPE=UNK", info_str):
                # Mirror SVbenchmark:311 check before <DEL>
                has_unaligned = True
            elif _ATGC_RE.fullmatch(ref) and _ATGC_RE.fullmatch(alt):
                if pos + len(ref) - 1 > chrom_len:
                    dropped_oob += 1
                    continue
            elif alt.upper() == "<DEL>":
                end_m = re.search(r"(?:^|;)END=(\d+)(?:;|$)", info_str)
                if end_m:
                    end_pos = int(end_m.group(1))
                    if pos < 2 or end_pos < pos or end_pos > chrom_len:
                        dropped_oob += 1
                        continue
                else:
                    has_unaligned = True
            else:
                has_unaligned = True

            raw_id = parts[2]
            if raw_id == ".":
                has_dot_id = True
            else:
                safe_id = re.sub(r"[^A-Za-z0-9_.:-]+", "_", raw_id)
                if not safe_id:
                    safe_id = f"{role_prefix}_id"
                reserved_ids.add(safe_id)
                if re.match(r"^(?:testsv|truesv)_", safe_id):
                    has_native_dot_collision = True

            parts[0] = mapped_chrom
            raw_records.append(parts)

    if not any(h.startswith("#CHROM") for h in headers):
        headers.append("##fileformat=VCFv4.2")
        headers.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")

    normalize_dots = has_dot_id and (has_unaligned or has_native_dot_collision)
    used_ids = set()
    dup_counters = {}
    dot_counter = 1
    kept = 0
    alignable_count = 0
    symbolic_unaligned_count = 0

    with open(output_vcf, "w", encoding="utf-8") as fout:
        for h in headers:
            fout.write(h + "\n")

        for parts in raw_records:
            vid = parts[2]
            if vid == ".":
                if normalize_dots:
                    cand = f"{role_prefix}_{dot_counter}"
                    dot_counter += 1
                    while cand in reserved_ids or cand in used_ids:
                        cand = f"{role_prefix}_{dot_counter}"
                        dot_counter += 1
                    vid = cand
                    used_ids.add(vid)
            else:
                vid = re.sub(r"[^A-Za-z0-9_.:-]+", "_", vid) or f"{role_prefix}_id"
                if vid in used_ids:
                    cnt = dup_counters.get(vid, 1) + 1
                    cand = f"{vid}__dup{cnt}"
                    while cand in reserved_ids or cand in used_ids:
                        cnt += 1
                        cand = f"{vid}__dup{cnt}"
                    dup_counters[vid] = cnt
                    vid = cand
                used_ids.add(vid)
            parts[2] = vid

            # Ensure data lines never contain '#' (which native `grep -v '#'` would strip)
            if "#" in "\t".join(parts):
                parts = [p.replace("#", "_") for p in parts]

            if _is_svbenchmark_v036_alignable(parts[3], parts[4], parts[7]):
                alignable_count += 1
            else:
                symbolic_unaligned_count += 1

            fout.write("\t".join(parts) + "\n")
            kept += 1

    logf.write(
        f"🔧 Prepared {role_prefix} VCF ({os.path.basename(input_vcf)}): "
        f"kept={kept} (alignable={alignable_count}, unaligned_symbolic={symbolic_unaligned_count}), "
        f"dropped_off_ref={dropped_off_ref}, dropped_oob={dropped_oob}, dropped_malformed={dropped_malformed}\n"
    )
    logf.flush()
    return {
        "kept": kept,
        "alignable": alignable_count,
        "unaligned_symbolic": symbolic_unaligned_count,
        "dropped_off_ref": dropped_off_ref,
        "dropped_oob": dropped_oob,
        "dropped_malformed": dropped_malformed,
    }


def prepare_bed_for_svbenchmark(input_bed, output_bed, fai_contigs, logf):
    """Normalize BED chromosome names to match reference .fai and write plain-text 3+ col BED."""
    kept = 0
    dropped = 0
    with _open_any(input_bed) as fin, open(output_bed, "w", encoding="utf-8") as fout:
        for line in fin:
            clean_ln = line.rstrip("\r\n")
            if not clean_ln.strip() or clean_ln.startswith(("#", "track", "browser")):
                continue
            parts = clean_ln.split("\t")
            if len(parts) < 3:
                dropped += 1
                continue
            mapped = _map_chrom_to_fai(parts[0], fai_contigs)
            if not mapped:
                dropped += 1
                continue
            parts[0] = mapped
            fout.write("\t".join(parts) + "\n")
            kept += 1

    logf.write(f"🔧 Prepared BED ({os.path.basename(input_bed)}): kept={kept}, dropped={dropped}\n")
    logf.flush()
    return kept, dropped


def _svbenchmark_variant_size(fields):
    """Mirror SVbenchmark v0.36 retrieve_variant_size() exactly."""
    info = fields[7] if len(fields) > 7 else ""
    m = re.search(r"SVLEN=-?(\d+)", info)
    if m:
        return int(m.group(1))
    ref = fields[3] if len(fields) > 3 else "."
    alt = fields[4] if len(fields) > 4 else "."
    if ref != "." and alt != ".":
        return abs(len(ref) - len(alt))
    return 0


def _collect_evaluated_lines(prepared_vcf, bed_path, filter_str, minsize, strict_gt, env):
    """
    Reproduce SVbenchmark v0.36 write_fp_fn_variants() input filtering
    (construct_variant_command + optional FILTER + minsize comparison).
    """
    if bed_path:
        res = subprocess.run(
            ["bedtools", "intersect", "-a", prepared_vcf, "-b", bed_path, "-u", "-wa"],
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            env=env,
            timeout=600,
        )
        res.check_returncode()
        raw_lines = [ln.rstrip("\r\n") for ln in res.stdout.splitlines() if ln.strip() and not ln.startswith("#")]
    else:
        with open(prepared_vcf, "r", encoding="utf-8") as fin:
            raw_lines = [ln.rstrip("\r\n") for ln in fin if ln.strip() and "#" not in ln]

    evaluated = []
    for ln in raw_lines:
        fields = ln.split("\t")
        if len(fields) < 8:
            continue
        if filter_str not in (None, "", "0") and fields[6] != filter_str:
            continue
        varsize = _svbenchmark_variant_size(fields)
        if minsize:
            if strict_gt:
                if not (varsize > minsize):
                    continue
            else:
                if not (varsize >= minsize):
                    continue
        evaluated.append(ln)
    return evaluated


def _subtract_error_lines(evaluated_lines, error_vcf_path, label):
    error_counts = Counter()
    if error_vcf_path and os.path.exists(error_vcf_path):
        with _open_any(error_vcf_path) as f:
            for ln in f:
                s = ln.rstrip("\r\n")
                if not s.strip() or s.startswith("#"):
                    continue
                error_counts[s] += 1

    remaining = Counter(error_counts)
    tp_lines = []
    for ln in evaluated_lines:
        if remaining[ln] > 0:
            remaining[ln] -= 1
        else:
            tp_lines.append(ln)

    leftover = sum(remaining.values())
    if leftover != 0:
        raise RuntimeError(
            f"SVbenchmark {label} reconstruction mismatch: {leftover} error records "
            f"could not be matched back to the evaluated VCF lines."
        )
    return tp_lines


def _write_vcf_with_header(template_vcf, body_lines, output_vcf):
    headers = []
    with _open_any(template_vcf) as fin:
        for ln in fin:
            if ln.startswith("#"):
                headers.append(ln.rstrip("\n"))
            else:
                break
    with open(output_vcf, "w", encoding="utf-8") as fout:
        for h in headers:
            fout.write(h + "\n")
        for ln in body_lines:
            fout.write(ln + "\n")


def derive_svbenchmark_tp_vcfs(
    prepared_test_vcf,
    prepared_truth_vcf,
    fp_vcf,
    fn_vcf,
    out_ptp_vcf,
    out_dtp_vcf,
    report_metrics,
    bed_path=None,
    testfilter=None,
    truthfilter=None,
    minsize=0,
    env=None,
):
    """
    Derive SVbenchmark test-side TP (PTP) and truth-side TP (DTP) VCFs by subtracting
    native falsepositives.vcf and falsenegatives.vcf from the evaluated records, and verify
    exact count agreement with benchmark.report.
    """
    minsize_val = int(minsize) if minsize not in (None, "") else 0

    eval_test = _collect_evaluated_lines(
        prepared_test_vcf, bed_path, testfilter, minsize_val, strict_gt=True, env=env
    )
    ptp_lines = _subtract_error_lines(eval_test, fp_vcf, "PTP")

    eval_truth = _collect_evaluated_lines(
        prepared_truth_vcf, bed_path, truthfilter, minsize_val, strict_gt=False, env=env
    )
    dtp_lines = _subtract_error_lines(eval_truth, fn_vcf, "DTP")

    expected_ptp = int(report_metrics["PTP"])
    expected_dtp = int(report_metrics["DTP"])

    if len(ptp_lines) != expected_ptp:
        raise RuntimeError(
            f"Derived PTP record count ({len(ptp_lines)}) does not match SVbenchmark.report PTP ({expected_ptp})."
        )
    if len(dtp_lines) != expected_dtp:
        raise RuntimeError(
            f"Derived DTP record count ({len(dtp_lines)}) does not match SVbenchmark.report DTP ({expected_dtp})."
        )

    _write_vcf_with_header(prepared_test_vcf, ptp_lines, out_ptp_vcf)
    _write_vcf_with_header(prepared_truth_vcf, dtp_lines, out_dtp_vcf)
    return len(dtp_lines), len(ptp_lines)


def run_svbenchmark_pipeline(truth_choice, truth_vcf_uploaded, test_vcf, reference_fa, params=None):
    """
    End-to-end SVbenchmark v0.36 pipeline:
      stage inputs -> check/index reference .fai -> prepare VCFs/BED ->
      run SVbenchmark (LC_ALL=C, cwd=output_dir) -> verify & derive DTP/PTP VCFs.
    """
    if truth_choice == "univar":
        truth_vcf = univar_path()
        if not os.path.exists(truth_vcf):
            return html.Div("❌ Univar SV catalog (univar.vcf) not found.", style={"color": "red"}), None
    else:
        if not truth_vcf_uploaded:
            return html.Div("❌ No custom truth VCF uploaded.", style={"color": "red"}), None
        truth_vcf = os.path.abspath(truth_vcf_uploaded)

    if not test_vcf or not os.path.exists(test_vcf):
        return html.Div("❌ Test VCF file not found.", style={"color": "red"}), None

    reference_fa = os.path.abspath(reference_fa)
    if not os.path.exists(reference_fa):
        return html.Div(f"❌ Reference FASTA file not found: {reference_fa}", style={"color": "red"}), None

    try:
        params = _validate_svbenchmark_params(params)
    except ValueError as ve:
        return html.Div(f"❌ Invalid SVbenchmark parameter: {ve}", style={"color": "red"}), None

    ts = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = os.path.abspath(os.path.join(session_path(SVBENCHMARK_OUTPUT_DIR), f"run_{ts}_{uuid.uuid4().hex[:6]}"))
    inputs_dir = os.path.join(run_dir, "inputs")
    output_dir = os.path.join(run_dir, "svbenchmark_output")
    os.makedirs(inputs_dir, exist_ok=False)
    os.makedirs(output_dir, exist_ok=False)

    truth_original_path = os.path.abspath(truth_vcf)
    test_original_path = os.path.abspath(test_vcf)

    truth_run_vcf = _copy_input_to_run_folder(truth_original_path, inputs_dir, "truth_input")
    test_run_vcf = _copy_input_to_run_folder(test_original_path, inputs_dir, "test_input")

    bed_original_path = None
    bed_run_path = None
    if params.get("--includebed"):
        bed_original_path = os.path.abspath(params["--includebed"])
        if not os.path.exists(bed_original_path):
            return html.Div(f"❌ BED file not found: {bed_original_path}", style={"color": "red"}), None
        bed_run_path = _copy_input_to_run_folder(bed_original_path, inputs_dir, "bed_input")

    _remove_from_svb_upload_cache(truth_original_path)
    _remove_from_svb_upload_cache(test_original_path)
    if bed_original_path:
        _remove_from_svb_upload_cache(bed_original_path)

    manifest_path = os.path.join(inputs_dir, "input_manifest.txt")
    _write_svbenchmark_input_manifest(
        manifest_path=manifest_path,
        truth_original=truth_original_path,
        truth_run=truth_run_vcf,
        test_original=test_original_path,
        test_run=test_run_vcf,
        reference_fa=reference_fa,
        bed_original=bed_original_path,
        bed_run=bed_run_path,
    )

    log_path = os.path.join(run_dir, "svbenchmark_run.log")
    with open(log_path, "w", encoding="utf-8") as logf:
        try:
            cmd_prefix, env = resolve_svbenchmark_env_and_cmd(require_bedtools=bool(bed_run_path))
            logf.write(f"🔧 Using reference FASTA: {reference_fa}\n")
            fai_path = reference_fa + ".fai"
            if os.path.exists(fai_path):
                logf.write(f"✅ Existing FASTA index found: {fai_path}\n")
            else:
                samtools_bin = shutil.which("samtools", path=env.get("PATH")) or "samtools"
                logf.write("🔧 FASTA index not found. Creating .fai with samtools faidx\n")
                _run_cmd([samtools_bin, "faidx", reference_fa], logf, env=env)
            if not os.path.exists(fai_path):
                raise FileNotFoundError(f"FASTA index could not be created: {fai_path}")

            fai_contigs = _read_fai_contigs(fai_path)
            truth_prepared = os.path.join(run_dir, "truth.prepared.vcf")
            test_prepared = os.path.join(run_dir, "test.prepared.vcf")
            truth_stats = prepare_vcf_for_svbenchmark(truth_run_vcf, truth_prepared, fai_contigs, "svb_truth", logf)
            test_stats = prepare_vcf_for_svbenchmark(test_run_vcf, test_prepared, fai_contigs, "svb_test", logf)

            bed_prepared = None
            bed_kept = None
            bed_dropped = 0
            if bed_run_path:
                bed_prepared = os.path.join(run_dir, "include.prepared.bed")
                bed_kept, bed_dropped = prepare_bed_for_svbenchmark(bed_run_path, bed_prepared, fai_contigs, logf)
                if bed_kept == 0:
                    raise ValueError(
                        "Provided --includebed file yielded 0 valid genomic intervals matching reference contigs."
                    )

            prefix_abs = os.path.join(output_dir, "svbenchmark")
            svb_cmd = list(cmd_prefix) + [
                "--ref", reference_fa,
                "--test", os.path.abspath(test_prepared),
                "--truth", os.path.abspath(truth_prepared),
                "--prefix", prefix_abs,
            ]
            if bed_prepared:
                svb_cmd += ["--includebed", os.path.abspath(bed_prepared)]

            for key in ("--maxdist", "--normshift", "--normsizediff", "--normdist", "--minsize", "--testfilter", "--truthfilter"):
                if key in params and params[key] not in (None, ""):
                    svb_cmd += [key, str(params[key])]

            logf.write("🚀 Running SVbenchmark\n")
            _run_cmd(svb_cmd, logf, env=env, cwd=output_dir)

            report_path = f"{prefix_abs}.report"
            fp_path = f"{prefix_abs}.falsepositives.vcf"
            fn_path = f"{prefix_abs}.falsenegatives.vcf"
            distances_path = f"{prefix_abs}.distances"
            tool_log_path = f"{prefix_abs}.log"

            if not os.path.exists(report_path):
                raise FileNotFoundError(f"Expected SVbenchmark report not generated: {report_path}")

            with open(report_path, "r", encoding="utf-8", errors="replace") as rf:
                report_df = parse_svbenchmark_report_text(rf.read())
            report_map = dict(zip(report_df["Metric"], report_df["Value"]))

            dtp_path = os.path.join(output_dir, "derived_dtp.vcf")
            ptp_path = os.path.join(output_dir, "derived_ptp.vcf")
            derive_svbenchmark_tp_vcfs(
                prepared_test_vcf=test_prepared,
                prepared_truth_vcf=truth_prepared,
                fp_vcf=fp_path,
                fn_vcf=fn_path,
                out_ptp_vcf=ptp_path,
                out_dtp_vcf=dtp_path,
                report_metrics=report_map,
                bed_path=bed_prepared,
                testfilter=params.get("--testfilter") or None,
                truthfilter=params.get("--truthfilter") or None,
                minsize=params.get("--minsize") or 0,
                env=env,
            )

            status_children = [
                html.Div("✅ SVbenchmark completed."),
                html.Div(f"📁 Run ID: {os.path.basename(run_dir)}"),
            ]
            if (params.get("--minsize") or 0) > 0:
                ms = int(params["--minsize"])
                status_children.append(
                    html.Div(
                        f"ℹ️ --minsize {ms}: SVbenchmark v0.36 evaluates Truth >= {ms} bp vs Test > {ms} bp.",
                        style={"color": "#0c5460", "fontSize": "13px", "marginTop": "4px"}
                    )
                )
            drop_notes = []
            for label_s, st in (("Truth VCF", truth_stats), ("Test VCF", test_stats)):
                parts_d = []
                if st["dropped_off_ref"]:
                    parts_d.append(f"{st['dropped_off_ref']} off-reference contig")
                if st["dropped_oob"]:
                    parts_d.append(f"{st['dropped_oob']} out-of-bounds")
                if st["dropped_malformed"]:
                    parts_d.append(f"{st['dropped_malformed']} malformed")
                if parts_d:
                    drop_notes.append(f"{label_s}: dropped " + ", ".join(parts_d))
            if bed_dropped:
                drop_notes.append(f"BED: dropped {bed_dropped} off-reference/malformed intervals")
            if drop_notes:
                status_children.append(
                    html.Div(
                        "⚠️ Preprocessing notice — " + "; ".join(drop_notes) + ".",
                        style={"color": "#856404", "fontSize": "13px", "marginTop": "4px"}
                    )
                )
            if truth_stats["unaligned_symbolic"] > 0 or test_stats["unaligned_symbolic"] > 0:
                status_children.append(
                    html.Div(
                        f"ℹ️ Note: {test_stats['unaligned_symbolic']} test and {truth_stats['unaligned_symbolic']} truth "
                        f"non-sequence/non-<DEL> symbolic records cannot be haplotype-aligned by SVbenchmark v0.36 and "
                        f"are counted as automatic FP/FN if not excluded by filters or --minsize.",
                        style={"color": "#856404", "fontSize": "13px", "marginTop": "4px"}
                    )
                )
            status_children.append(html.Br())

            run_params_meta = {
                "maxdist": params.get("--maxdist", 100000),
                "normshift": params.get("--normshift", 1.0),
                "normsizediff": params.get("--normsizediff", 1.0),
                "normdist": params.get("--normdist", 1.0),
                "minsize": params.get("--minsize", 0),
                "testfilter": params.get("--testfilter"),
                "truthfilter": params.get("--truthfilter"),
            }

            return html.Div(status_children), {
                "report": report_path,
                "fp": fp_path,
                "fn": fn_path,
                "dtp": dtp_path,
                "ptp": ptp_path,
                "distances": distances_path,
                "log": tool_log_path,
                "run_dir": run_dir,
                "params": run_params_meta,
                "contig_lengths": fai_contigs,
            }
        except Exception as e:
            logf.write(f"❌ SVbenchmark error: {e}\n")
            return html.Div(f"❌ SVbenchmark error: {e}", style={"color": "red"}), None


# ---------------------------------------------------------------------------
# SVbenchmark Record Parsing & Visualization Helpers
# ---------------------------------------------------------------------------

def _infer_svtype_from_row(ref, alt, info_str):
    m = re.search(r"(?:^|;)SVTYPE=([^;]+)", str(info_str))
    if m:
        return m.group(1).strip().upper()
    alt_s = str(alt).strip().upper()
    if alt_s.startswith("<") and alt_s.endswith(">"):
        return alt_s[1:-1].split(":", 1)[0]
    if "[" in alt_s or "]" in alt_s:
        return "BND"
    ref_s = str(ref).strip()
    if _ATGC_RE.fullmatch(ref_s) and _ATGC_RE.fullmatch(alt_s):
        if len(ref_s) > len(alt_s):
            return "DEL"
        if len(alt_s) > len(ref_s):
            return "INS"
        return "SNV"
    return "UNK"


def _infer_svlen_from_row(pos, ref, alt, info_str, svtype):
    m = re.search(r"(?:^|;)SVLEN=(-?\d+)", str(info_str))
    if m:
        return int(m.group(1))
    m_end = re.search(r"(?:^|;)END=(\d+)", str(info_str))
    if m_end and pos is not None:
        length = abs(int(m_end.group(1)) - int(pos))
        if svtype == "DEL":
            return -length
        if length > 0:
            return length
    ref_s = str(ref).strip()
    alt_s = str(alt).strip()
    if _ATGC_RE.fullmatch(ref_s) and _ATGC_RE.fullmatch(alt_s):
        return len(alt_s) - len(ref_s)
    return None


def _load_and_tag_svbenchmark(vcf_path, tag):
    """Load an SVbenchmark VCF (headered or headerless, plain or .gz) and tag source."""
    if not vcf_path or not os.path.exists(vcf_path):
        return None

    rows = []
    with _open_any(vcf_path) as f:
        for line in f:
            clean_ln = line.rstrip("\r\n")
            if clean_ln.startswith("#") or not clean_ln.strip():
                continue
            parts = clean_ln.split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0].strip()
            if chrom.startswith("chr"):
                chrom = chrom[3:]
            try:
                pos = int(parts[1])
            except ValueError:
                continue
            ref = parts[3].strip()
            alt = parts[4].strip()
            qual = pd.to_numeric(parts[5], errors="coerce")
            info_str = parts[7].strip()
            svtype = _infer_svtype_from_row(ref, alt, info_str)
            svlen = _infer_svlen_from_row(pos, ref, alt, info_str, svtype)
            rows.append({
                "CHROM": chrom,
                "VCF_CHROM": parts[0].strip(),
                "POS": pos,
                "ID": parts[2].strip(),
                "REF": ref,
                "ALT": alt,
                "QUAL": qual,
                "FILTER": parts[6].strip(),
                "INFO": info_str,
                "SVTYPE": svtype,
                "SVLEN": svlen,
                "__SOURCE__": tag,
            })

    if not rows:
        return None
    df = pd.DataFrame(rows)
    df["SVLEN"] = pd.to_numeric(df["SVLEN"], errors="coerce")
    df["QUAL"] = pd.to_numeric(df["QUAL"], errors="coerce")
    return df


def _grouped_basic_section(title, pairs):
    dfs = []
    for p, lab in pairs:
        d = _load_and_tag_svbenchmark(p, lab)
        if d is not None and not d.empty:
            dfs.append(d)
    if not dfs:
        return html.Div(f"⚠️ {title}: no data.")

    data = pd.concat(dfs, ignore_index=True)

    sv_df = (
        data.dropna(subset=["SVTYPE"])
        .groupby(["__SOURCE__", "SVTYPE"])
        .size()
        .reset_index(name="Count")
    )
    fig_svtype = px.bar(
        sv_df,
        x="SVTYPE",
        y="Count",
        color="__SOURCE__",
        color_discrete_sequence=px.colors.qualitative.Set2,
        barmode="group",
        title=f"{title} — SVTYPE Distribution (Grouped)",
    )
    fig_svtype.update_layout(margin=dict(l=20, r=20, t=60, b=30), height=420)

    chrom_order = sort_chromosomes(data["CHROM"].unique())
    chrom_df = data.copy()
    if not chrom_df.empty:
        chrom_df["CHROM"] = pd.Categorical(chrom_df["CHROM"], categories=chrom_order, ordered=True)
        chrom_df = (
            chrom_df.groupby(["__SOURCE__", "CHROM"], observed=False)
            .size()
            .reset_index(name="Variant Count")
            .sort_values(["CHROM", "__SOURCE__"])
        )
    else:
        chrom_df = pd.DataFrame(columns=["__SOURCE__", "CHROM", "Variant Count"])

    if chrom_df.empty:
        chr_component = html.Div("⚠️ No chromosome records to plot.")
    else:
        fig_chr = px.bar(
            chrom_df,
            x="CHROM",
            y="Variant Count",
            color="__SOURCE__",
            color_discrete_sequence=px.colors.qualitative.Set2,
            barmode="group",
            title=f"{title} — Chromosome-wise Distribution (Grouped)",
        )
        fig_chr.update_layout(margin=dict(l=20, r=20, t=60, b=30), height=420)
        chr_component = dcc.Graph(figure=fig_chr)

    svlen_df = data.dropna(subset=["SVTYPE", "SVLEN"]).copy()
    if svlen_df.empty:
        svlen_hist_component = html.Div("⚠️ No variant length (SVLEN / END) annotations available for length distribution.")
        svlen_violin_component = html.Div()
    else:
        # Use absolute magnitude so positive (e.g. GIAB) and negative (e.g. Manta) DEL sizes compare cleanly
        svlen_df["Absolute SVLEN (bp)"] = svlen_df["SVLEN"].abs()
        fig_svlen = px.histogram(
            svlen_df,
            x="Absolute SVLEN (bp)",
            color="__SOURCE__",
            color_discrete_sequence=px.colors.qualitative.Set2,
            nbins=40,
            title=f"{title} — SVLEN Histogram (by Source, |SVLEN|)",
        )
        fig_svlen.update_layout(margin=dict(l=20, r=20, t=60, b=30), height=420)
        svlen_hist_component = dcc.Graph(figure=fig_svlen)

        fig_violin = px.violin(
            svlen_df,
            x="SVTYPE",
            y="Absolute SVLEN (bp)",
            color="__SOURCE__",
            color_discrete_sequence=px.colors.qualitative.Set2,
            box=True,
            points="all",
            title=f"{title} — SVLEN by SVTYPE (Grouped Violin, |SVLEN|)",
        )
        fig_violin.update_layout(margin=dict(l=20, r=20, t=60, b=30), height=480)
        svlen_violin_component = dcc.Graph(figure=fig_violin)

    all_types = sorted(sv_df["SVTYPE"].unique().tolist())
    preferred = ["DEL", "INS", "DUP", "INV", "BND", "CNV"]
    ordered_types = [t for t in preferred if t in all_types] + [t for t in all_types if t not in preferred]

    fig_spider = go.Figure()
    if ordered_types:
        pivot = (
            sv_df.pivot_table(index="SVTYPE", columns="__SOURCE__", values="Count", aggfunc="sum")
            .reindex(index=ordered_types)
            .fillna(0)
            .astype(int)
        )
        thetas = ordered_types + [ordered_types[0]]
        palette = px.colors.qualitative.Set2
        for idx, lab in enumerate(sv_df["__SOURCE__"].drop_duplicates().tolist()):
            r_vals = pivot[lab].tolist() if lab in pivot.columns else [0] * len(ordered_types)
            fig_spider.add_trace(go.Scatterpolar(
                r=r_vals + [r_vals[0]],
                theta=thetas,
                fill='toself',
                name=lab,
                line=dict(width=2, color=palette[idx % len(palette)]),
                opacity=0.6,
            ))

    fig_spider.update_layout(
        polar=dict(radialaxis=dict(visible=True)),
        title=f"{title} — Variant Type Radar Chart",
        showlegend=True,
        margin=dict(l=20, r=20, t=60, b=30),
        height=480,
    )

    return html.Div([
        html.H4(title, style={'marginTop': '15px'}),
        dcc.Graph(figure=fig_svtype),
        dcc.Graph(figure=fig_spider),
        chr_component,
        svlen_hist_component,
        svlen_violin_component,
    ])


def svbenchmark_artifact_category(path):
    name = Path(path).name.lower().removesuffix(".gz").removesuffix(".vcf")
    for suffix, category in (
        (".falsepositives", "FP"), (".falsenegatives", "FN"),
        ("derived_dtp", "DTP"), ("derived_ptp", "PTP"),
    ):
        if name.endswith(suffix):
            return category
    return "Uploaded variants"


def build_svbenchmark_circos_data(pairs, contig_lengths=None):
    """Serialize individual called variants with 1-based VCF coordinates."""
    lengths = dict(contig_lengths or {})
    headers = {}
    extents = {}
    tracks = []
    for path, category in pairs:
        df = _load_and_tag_svbenchmark(path, category)
        if df is None or df.empty:
            continue
        with _open_any(path) as stream:
            for line in stream:
                if not line.startswith("#"):
                    break
                declaration = line.strip().removeprefix("##contig=<").removesuffix(">")
                if not line.startswith("##contig=<"):
                    continue
                fields = dict(re.findall(r'([\w.]+)=("(?:[^"\\]|\\.)*"|[^,]*)', declaration))
                chrom = fields.get("ID", "").strip('"')
                length = fields.get("length", "").strip('"')
                if chrom and length.isdecimal():
                    headers[chrom] = int(length)
        records = []
        for row in df.itertuples(index=False):
            # The shared reader normalizes the prefix for plots. Restore the
            # original VCF contig spelling for Circos labels and tooltips.
            chrom = row.VCF_CHROM
            if not chrom or row.POS < 1:
                continue
            end_match = re.search(r"(?:^|;)END=(\d+)(?:;|$)", row.INFO)
            end = int(end_match[1]) if end_match and int(end_match[1]) >= row.POS else None
            if end is None and _ATGC_RE.fullmatch(row.REF) and _ATGC_RE.fullmatch(row.ALT):
                end = row.POS + len(row.REF) - 1
            extents[chrom] = max(extents.get(chrom, 0), end or row.POS)
            records.append({
                "chrom": chrom, "pos": row.POS, "end": end, "svtype": row.SVTYPE,
                "svlen": int(row.SVLEN) if pd.notna(row.SVLEN) else None,
            })
        if records:
            tracks.append({"name": category, "type": "scatter", "data": records})

    layout = []
    for chrom in sort_chromosomes(extents):
        length = lengths.get(chrom) or headers.get(chrom)
        layout.append({
            "id": chrom, "label": chrom,
            "color": chrom_color_map.get(chrom, "#8899a8"),
            "len": max(length or 0, extents[chrom]),
            "reference_length_known": bool(length and length >= extents[chrom]),
        })
    return {"layout": layout, "tracks": tracks}


_CIRCOS_BIN_SIZE = 10_000_000


def _svbenchmark_circos_histogram(data, chromosomes, svtypes, categories):
    """Count VCF starts in 1-based, inclusive bins and stack SV types by category."""
    selected_chroms = set(chromosomes or ())
    selected_types = set(svtypes or ())
    selected_categories = set(categories or ())
    layout = [item for item in data["layout"] if item["id"] in selected_chroms]
    fig = go.Figure()
    span = sum(item["len"] for item in layout)
    gap = min(2, 50 / max(len(layout), 1))
    angle = 0
    sectors = {}
    labels = []
    for item in layout:
        width = (360 - gap * len(layout)) * item["len"] / span
        sectors[item["id"]] = (angle, width / item["len"], item["len"])
        labels.append(angle + width / 2)
        arc = np.linspace(angle, angle + width, max(4, math.ceil(width)))
        fig.add_trace(go.Scatterpolar(
            theta=arc, r=[1] * len(arc), mode="lines",
            line=dict(color=item["color"], width=10), hoverinfo="skip", showlegend=False,
        ))
        angle += width + gap

    counts_by_category = {}
    max_count = 1
    all_types = set()
    for track in data["tracks"]:
        bins = defaultdict(Counter)
        for record in track["data"]:
            start = (record["pos"] - 1) // _CIRCOS_BIN_SIZE * _CIRCOS_BIN_SIZE
            bins[record["chrom"], start][record["svtype"]] += 1
            all_types.add(record["svtype"])
        counts_by_category[track["name"]] = bins
        max_count = max(max_count, max((sum(counts.values()) for counts in bins.values()), default=0))

    # Fixed radii and a shared count scale keep the two tracks comparable after filtering.
    palette = px.colors.qualitative.Set2
    colors = {svtype: svtype_colors.get(svtype, palette[i % len(palette)])
              for i, svtype in enumerate(sorted(all_types))}
    step = 0.68 / max(len(counts_by_category), 1)
    bar_scale = step * 0.84 / max_count
    legend_types = set()
    for index, (category, bins) in enumerate(sorted(counts_by_category.items())):
        if category not in selected_categories:
            continue
        baseline = 0.24 + index * step
        bars_by_type = defaultdict(list)
        for (chrom, start), counts in sorted(bins.items()):
            if chrom not in sectors:
                continue
            origin, degrees_per_bp, length = sectors[chrom]
            end = min(start + _CIRCOS_BIN_SIZE, length)
            theta = origin + (start + end) / 2 * degrees_per_bp
            width = (end - start) * degrees_per_bp * 0.92
            base = baseline
            for svtype in sorted(counts.keys() & selected_types):
                height = counts[svtype] * bar_scale
                bars_by_type[svtype].append(
                    (theta, width, base, height, chrom, start + 1, end, counts[svtype], category, svtype)
                )
                base += height
        if bars_by_type:
            fig.add_trace(go.Scatterpolar(
                theta=np.linspace(0, 360, 361), r=[baseline] * 361, mode="lines",
                line=dict(color="#dce2e8", width=1), hoverinfo="skip", showlegend=False,
            ))
        for svtype, bars in sorted(bars_by_type.items()):
            theta, widths, bases, heights, *hover_columns = zip(*bars)
            fig.add_trace(go.Barpolar(
                theta=theta, width=widths, base=bases, r=heights, marker_color=colors[svtype],
                name=svtype, legendgroup=svtype, showlegend=svtype not in legend_types,
                customdata=list(zip(*hover_columns)),
                hovertemplate=(
                    "%{customdata[0]}:%{customdata[1]:,}–%{customdata[2]:,}"
                    "<br>SVTYPE %{customdata[5]}<br>Category %{customdata[4]}"
                    "<br>Variant count %{customdata[3]:,}<extra></extra>"
                ),
            ))
            legend_types.add(svtype)

    if not legend_types:
        fig.add_annotation(text="No variants match the selected filters.", x=0.5, y=0.5, showarrow=False)
    fig.update_layout(
        title="SVbenchmark Circos Histogram", template="plotly_white", height=690,
        margin=dict(l=32, r=32, t=56, b=58),
        polar=dict(
            barmode="overlay",
            angularaxis=dict(direction="clockwise", rotation=90, tickmode="array", tickvals=labels,
                             ticktext=[item["label"] for item in layout], showline=False, showgrid=False, ticks=""),
            radialaxis=dict(range=[0, 1.10], visible=False),
        ),
        legend=dict(orientation="h", y=-0.06, itemclick=False, itemdoubleclick=False),
    )
    return fig


def svbenchmark_circos_figure(data, chromosomes, svtypes, categories, view="histogram"):
    if view != "points":
        return _svbenchmark_circos_histogram(data, chromosomes, svtypes, categories)

    selected = set(chromosomes or ())
    layout = [item for item in data["layout"] if item["id"] in selected]
    by_chrom = {}
    fig = go.Figure()
    palette = px.colors.qualitative.Set2

    # Use the full dataset to keep each ring in place when filters change.
    categories_by_type = defaultdict(set)
    for track in data["tracks"]:
        for record in track["data"]:
            categories_by_type[record["svtype"]].add(track["name"])
    ring_width = min(0.24, 0.60 / max(len(categories_by_type), 1))
    radii = {}
    colors = {}
    for index, svtype in enumerate(sorted(categories_by_type)):
        center = 0.90 - (index + 0.5) * ring_width
        track_names = sorted(categories_by_type[svtype])
        offsets = [0.0]
        if len(track_names) > 1:
            offsets = np.linspace(-ring_width / 6, ring_width / 6, len(track_names))
        for track_name, offset in zip(track_names, offsets):
            radii[svtype, track_name] = center + offset
        colors[svtype] = svtype_colors.get(svtype, palette[index % len(palette)])

    span = sum(item["len"] for item in layout)
    gap = min(0.035, 0.9 / max(len(layout), 1))
    angle = math.pi / 2
    label_x, label_y, labels = [], [], []
    for item in layout:
        width = (2 * math.pi - gap * len(layout)) * item["len"] / span
        arc = np.linspace(angle, angle - width, max(4, math.ceil(width * 90)))
        fig.add_trace(go.Scatter(
            x=np.cos(arc), y=np.sin(arc), mode="lines",
            line=dict(color=item["color"], width=10), hoverinfo="skip", showlegend=False,
        ))
        midpoint = angle - width / 2
        label_x.append(1.10 * math.cos(midpoint))
        label_y.append(1.10 * math.sin(midpoint))
        labels.append(item["label"])
        by_chrom[item["id"]] = (angle, width / item["len"])
        angle -= width + gap
    if labels:
        fig.add_trace(go.Scatter(
            x=label_x, y=label_y, text=labels, mode="text",
            textfont=dict(size=11), hoverinfo="skip", showlegend=False,
        ))

    allowed_types = set(svtypes or ())
    for track in data["tracks"]:
        category = track["name"]
        if category not in (categories or ()):
            continue
        grouped = defaultdict(list)
        for record in track["data"]:
            if record["chrom"] in by_chrom and record["svtype"] in allowed_types:
                grouped[record["svtype"]].append(record)
        for svtype, records in sorted(grouped.items()):
            radius = radii[svtype, category]
            fig.add_shape(
                type="circle", x0=-radius, y0=-radius, x1=radius, y1=radius,
                line=dict(color="#dce2e8", width=1), layer="below",
            )
            angles = [by_chrom[r["chrom"]][0] - (r["pos"] - 1) * by_chrom[r["chrom"]][1] for r in records]
            fig.add_trace(go.Scatter(
                x=radius * np.cos(angles), y=radius * np.sin(angles),
                mode="markers", name=f"{category} · {svtype}", legendgroup=category,
                marker=dict(color=colors[svtype], size=5, opacity=0.72,
                            symbol="diamond" if category == "PTP" else "circle"),
                customdata=[
                    [r["chrom"], str(r["pos"]), str(r["end"]) if r["end"] is not None else "Unavailable",
                     svtype, str(r["svlen"]) if r["svlen"] is not None else "Unavailable", category]
                    for r in records
                ],
                hovertemplate=(
                    "Chromosome %{customdata[0]}<br>POS %{customdata[1]}<br>END %{customdata[2]}"
                    "<br>SVTYPE %{customdata[3]}<br>SVLEN (bp) %{customdata[4]}"
                    "<br>Category %{customdata[5]}<extra></extra>"
                ),
            ))

    if not any(trace.mode == "markers" for trace in fig.data):
        fig.add_annotation(text="No variants match the selected filters.", x=0, y=0, showarrow=False)
    fig.update_layout(
        title="SVbenchmark Circos", template="plotly_white", height=690,
        margin=dict(l=32, r=32, t=56, b=38), hovermode="closest",
        yaxis=dict(visible=False, range=[-1.27, 1.27], scaleanchor="x", scaleratio=1),
        xaxis=dict(visible=False, range=[-1.27, 1.27], constrain="domain"),
        legend=dict(orientation="h", y=-0.04, groupclick="toggleitem"),
    )
    return fig


def svbenchmark_circos_graph(figure, view):
    # Plotly stores reset bounds when mounting a subplot. Remount when switching subplot types.
    return html.Div(dcc.Graph(
        figure=figure, config={"scrollZoom": True, "displaylogo": False, "displayModeBar": True},
    ), key=view)


def build_svbenchmark_circos_panel(data, scope):
    chroms = [item["id"] for item in data["layout"]]
    categories = [track["name"] for track in data["tracks"]]
    svtypes = sorted({r["svtype"] for track in data["tracks"] for r in track["data"]})
    figure = svbenchmark_circos_figure(data, chroms, svtypes, categories)
    controls = [
        html.Div([
            html.Label(label),
            dcc.Dropdown(id={"type": f"svb-circos-{name}", "scope": scope},
                         options=values, value=values, multi=True),
        ], id=f"svb-circos-{scope}-{name}", style={"flex": "1 1 210px", "minWidth": "180px"})
        for name, label, values in (
            ("chromosomes", "Chromosomes", chroms),
            ("svtypes", "SV types", svtypes),
            ("categories", "Variant tracks", categories),
        )
    ]
    notes = [
        "Histogram bars count variant starts in 10 Mb bins. Colors show SV types and tracks share a count scale.",
        "Choose Variant points to inspect individual records. Run archives contain the full tracks.",
    ]
    if {"DTP", "PTP"} <= set(categories):
        notes.insert(1, "In the histogram, DTP is the inner track and PTP is the outer track.")
    if any(not item["reference_length_known"] for item in data["layout"]):
        notes.append("If a contig length is missing or too short, its sector extends to the furthest record coordinate.")
    return html.Div([
        dcc.Store(id={"type": "svb-circos-data", "scope": scope}, data=data),
        html.Div(
            dcc.RadioItems(id={"type": "svb-circos-view", "scope": scope}, inline=True,
                           options=[{"label": "Histogram", "value": "histogram"},
                                    {"label": "Variant points", "value": "points"}],
                           value="histogram", labelStyle={"marginRight": "1rem"}),
            id=f"svb-circos-{scope}-view", className="mb-2",
        ),
        html.Div(controls, style={"display": "flex", "flexWrap": "wrap", "gap": "14px"}),
        html.Small(" ".join(notes), className="text-muted"),
        html.Div(
            svbenchmark_circos_graph(figure, "histogram"),
            id={"type": "svb-circos-figure", "scope": scope},
        ),
    ], id="circos-svbenchmark" if scope == "comparison" else "circos-plot"), figure


def plot_manhattan_svbenchmark(pairs, selected_svtypes=None, threshold=6):
    """
    Manhattan plot for SVbenchmark (DTP vs PTP), grouped by Chromosome x Source.
    Drops rows without finite positive/numeric QUAL scores gracefully.
    """
    dfs = []
    for p, lab in (pairs or []):
        if lab not in ("DTP", "PTP"):
            continue
        d = _load_and_tag_svbenchmark(p, lab)
        if d is not None and not d.empty:
            dfs.append(d)
    if not dfs:
        return html.Div("⚠️ Manhattan: no DTP / PTP data.")

    df = pd.concat(dfs, ignore_index=True)
    if selected_svtypes is not None:
        if len(selected_svtypes) == 0:
            return html.Div("⚠️ Manhattan: no SVTYPE selected.")
        df = df[df["SVTYPE"].isin(selected_svtypes)]
    if df.empty:
        return html.Div("⚠️ Manhattan: no data after SVTYPE filter.")

    qual_missing_dtp = df[df["__SOURCE__"] == "DTP"]["QUAL"].isna().all()
    df = df.dropna(subset=["POS", "QUAL", "SVTYPE"]).copy()
    if df.empty:
        return html.Div("⚠️ Manhattan: no records with numeric QUAL scores available.")

    df["neglog10P"] = df["QUAL"] / 200.0
    df["BP"] = df["POS"]

    offsets = {}
    chrom_labels = dict(zip(df["CHROM"], df["VCF_CHROM"]))
    tick_positions, tick_labels = [], []
    offset = 0.0
    for chrom in sort_chromosomes(df["CHROM"].unique()):
        chr_df = df[df["CHROM"] == chrom]
        offsets[chrom] = offset
        span_max = float(chr_df["BP"].max())
        med = chr_df["BP"].median()
        midpoint = offset + (float(med) if pd.notna(med) else span_max / 2.0)
        tick_positions.append(midpoint)
        tick_labels.append(chrom_labels[chrom])
        offset += span_max + 1_000_000

    df["cumulative_bp"] = df.apply(lambda r: r["BP"] + offsets.get(r["CHROM"], 0.0), axis=1)

    big_palette = (
        px.colors.qualitative.Vivid
        + px.colors.qualitative.Set2
        + px.colors.qualitative.Plotly
        + px.colors.qualitative.Safe
    )
    sv_order = list(pd.unique(df["SVTYPE"]))
    combo_keys = []
    for grp in ("DTP", "PTP"):
        present = df[df["__SOURCE__"] == grp]["SVTYPE"].dropna().unique().tolist()
        ordered = [sv for sv in sv_order if sv in present]
        combo_keys.extend(f"{grp}:{sv}" for sv in ordered)
    combo_color = {k: big_palette[i % len(big_palette)] for i, k in enumerate(combo_keys)}

    fig = go.Figure()
    for chrom in sort_chromosomes(df["CHROM"].unique()):
        chr_label = chrom_labels[chrom]
        for grp in ("DTP", "PTP"):
            sub = df[(df["CHROM"] == chrom) & (df["__SOURCE__"] == grp)]
            if sub.empty:
                continue
            group_label = f"{chr_label}-{grp}"
            present_types = [sv for sv in sv_order if sv in set(sub["SVTYPE"].dropna())]
            legend_name = f"{group_label} ({', '.join(present_types)})" if present_types else group_label
            first = True
            for sv in present_types:
                sv_df = sub[sub["SVTYPE"] == sv]
                if sv_df.empty:
                    continue
                fig.add_trace(go.Scatter(
                    x=sv_df["cumulative_bp"],
                    y=sv_df["neglog10P"],
                    mode="markers",
                    name=legend_name if first else f"{group_label}:{sv}",
                    showlegend=first,
                    legendgroup=group_label,
                    marker=dict(color=combo_color.get(f"{grp}:{sv}", "#999999"), size=4),
                    customdata=sv_df[["CHROM", "POS", "SVTYPE", "SVLEN", "QUAL", "__SOURCE__"]],
                    hovertemplate=(
                        f"LegendGroup: {group_label}<br>"
                        "SRC: %{customdata[5]}<br>"
                        "CHROM: %{customdata[0]}<br>"
                        "POS: %{customdata[1]}<br>"
                        "SVTYPE: %{customdata[2]}<br>"
                        "SVLEN: %{customdata[3]}<br>"
                        "QUAL: %{customdata[4]}<br>"
                        "Scaled QUAL (QUAL / 200): %{y}<extra></extra>"
                    ),
                ))
                first = False

    thr = float(threshold) if threshold is not None else 6.0
    high_df = df[df["neglog10P"] > thr]
    if not high_df.empty:
        fig.add_trace(go.Scatter(
            x=high_df["cumulative_bp"],
            y=high_df["neglog10P"],
            mode="markers",
            name="Points of Interest",
            marker=dict(color="#d62728", size=6),
            showlegend=True,
        ))

    fig.add_shape(
        type="line",
        x0=0,
        x1=float(df["cumulative_bp"].max()) + 1_000_000,
        y0=thr,
        y1=thr,
        line=dict(color="#d62728", dash="dash"),
    )

    fig.update_layout(
        title="SVbenchmark Manhattan — DTP vs PTP (legend = Chrom×Source + SVTYPE list)",
        xaxis=dict(tickmode='array', tickvals=tick_positions, ticktext=tick_labels),
        yaxis_title="Scaled QUAL (QUAL / 200)",
        height=600,
        margin=dict(t=50, l=60, r=30, b=60),
        legend=dict(groupclick="togglegroup"),
    )
    children = [dcc.Graph(figure=fig)]
    if qual_missing_dtp:
        children.insert(
            0,
            html.Div(
                "ℹ️ Truth (DTP) records lack numeric QUAL values (QUAL=.) and are omitted from QUAL-based Manhattan scatter.",
                style={"color": "#856404", "fontSize": "12px", "marginBottom": "6px"},
            ),
        )
    return html.Div(children)


def parse_svbenchmark_distances(distances_path):
    """Parse SVbenchmark .distances file (13-column v0.36 or 18-column extended format)."""
    if not distances_path or not os.path.exists(distances_path):
        return pd.DataFrame()

    header_cols = None
    rows = []
    with _open_any(distances_path) as f:
        for line in f:
            clean_ln = line.rstrip("\r\n")
            if not clean_ln.strip():
                continue
            parts = clean_ln.split("\t")
            if parts[0] == "DIST" and len(parts) >= 2 and parts[1] == "ID1":
                header_cols = parts[1:]
                continue
            if parts[0] == "DIST":
                rows.append(parts[1:])

    if not rows:
        return pd.DataFrame()

    if not header_cols:
        header_cols = [
            "ID1", "ID2", "AVGALTLENGTH", "ALTLENGTHDIFF", "AVGSIZE",
            "SIZEDIFF", "EDITDIST", "MAXSHIFT", "POSDIFF", "RELSHIFT",
            "RELSIZEDIFF", "RELDIST",
        ]
    ncols = min(len(header_cols), len(rows[0]))
    df = pd.DataFrame([r[:ncols] for r in rows], columns=header_cols[:ncols])
    for col in df.columns:
        if col not in ("ID1", "ID2"):
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def _build_distances_section(distances_path, run_params=None):
    dist_df = parse_svbenchmark_distances(distances_path)
    if dist_df.empty:
        return html.Div("ℹ️ No candidate variant pairs within --maxdist were aligned in .distances.")

    normshift_lim = float((run_params or {}).get("normshift", 1.0))
    normsizediff_lim = float((run_params or {}).get("normsizediff", 1.0))
    normdist_lim = float((run_params or {}).get("normdist", 1.0))

    has_nan_metrics = dist_df[[c for c in ("EDITDIST", "MAXSHIFT", "RELSHIFT", "RELSIZEDIFF", "RELDIST") if c in dist_df.columns]].isna().any().any()

    if all(c in dist_df.columns for c in ("RELSHIFT", "RELSIZEDIFF", "RELDIST")):
        accepted_mask = (
            (dist_df["RELSHIFT"] <= normshift_lim)
            & (dist_df["RELSIZEDIFF"] <= normsizediff_lim)
            & (dist_df["RELDIST"] <= normdist_lim)
        )
        alignment_available = dist_df[["RELSHIFT", "RELSIZEDIFF", "RELDIST"]].notna().all(axis=1)
        dist_df["Alignment Cutoffs"] = np.select(
            [~alignment_available, accepted_mask],
            ["Alignment unavailable", "Meets alignment cutoffs"],
            default="Does not meet alignment cutoffs",
        )
    else:
        dist_df["Alignment Cutoffs"] = "Candidate Pair"

    preview_cols = [
        c for c in ("ID1", "ID2", "Alignment Cutoffs", "POSDIFF", "SIZEDIFF", "EDITDIST", "MAXSHIFT", "RELSHIFT", "RELSIZEDIFF", "RELDIST")
        if c in dist_df.columns
    ]
    preview_limit = 200
    preview_df = dist_df[preview_cols].head(preview_limit).copy()
    for c in ("RELSHIFT", "RELSIZEDIFF", "RELDIST"):
        if c in preview_df.columns:
            preview_df[c] = preview_df[c].map(lambda v: round(float(v), 4) if pd.notna(v) else "")

    norm_cols = [c for c in ("RELSHIFT", "RELSIZEDIFF", "RELDIST") if c in dist_df.columns]
    melted = dist_df[norm_cols + ["Alignment Cutoffs"]].melt(
        id_vars="Alignment Cutoffs", var_name="Distance Metric", value_name="Normalized Value"
    ).dropna(subset=["Normalized Value"])

    if melted.empty:
        dist_plot_block = html.Div("⚠️ No finite normalized distance metrics available for box plot.")
    else:
        fig_dist = px.box(
            melted,
            x="Distance Metric",
            y="Normalized Value",
            color="Alignment Cutoffs",
            color_discrete_sequence=px.colors.qualitative.Set2,
            title="SVbenchmark Normalized Haplotype Alignment Distances (.distances)",
        )
        fig_dist.update_layout(height=440, margin=dict(l=20, r=20, t=60, b=30))
        dist_plot_block = dcc.Graph(figure=fig_dist)

    warnings = []
    if has_nan_metrics:
        warnings.append(
            html.Div(
                "⚠️ Some .distances rows contained non-numeric/NA alignment fields (edlib-aligner fallback).",
                style={"color": "#856404", "fontSize": "12px", "marginBottom": "6px"},
            )
        )

    return html.Div([
        html.H4("Pairwise Haplotype Alignment Metrics (.distances)", style={'marginTop': '15px'}),
        *warnings,
        html.Div(
            f"Candidate test-truth pairs evaluated within --maxdist: {len(dist_df):,} "
            f"(previewing first {min(len(dist_df), preview_limit):,} rows; full TSV included in ZIP archive). Pair labels describe alignment only.",
            style={'fontSize': '13px', 'color': '#555', 'marginBottom': '8px'},
        ),
        dash_table.DataTable(
            data=preview_df.to_dict("records"),
            columns=[{"name": c, "id": c} for c in preview_df.columns],
            style_table={'overflowX': 'auto'},
            style_cell={'textAlign': 'center', 'fontFamily': '"Times New Roman", Times, serif'},
            style_header={'backgroundColor': 'lightgrey', 'fontWeight': 'bold'},
            page_size=15,
        ),
        html.Br(),
        dist_plot_block,
    ])


def _advanced_svbenchmark_section(pairs, output_dir, contig_lengths=None):
    dfs = []
    for p, lab in pairs:
        d = _load_and_tag_svbenchmark(p, lab)
        if d is not None and not d.empty:
            dfs.append(d)
    if not dfs:
        return html.Div("⚠️ TP (DTP vs PTP): no data for advanced graphs.")

    data = pd.concat(dfs, ignore_index=True)

    # Sankey: DTP -> SVTYPE -> PTP
    sankey_df = data.dropna(subset=["CHROM", "SVTYPE", "__SOURCE__"]).copy()
    sankey_df["CHROM"] = sankey_df["CHROM"].astype(str).apply(lambda c: c if c.startswith("chr") else f"chr{c}")
    sankey_df["CHROM_SRC"] = sankey_df.apply(
        lambda r: f"{r['CHROM']} (DTP)" if r["__SOURCE__"] == "DTP" else f"{r['CHROM']} (PTP)", axis=1
    )

    dtp_grp = sankey_df[sankey_df["__SOURCE__"] == "DTP"].groupby(["CHROM_SRC", "SVTYPE"]).size().reset_index(name="Count")
    ptp_grp = sankey_df[sankey_df["__SOURCE__"] == "PTP"].groupby(["SVTYPE", "CHROM_SRC"]).size().reset_index(name="Count")

    dtp_chroms = sorted(dtp_grp["CHROM_SRC"].unique())
    svtypes = sorted(set(dtp_grp["SVTYPE"]).union(set(ptp_grp["SVTYPE"])))
    ptp_chroms = sorted(ptp_grp["CHROM_SRC"].unique())
    all_labels = dtp_chroms + svtypes + ptp_chroms
    label_map = {lab: idx for idx, lab in enumerate(all_labels)}

    if all_labels and (not dtp_grp.empty or not ptp_grp.empty):
        sv_cmap = {sv: px.colors.qualitative.Set2[i % 8] for i, sv in enumerate(svtypes)}
        sankey_fig = go.Figure(go.Sankey(
            arrangement="snap",
            node=dict(
                pad=15,
                thickness=20,
                line=dict(color="black", width=0.5),
                label=all_labels,
                color=["#DC143C"] * len(all_labels),
            ),
            link=dict(
                source=pd.concat([dtp_grp["CHROM_SRC"].map(label_map), ptp_grp["SVTYPE"].map(label_map)]),
                target=pd.concat([dtp_grp["SVTYPE"].map(label_map), ptp_grp["CHROM_SRC"].map(label_map)]),
                value=pd.concat([dtp_grp["Count"], ptp_grp["Count"]]),
                color=pd.concat([dtp_grp["SVTYPE"].map(sv_cmap), ptp_grp["SVTYPE"].map(sv_cmap)]),
            ),
        ))
        sankey_fig.update_layout(
            title="TP (DTP vs PTP) — DTP → SVTYPE → PTP Sankey",
            font_size=12,
            height=600,
            margin=dict(l=20, r=20, t=60, b=30),
        )
        sankey_block = dcc.Graph(figure=sankey_fig)
    else:
        sankey_block = html.Div("⚠️ Sankey skipped: insufficient matched DTP/PTP links.")

    # Clustergram (guarded for >= 2 rows and >= 2 columns)
    clust_df = data[data["__SOURCE__"].isin(["DTP", "PTP"])].copy()
    clust_df["CHROM"] = clust_df["CHROM"].astype(str).apply(lambda x: x if x.startswith("chr") else f"chr{x}")
    pivot = clust_df.pivot_table(index="CHROM", columns=["__SOURCE__", "SVTYPE"], aggfunc="size", fill_value=0)
    pivot = pivot.reindex(sort_chromosomes(pivot.index))

    if pivot.shape[0] >= 2 and pivot.shape[1] >= 2:
        nice_cols = [f"{src}:{sv}" for src, sv in pivot.columns] if isinstance(pivot.columns, pd.MultiIndex) else pivot.columns.astype(str).tolist()
        clustergram_fig = Clustergram(
            data=pivot.values,
            row_labels=pivot.index.tolist(),
            column_labels=nice_cols,
            color_map="RdBu",
            height=800,
            width=1000,
            display_ratio=[0.85, 0.15],
        )
        layout_dict = clustergram_fig.layout.to_plotly_json()
        axis_updates = {
            k: dict(showticklabels=True)
            for k in layout_dict.keys()
            if str(k).startswith("xaxis") or str(k).startswith("yaxis")
        }
        clustergram_fig.update_layout(**axis_updates, margin=dict(l=110, r=60, t=50, b=110))
        clustergram_block = dcc.Graph(figure=clustergram_fig)
    else:
        clustergram_block = html.Div(
            "⚠️ Clustergram skipped: requires at least 2 chromosomes and 2 (Source:SVTYPE) columns."
        )

    circos_data = build_svbenchmark_circos_data(pairs, contig_lengths)
    with open(os.path.join(output_dir, "circos_dtp_vs_ptp.json"), "w", encoding="utf-8") as f:
        json.dump(circos_data, f)
    circos_div, _ = build_svbenchmark_circos_panel(circos_data, "comparison")
    manhattan_div = plot_manhattan_svbenchmark(pairs, selected_svtypes=None, threshold=6)

    return html.Div([
        html.H4("TP (DTP vs PTP) — Advanced Graphs", style={'marginTop': '15px'}),
        sankey_block,
        clustergram_block,
        circos_div,
        html.H4("Manhattan Visualization"),
        get_manhattan_controls("svb-manhattan-slider", "svb-manhattan-selector", prefix="svb-"),
        html.Div(manhattan_div, id="svb-manhattan-output"),
    ])


def build_svbenchmark_comparison_outputs(svb_paths, create_exports=True):
    """
    Build metrics_preview and visuals_block for both live SVbenchmark runs
    and precomputed SVbenchmark example workflows.
    """
    report_path = svb_paths.get("report")
    with open(report_path, "r", encoding="utf-8", errors="replace") as rf:
        df_summary = parse_svbenchmark_report_text(rf.read())
    metrics_preview = generate_svbenchmark_visuals(df_summary)

    dtp_path = svb_paths.get("dtp")
    ptp_path = svb_paths.get("ptp")
    fp_path = svb_paths.get("fp")
    fn_path = svb_paths.get("fn")
    distances_path = svb_paths.get("distances")
    output_dir = os.path.dirname(os.path.abspath(report_path))

    tp_pairs = [(dtp_path, "DTP"), (ptp_path, "PTP")]
    tp_basic = _grouped_basic_section("TP (DTP vs PTP)", tp_pairs)
    tp_advanced = _advanced_svbenchmark_section(tp_pairs, output_dir, svb_paths.get("contig_lengths"))
    err_block = _grouped_basic_section("FP vs FN", [(fp_path, "FP"), (fn_path, "FN")])
    dist_block = _build_distances_section(distances_path, run_params=svb_paths.get("params"))

    derivation_banner = dbc.Alert(
        "DTP (truth-side TP) and PTP (test-side TP) VCF tracks are derived by subtracting native "
        "SVbenchmark falsepositives.vcf and falsenegatives.vcf from the evaluated input variants.",
        color="info",
        style={"fontSize": "13px", "marginBottom": "12px"},
    )

    visuals_block = html.Div([
        derivation_banner,
        tp_basic,
        html.Hr(),
        tp_advanced,
        html.Hr(),
        err_block,
        html.Hr(),
        dist_block,
    ])

    if create_exports:
        try:
            run_dir = svb_paths.get("run_dir") or str(Path(report_path).resolve().parents[1])
            export_components = html.Div([metrics_preview, visuals_block])
            zip_path, saved_files = create_run_export_package(
                run_dir=run_dir,
                components=export_components,
                zip_prefix="svbenchmark_exports",
            )
            download_card = make_zip_download_card(
                tool_name="svbenchmark",
                run_dir=run_dir,
                zip_path=zip_path,
                saved_files=saved_files,
            )
            visuals_block = html.Div([visuals_block, download_card])
        except Exception as e:
            visuals_block = html.Div([
                visuals_block,
                html.Div(
                    f"⚠️ Export package could not be created: {e}",
                    style={"color": "orange", "marginTop": "10px"},
                ),
            ])

    return metrics_preview, visuals_block

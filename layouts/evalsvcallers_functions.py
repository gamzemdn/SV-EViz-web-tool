import os
import re
import shutil
import subprocess
import base64
import datetime
import uuid
from dash import html
import time

from layouts.workspace_storage import DATA_ROOT, owned_file, session_path, univar_path

APP_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
UPLOAD_DIRECTORY = str(DATA_ROOT)
EVAL_OUTPUT_DIR = os.path.join(UPLOAD_DIRECTORY, "evalsvcallers_output")
os.makedirs(session_path(EVAL_OUTPUT_DIR), exist_ok=True)

EVAL_UPLOAD_CACHE_DIR = os.path.join(EVAL_OUTPUT_DIR, "upload_cache")
EVAL_RAW_UPLOAD_DIR = os.path.join(EVAL_UPLOAD_CACHE_DIR, "raw")
os.makedirs(session_path(EVAL_UPLOAD_CACHE_DIR), exist_ok=True)

EVALSVCALLERS_DIR = os.path.join(APP_ROOT, "EvalSVcallers-master")

SUPPORTED_EVAL_CALLERS = frozenset({
    "BASIL-ANISE", "BICseq2", "BreakDancer", "BreakSeek", "BreakSeq2", "Breakway",
    "CNVnator", "Control-FREEC", "CREST", "DELLY", "DIGTYPER", "DINUMT", "ERDS",
    "FermiKit", "forestSV", "GASVpro", "GenomeStrip", "GRIDSS", "HGT-ID", "Hydra-sv", "iCopyDAV",
    "inGAP-sv", "ITIS", "laSV", "Lumpy", "Manta", "MATCHCLIP", "Meerkat", "MELT", "metaSV", "MindTheGap",
    "Mobster", "OncoSNP-Seq", "Pindel", "PBHoney-NGM", "PBHoney", "PennCNV-Seq", "PRISM", "RAPTR", "readDepth", "RetroSeq",
    "Sniffles", "Socrates", "SoftSearch", "SoftSV", "SoloDel", "SvABA",
    "SVDetect", "SVfinder", "SVseq2", "SVIM", "Tangram", "Tea", "TEMP", "TIDDIT", "Ulysses", "Vaquita", "VariationHunter",
    "VirusFinder2", "Wham",
})

def _decode_upload_content(content):
    if not isinstance(content, str):
        raise ValueError("Expected a base64 file upload.")
    header, content_string = content.split(",", 1)
    if not header.endswith(";base64"):
        raise ValueError("Expected a base64 file upload.")
    return base64.b64decode(content_string, validate=True)


def _safe_name(name):
    base = os.path.basename(str(name or ""))
    if base in ("", ".", ".."):
        raise ValueError("Invalid uploaded file name.")
    # Strip shell/path metacharacters because Perl conversion scripts pass paths in backticks
    return re.sub(r"[^A-Za-z0-9._-]", "_", base)


def _detect_extension(path):
    lower = str(path).lower()

    if lower.endswith(".vcf.gz"):
        return ".vcf.gz"
    if lower.endswith(".vcf"):
        return ".vcf"
    if lower.endswith(".bed.gz"):
        return ".bed.gz"
    if lower.endswith(".bed"):
        return ".bed"
    if lower.endswith(".txt"):
        return ".txt"

    return os.path.splitext(path)[1]
def save_file(name, content, *, raw=False):
    """
    Save uploaded EvalSVcallers files into a temporary upload cache using a unique filename.
    The files are copied into the specific run folder when evaluation starts.
    """
    cache_dir = session_path(EVAL_RAW_UPLOAD_DIR if raw else EVAL_UPLOAD_CACHE_DIR)
    os.makedirs(cache_dir, exist_ok=True)

    if not name or not content:
        raise ValueError("Uploaded file name or content is missing.")

    data = _decode_upload_content(content)
    safe_name = _safe_name(name)

    path = os.path.abspath(os.path.join(cache_dir, f"{uuid.uuid4().hex}_{safe_name}"))

    with open(path, "wb") as fp:
        fp.write(data)

    return path


def save_eval_custom_reference(content, original_filename=None):
    """
    Save uploaded custom reference file into EvalSVcallers upload cache under a
    unique per-upload path and return (status_message, saved_path).
    """
    try:
        os.makedirs(session_path(EVAL_UPLOAD_CACHE_DIR), exist_ok=True)

        if not content:
            return "❌ No content to save.", None

        decoded = _decode_upload_content(content)
        shown_name = _safe_name(original_filename) if original_filename else "reference.vcf"
        ref_path = os.path.abspath(
            os.path.join(session_path(EVAL_UPLOAD_CACHE_DIR), f"{uuid.uuid4().hex[:8]}_{shown_name}")
        )

        with open(ref_path, "wb") as f:
            f.write(decoded)

        msg = (
            f"✅ Reference file uploaded successfully: {shown_name}. "
            f"It will be copied into the run-specific inputs folder during evaluation."
        )
        return msg, ref_path

    except Exception as e:
        return f"❌ Failed to save reference file: {str(e)}", None


def save_custom_reference_file(content, original_filename=None):
    """
    Backwards-compatible wrapper storing custom reference in upload cache.
    """
    msg, _ = save_eval_custom_reference(content, original_filename=original_filename)
    return msg


def parse_uploaded_files(contents_list, names_list, dates_list):
    items = []
    saved_paths = []

    for c, n, d in zip(contents_list, names_list, dates_list):
        saved_path = save_file(n, c)
        saved_paths.append(saved_path)

        items.append(
            html.P([
                f"✅ Uploaded {os.path.basename(str(n))}",
                html.Br(),
                html.Small(f"Staged file: {os.path.basename(saved_path)}", style={"color": "gray"})
            ])
        )

    return html.Ul(items), saved_paths
def _resolve_eval_input_file(path_or_name):
    """
    Resolve uploaded/cache/root paths safely.
    """
    if not path_or_name:
        return None

    # absolute path
    if os.path.isabs(path_or_name) and os.path.exists(path_or_name):
        return os.path.abspath(path_or_name)

    # cache path
    cache_path = os.path.abspath(os.path.join(session_path(EVAL_UPLOAD_CACHE_DIR), os.path.basename(path_or_name)))
    if os.path.exists(cache_path):
        return cache_path

    # old root path fallback
    root_path = os.path.abspath(os.path.join(session_path(EVAL_OUTPUT_DIR), os.path.basename(path_or_name)))
    if os.path.exists(root_path):
        return root_path

    return None


def _copy_input_to_eval_run(src_path, inputs_dir, target_prefix):
    src_path = os.path.abspath(src_path)

    if not os.path.exists(src_path):
        raise FileNotFoundError(f"Input file not found: {src_path}")

    ext = _detect_extension(src_path)
    dst_path = os.path.abspath(os.path.join(inputs_dir, f"{target_prefix}{ext}"))

    if os.path.abspath(src_path) != os.path.abspath(dst_path):
        import shutil
        shutil.copy2(src_path, dst_path)

    return dst_path


def _write_eval_input_manifest(
    manifest_path,
    converted_original,
    converted_run,
    reference_choice,
    reference_original=None,
    reference_run=None,
    parent1_path=None,
    parent2_path=None,
    region_bed_path=None
):
    with open(manifest_path, "w") as f:
        f.write("EvalSVcallers Run Input Manifest\n")
        f.write("================================\n\n")

        f.write("[CONVERTED CALLER VCF]\n")
        f.write(f"Original path: {converted_original}\n")
        f.write(f"Run copy:      {converted_run}\n\n")

        f.write("[REFERENCE]\n")
        f.write(f"Reference choice: {reference_choice}\n")

        if reference_original and reference_run:
            f.write(f"Original path:    {reference_original}\n")
            f.write(f"Run copy:         {reference_run}\n")
        else:
            f.write("No external reference VCF was copied. Embedded reference mode was used.\n")

        f.write("\n[ADVANCED INPUTS]\n")
        f.write(f"Parent 1:   {parent1_path if parent1_path else 'Not used'}\n")
        f.write(f"Parent 2:   {parent2_path if parent2_path else 'Not used'}\n")
        f.write(f"Region BED: {region_bed_path if region_bed_path else 'Not used'}\n")


def run_conversion(caller_tool, uploaded_filename):
    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")

    if not caller_tool or not uploaded_filename:
        return "❌ Caller tool or filename missing.", "", ""

    caller_tool = str(caller_tool).strip()
    if caller_tool not in SUPPORTED_EVAL_CALLERS or not re.fullmatch(r"[A-Za-z0-9_-]+", caller_tool):
        return f"❌ Invalid or unsupported caller tool: {caller_tool}", "", ""

    if caller_tool == "Mobster":
        return "❌ Caller 'Mobster' requires a --class option (MEI|NUMT|VEI) not yet supported in SV-EViz.", "", ""

    conversion_script = os.path.join(
        EVALSVCALLERS_DIR,
        "scripts",
        "convert_SV_callers_vcf.pl"
    )

    input_file = _resolve_eval_input_file(uploaded_filename)
    if not input_file:
        return f"❌ Uploaded input file not found: {uploaded_filename}", "", ""

    run_dir = os.path.abspath(os.path.join(session_path(EVAL_OUTPUT_DIR), f"run_{timestamp}_{uuid.uuid4().hex[:6]}"))
    inputs_dir = os.path.join(run_dir, "inputs")
    os.makedirs(inputs_dir, exist_ok=False)

    log_file = os.path.join(run_dir, "conversion_log.txt")

    raw_input_run = _copy_input_to_eval_run(
        input_file,
        inputs_dir,
        "raw_caller_input"
    )
    if not re.fullmatch(r"[A-Za-z0-9_./:-]+", raw_input_run):
        return "❌ Unsafe characters detected in staged input path.", "", ""

    converted_filename = f"converted_{caller_tool}_{timestamp}.vcf"
    converted_file = os.path.abspath(os.path.join(inputs_dir, converted_filename))

    perl_bin = shutil.which("perl") or "perl"
    cmd = [perl_bin, conversion_script, "-t", caller_tool, raw_input_run]

    try:
        with open(log_file, "a") as log:
            log.write(f"Command: {' '.join(cmd)} > {converted_file}\n")
            with open(converted_file, "wb") as out_fh:
                subprocess.run(cmd, stdout=out_fh, stderr=log, check=True, timeout=600)
        
        if os.path.exists(converted_file) and os.path.getsize(converted_file) > 0:
            return (
                html.Div([
                    html.Div("✅ Conversion completed."),
                    html.Div(f"Run ID: {os.path.basename(run_dir)}"),
                    html.Div(f"Converted file: {os.path.basename(converted_file)}"),
                    html.Div("Please set the parameters and click Run EvalSVcallers button.")
                ]),
                converted_file,
                timestamp
            )

        return "❌ Conversion failed. Output file is empty.", "", ""

    except Exception as e:
        return f"❌ Error during conversion: {str(e)}", "", ""


def run_evaluation(
    selected_converted_file, reference_choice, caller_tool, timestamp,
    st_basic, l_basic, xl_basic, rl_basic, rxl_basic, mo_basic, of_basic,
    parent1_content, parent1, parent2_content, parent2, rb_content, rb,
    c, mr, rs, mins, eg, eb, i, y, sm, custom_ref_path=None
):
    evalsvcallers_script = os.path.join(
        EVALSVCALLERS_DIR,
        "scripts",
        "evaluate_SV_callers.pl"
    )
    if not selected_converted_file:
        return html.Div("❌ No converted file selected."), None, None

    if isinstance(selected_converted_file, list):
        selected_converted_file = selected_converted_file[0]

    converted_file_original = _resolve_eval_input_file(selected_converted_file)

    if not converted_file_original:
        return html.Div(f"❌ Converted file not found: {selected_converted_file}"), None, None

    timestamp = datetime.datetime.now().strftime("%Y%m%d_%H%M%S")
    run_dir = os.path.join(session_path(EVAL_OUTPUT_DIR), f"run_{timestamp}_{uuid.uuid4().hex[:6]}")
    inputs_dir = os.path.join(run_dir, "inputs")
    output_dir = os.path.join(run_dir, "evalsvcallers_output")

    os.makedirs(inputs_dir, exist_ok=True)
    os.makedirs(output_dir, exist_ok=True)

    log_file = os.path.join(run_dir, "evaluation_log.txt")

    converted_file = _copy_input_to_eval_run(converted_file_original, inputs_dir, "converted_input")
    conversion_inputs = os.path.dirname(converted_file_original)
    if os.path.basename(conversion_inputs) == "inputs":
        conversion_log = owned_file(
            os.path.join(os.path.dirname(conversion_inputs), "conversion_log.txt"), EVAL_OUTPUT_DIR
        )
        if conversion_log:
            shutil.copy2(conversion_log, run_dir)
            for name in os.listdir(conversion_inputs):
                if name == "raw_caller_input" or name.startswith("raw_caller_input."):
                    original = owned_file(os.path.join(conversion_inputs, name), EVAL_OUTPUT_DIR)
                    if original:
                        shutil.copy2(original, inputs_dir)

    if not caller_tool:
        try:
            caller_tool = os.path.basename(converted_file_original).split("_")[1]
        except Exception:
            caller_tool = "caller"

    base_name = os.path.splitext(os.path.basename(converted_file))[0]

    of_val = int(of_basic) if of_basic is not None else 3
    if of_val not in (0, 1, 2, 3):
        return html.Div("❌ Invalid -of value (must be 0, 1, 2, or 3)."), None, None

    of_suffix_map = {1: ".TP.vcf", 2: ".FP.vcf", 3: ".TF.vcf"}
    output_vcf_tp_fp = (
        os.path.abspath(os.path.join(output_dir, f"{base_name}{of_suffix_map[of_val]}"))
        if of_val in of_suffix_map else None
    )
    output_txt_eval = os.path.abspath(os.path.join(output_dir, f"{base_name}.eval.txt"))

    perl_bin = shutil.which("perl") or "perl"
    command = [perl_bin, evalsvcallers_script]

    reference_original = None
    reference_run = None

    # Reference handling
    if reference_choice in ["N", "A"]:
        command.extend(["-r", reference_choice, converted_file])

    elif reference_choice == "univar":
        reference_original = os.path.abspath(univar_path())

        if not os.path.exists(reference_original):
            return html.Div("❌ Univar SV catalog not found."), None, None

        reference_run = _copy_input_to_eval_run(
            reference_original,
            inputs_dir,
            "reference_univar"
        )

        command.extend(["-r2", reference_run, converted_file])

    else:
        if custom_ref_path and os.path.exists(os.path.abspath(custom_ref_path)):
            reference_original = os.path.abspath(custom_ref_path)
        else:
            reference_original = os.path.abspath(os.path.join(session_path(EVAL_UPLOAD_CACHE_DIR), "reference.vcf"))

        if not os.path.exists(reference_original):
            return html.Div("❌ Reference file not uploaded."), None, None

        reference_run = _copy_input_to_eval_run(
            reference_original,
            inputs_dir,
            "reference_input"
        )

        command.extend(["-r2", reference_run, converted_file])

    # Basic params (validated)
    if st_basic:
        st_str = str(st_basic).strip()
        if not re.fullmatch(r"[A-Za-z,]+", st_str):
            return html.Div("❌ Invalid -st SV type filter (letters/commas only)."), None, None
        command.extend(["-st", st_str])
    if l_basic is not None:
        command.extend(["-l", str(max(0, int(l_basic)))])
    if xl_basic is not None:
        command.extend(["-xl", str(max(0, int(xl_basic)))])
    if rl_basic is not None:
        command.extend(["-rl", str(max(0, int(rl_basic)))])
    if rxl_basic is not None:
        command.extend(["-rxl", str(max(0, int(rxl_basic)))])
    if mo_basic is not None:
        mo_val = float(mo_basic)
        if not (0.0 <= mo_val <= 1.0):
            return html.Div("❌ Minimum overlap (-mo) must be between 0 and 1."), None, None
        command.extend(["-mo", str(mo_val)])

    # Advanced uploads are saved directly into run inputs folder
    def decode_and_save_to_inputs(content, filename, prefix):
        if content and filename:
            decoded = _decode_upload_content(content)
            ext = _detect_extension(filename)
            path = os.path.abspath(os.path.join(inputs_dir, f"{prefix}{ext}"))

            with open(path, "wb") as f:
                f.write(decoded)

            return path

        return None

    p1_path = decode_and_save_to_inputs(parent1_content, parent1, "parent1_input")
    p2_path = decode_and_save_to_inputs(parent2_content, parent2, "parent2_input")
    rb_path = decode_and_save_to_inputs(rb_content, rb, "region_bed_input")

    if p1_path:
        command.extend(["-p1", p1_path])
    if p2_path:
        command.extend(["-p2", p2_path])
    if rb_path:
        command.extend(["-rb", rb_path])

    # Advanced numeric/string flags (validated)
    if c:
        c_str = str(c).strip()
        if not re.fullmatch(r"[A-Za-z0-9,._-]+", c_str):
            return html.Div("❌ Invalid -c chromosome specification."), None, None
        command.extend(["-c", c_str])
    if mr is not None:
        command.extend(["-mr", str(max(0, int(mr)))])
    if rs is not None:
        rs_val = int(rs)
        if rs_val not in (1, 2):
            return html.Div("❌ Read Set (-rs) must be 1 or 2."), None, None
        command.extend(["-rs", str(rs_val)])
    if mins is not None:
        command.extend(["-mins", str(max(0, int(mins)))])
    if eg:
        command.append("-eg")
    if eb:
        command.append("-eb")
    if i:
        command.append("-i")
    if y:
        command.append("-y")
    if sm:
        command.append("-sm")

    # Output file type
    command.extend(["-of", str(of_val)])

    manifest_path = os.path.join(inputs_dir, "input_manifest.txt")
    _write_eval_input_manifest(
        manifest_path=manifest_path,
        converted_original=converted_file_original,
        converted_run=converted_file,
        reference_choice=reference_choice,
        reference_original=reference_original,
        reference_run=reference_run,
        parent1_path=p1_path,
        parent2_path=p2_path,
        region_bed_path=rb_path
    )
    with open(log_file, "a") as log:
        log.write(f"Run directory: {run_dir}\n")
        log.write(f"Output directory: {output_dir}\n")
        log.write(f"Running: {' '.join(command)}\n")

        try:
            subprocess.run(
                command,
                stderr=log,
                stdout=log,
                cwd=output_dir,
                check=True,
                timeout=600,
            )

            return html.Div([
                html.Div("✅ EvalSVcallers evaluation completed."),
                html.Br(),
                html.Div(f"📁 Run ID: {os.path.basename(run_dir)}"),
                html.Div(f"📁 Output folder: {os.path.basename(output_dir)}"),
                html.Div(f"TP/FP File: {os.path.basename(output_vcf_tp_fp) if output_vcf_tp_fp else 'None (-of 0)'}"),
                html.Div(f"Metrics File: {os.path.basename(output_txt_eval)}")
            ]), output_vcf_tp_fp, output_txt_eval

        except Exception as e:
            return html.Div([f"❌ Error: {str(e)}"]), None, None
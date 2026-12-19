import os
import base64
import datetime
import json
import io
from collections import defaultdict
import pandas as pd

# ─────────────────────────────────────────────────────────────────────────────
# FIX: Disable Plotly 6.x binary array encoding (incompatible with Dash 2.12's
# bundled plotly.js). Without this patch, px.bar / px.histogram / px.violin /
# go.Scatter / go.Sankey emit y-values as base64-encoded binary blobs
# ({"dtype":"i1","bdata":"GA=="}) that the older client-side plotly.js cannot
# decode, causing bars/histograms to render with height = 0 (empty).
# This monkey-patch forces all numpy arrays to be serialized as plain Python
# lists, which the client renders correctly. Must run BEFORE plotly is imported.
# ─────────────────────────────────────────────────────────────────────────────
import _plotly_utils.utils as _plotly_utils_mod
import numpy as _np_for_patch

def _no_binary_encoding(v):
    if isinstance(v, _np_for_patch.ndarray):
        return v.tolist()
    return v

_plotly_utils_mod.to_typed_array_spec = _no_binary_encoding
# ─────────────────────────────────────────────────────────────────────────────

import plotly.express as px
import plotly.graph_objects as go
import dash_bio as dashbio
from dash import dcc, html, dash_table
import flask
import re
import gzip
import numpy as np
from dash_bio import Clustergram
# Directories anchored to repository root
from layouts.workspace_storage import DATA_ROOT, session_path

APP_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
UPLOAD_DIRECTORY = str(DATA_ROOT)
VISUALIZATION_OUTPUT_DIR = os.path.join(UPLOAD_DIRECTORY, "visualization_output")
os.makedirs(session_path(VISUALIZATION_OUTPUT_DIR), exist_ok=True)
svtypes = ['DEL', 'DUP', 'INS', 'INV', 'BND', 'CNV']  # or whatever types you have
base_colors = px.colors.qualitative.Vivid.copy()  # or px.colors.qualitative.Bold
# Optionally remove yellowish tone (like '#FECB52')
exclude_colors = ['rgb(218, 165, 27)']  # Plotly yellow
color_palette = [c for c in base_colors if c not in exclude_colors]
svtype_color_map = {
    sv: color_palette[i % len(color_palette)] for i, sv in enumerate(svtypes)
}

# --- Genome length dictionaries ---
hg19_lengths = {
    "chr1": 249250621, "chr2": 243199373, "chr3": 198022430,
    "chr4": 191154276, "chr5": 180915260, "chr6": 171115067,
    "chr7": 159138663, "chr8": 146364022, "chr9": 141213431,
    "chr10": 135534747, "chr11": 135006516, "chr12": 133851895,
    "chr13": 115169878, "chr14": 107349540, "chr15": 102531392,
    "chr16": 90354753,  "chr17": 81195210,  "chr18": 78077248,
    "chr19": 59128983,  "chr20": 63025520,  "chr21": 48129895,
    "chr22": 51304566,  "chrX": 155270560,  "chrY": 59373566
}


hg38_lengths = {
    "chr1": 248956422, "chr2": 242193529, "chr3": 198295559,
    "chr4": 190214555, "chr5": 181538259, "chr6": 170805979,
    "chr7": 159345973, "chr8": 145138636, "chr9": 138394717,
    "chr10": 133797422, "chr11": 135086622, "chr12": 133275309,
    "chr13": 114364328, "chr14": 107043718, "chr15": 101991189,
    "chr16": 90338345,  "chr17": 83257441,  "chr18": 80373285,
    "chr19": 58617616,  "chr20": 64444167,  "chr21": 46709983,
    "chr22": 50818468,  "chrX": 156040895,  "chrY": 57227415
}

# --- Chromosome colors and order ---
chrom_colors = [
    "#f28e2b", "#4e79a7", "#e15759", "#76b7b2", "#59a14f", "#edc948",
    "#b07aa1", "#ff9da7", "#9c755f", "#bab0ab", "#8cd17d", "#b6992d",
    "#499894", "#d37295", "#fabfd2", "#d4a6c8", "#9f9f9f", "#bcbd22",
    "#17becf", "#aec7e8", "#ffbb78", "#98df8a", "#c5b0d5", "#c49c94"
]
# Colors
chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
chrom_color_map = dict(zip(chrom_order, chrom_colors))

svtype_colors = {
    "DEL": "#e74c3c", "INS": "#3498db", "DUP": "#2ecc71",
    "INV": "#f1c40f", "BND": "#9b59b6"
}

def open_text_maybe_gzip(file_path):
    """
    Opens both plain .vcf/.txt files and compressed .vcf.gz files as text.
    """
    if str(file_path).endswith(".gz"):
        return gzip.open(file_path, "rt", errors="ignore")
    return open(file_path, "r", errors="ignore")


def read_table_maybe_gzip(file_path, **kwargs):
    """
    Reads plain or gzipped tabular files with pandas.
    """
    return pd.read_csv(
        file_path,
        compression="gzip" if str(file_path).endswith(".gz") else "infer",
        **kwargs
    )
# ---- File Saving ----
def save_file(name, content):
    import uuid
    os.makedirs(session_path(VISUALIZATION_OUTPUT_DIR), exist_ok=True)
    safe_name = os.path.basename(str(name or ""))
    if safe_name in ("", ".", ".."):
        raise ValueError("Invalid uploaded file name.")
    data = content.encode("utf8").split(b";base64,")[1]
    file_path = os.path.abspath(os.path.join(session_path(VISUALIZATION_OUTPUT_DIR), f"{uuid.uuid4().hex[:8]}_{safe_name}"))
    with open(file_path, "wb") as fp:
        fp.write(base64.b64decode(data))
    return file_path
def get_variant_extraction_status():
    return html.Li(
        "Variant types extracted and dropdown updated successfully.",
        style={'fontFamily': '"Times New Roman", Times, serif', 'marginRight': '20px'}
    )    
# ---- Data Parsing ----
def parse_uploaded_vcf(contents, filename, date):
    file_path = save_file(filename, contents)
    return html.Li(
    f"{filename} (Uploaded at {datetime.datetime.fromtimestamp(date)})",
    style={'fontFamily': '"Times New Roman", Times, serif', 'marginRight': '20px'}
), file_path

def _normalize_svbenchmark_df(file_path):
    """Load plain/gzipped, headered/headerless SVbenchmark VCF and backfill SVTYPE/SVLEN."""
    rows = []
    with open_text_maybe_gzip(file_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 8:
                continue
            chrom = parts[0].strip()
            if chrom.startswith("chr"):
                chrom = chrom[3:]
            pos_str = parts[1].strip()
            ref = parts[3].strip()
            alt = parts[4].strip()
            qual = parts[5].strip()
            flt = parts[6].strip()
            info_str = parts[7].strip()

            m_type = re.search(r"(?:^|;)SVTYPE=([^;]+)", info_str)
            if m_type:
                svtype = m_type.group(1).strip().upper()
            elif alt.startswith("<") and alt.endswith(">"):
                svtype = alt[1:-1].split(":", 1)[0].strip().upper()
            elif "[" in alt or "]" in alt:
                svtype = "BND"
            elif re.fullmatch(r"[ATGCNatgcn]+", ref) and re.fullmatch(r"[ATGCNatgcn]+", alt):
                svtype = "DEL" if len(ref) > len(alt) else ("INS" if len(alt) > len(ref) else "SNV")
            else:
                svtype = "UNK"

            svlen = None
            m_len = re.search(r"(?:^|;)SVLEN=([-?\d,]+)", info_str)
            if m_len and m_len.group(1).split(",")[0].lstrip("-").isdigit():
                svlen = int(m_len.group(1).split(",")[0])
            else:
                m_end = re.search(r"(?:^|;)END=(\d+)", info_str)
                try:
                    pos_int = int(pos_str)
                except ValueError:
                    pos_int = None
                if m_end and pos_int is not None:
                    diff = abs(int(m_end.group(1)) - pos_int)
                    svlen = -diff if svtype == "DEL" else diff
                elif re.fullmatch(r"[ATGCNatgcn]+", ref) and re.fullmatch(r"[ATGCNatgcn]+", alt):
                    svlen = len(alt) - len(ref)

            if not m_type:
                info_str = f"{info_str};SVTYPE={svtype}" if info_str and info_str != "." else f"SVTYPE={svtype}"
            if not re.search(r"(?:^|;)SVLEN=(?:[^;]+)", info_str) and svlen is not None:
                info_str = f"{info_str};SVLEN={svlen}"

            rows.append({
                "CHROM": chrom,
                "POS": pos_str,
                "SVTYPE": svtype,
                "col4": ref,
                "col5": alt,
                "QUAL": qual,
                "FILTER": flt,
                "INFO": info_str,
                "SVLEN": svlen,
            })

    if not rows:
        return pd.DataFrame(columns=["CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO", "SVLEN"])
    df = pd.DataFrame(rows)
    df["POS"] = pd.to_numeric(df["POS"], errors="coerce")
    df["QUAL"] = pd.to_numeric(df["QUAL"], errors="coerce")
    df["SVLEN"] = pd.to_numeric(df["SVLEN"], errors="coerce")
    return df


# ---- Data Extraction ----
def extract_variant_types(file_path, source_type):
    if not file_path or not os.path.exists(file_path):
        return [], ""

    try:
        if source_type == 'caller':
            try:
                df = read_table_maybe_gzip(file_path, sep="\t", comment="#", header=None)
                if df.shape[1] >= 8:
                    df = df.iloc[:, :8]
                    df.columns = ["CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO"]
                else:
                    raise ValueError("Caller file must have at least 8 columns.")
            except Exception as e:
                print(f"❌ Error loading caller file: {e}")
                return [], ""

            df["SVTYPE"] = df["INFO"].str.extract(r"SVTYPE=([^;]+)")
            df = df[df["SVTYPE"] != "BND"]  # ✅ Filter out BND
            df["CHROM"] = df["CHROM"].astype(str).str.replace("^chr", "", regex=True)
            svtypes = df["SVTYPE"].dropna().unique().tolist()

        elif source_type == 'survivor':
            df = read_table_maybe_gzip(file_path, sep="\t", comment="#", header=None, usecols=range(8))
            df.columns = ["CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO"]
            df["SVTYPE"] = df["INFO"].str.extract(r"SVTYPE=([^;]+)")
            df["CHROM"] = df["CHROM"].astype(str).str.replace("^chr", "", regex=True)
            svtypes = df["SVTYPE"].dropna().unique().tolist()

        elif source_type == 'evalsvcallers':
            df = read_table_maybe_gzip(file_path, sep="\t", comment="#", header=None)
            tf_chrom = df[0].astype(str).str.strip().str.split(" ", expand=True)
            df.insert(0, "TF", tf_chrom[0])
            df.insert(1, "CHROM", tf_chrom[1])
            df = df.drop(columns=[0])
            df = df[df["TF"] == "TP"]
            df.columns = ["TF", "CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO"]
            df["CHROM"] = df["CHROM"].astype(str).str.replace("^chr", "", regex=True)
            svtypes = df["SVTYPE"].dropna().unique().tolist()
            df = df.drop(columns=["TF"])

        elif source_type == 'svbenchmark':
            df = _normalize_svbenchmark_df(file_path)
            if df.empty:
                return [], ""
            svtypes = df["SVTYPE"].dropna().unique().tolist()
        else:
            return [], ""

        svtypes = sorted(set(svtypes))
        svtypes.insert(0, "ALL")
        return [{"label": sv, "value": sv} for sv in svtypes], df.to_json(date_format='iso')

    except Exception as e:
        print(f"❌ Unexpected error: {e}")
        return [], ""

# ---- Plotting ----
def sort_chromosomes(values):
    """Sort primary chromosomes first and retain other contigs."""
    def key(chrom):
        bare = chrom.removeprefix("chr")
        if bare.isdigit():
            return (0, int(bare), chrom)
        if bare in ("X", "Y", "M", "MT"):
            return (1, ("X", "Y", "M", "MT").index(bare), chrom)
        return (2, 0, chrom)
    return sorted({str(value) for value in values if pd.notna(value)}, key=key)


def plot_vcf_data(df, *, all_chromosomes=False):
    figures = []
    if "INFO" in df.columns:
        df["SVTYPE"] = df["INFO"].astype(str).str.extract(r'(?:^|;)SVTYPE=([^;]+)')
        if df["SVTYPE"].notna().any():
            sv_counts = df["SVTYPE"].value_counts().reset_index()
            sv_counts.columns = ["Variant Type", "Count"]
            fig_svtype = px.bar(
                sv_counts, x="Variant Type", y="Count", color="Variant Type", color_discrete_map=svtype_color_map,
                title="Variant Type Distribution"
            )
            
            figures.append(dcc.Graph(
                id="variant-type-distribution-figure",
                figure=fig_svtype
            ))
            fig_spyder = go.Figure()
            fig_spyder.add_trace(go.Scatterpolar(
                r=sv_counts["Count"].tolist() + [sv_counts["Count"].tolist()[0]],
                theta=sv_counts["Variant Type"].tolist() + [sv_counts["Variant Type"].tolist()[0]],
                fill='toself', name='Variant Types'
            ))
            fig_spyder.update_layout(
                polar=dict(radialaxis=dict(visible=True)),
                title="Variant Type Radar Chart",
                showlegend=False
            )

            figures.append(dcc.Graph(
                id="variant-type-radar-chart-figure",
                figure=fig_spyder
            ))
    
    chrom_col = None
    if "CHROM" in df.columns:
        chrom_col = "CHROM"
    elif "#CHROM" in df.columns:
        chrom_col = "#CHROM"
        
    if chrom_col:
        chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
        valid_chroms = [str(i) for i in range(1, 23)] + ["X", "Y"]
    
        chrom_df = df.copy()
    
        chrom_df["Chromosome"] = (
            chrom_df[chrom_col]
            .astype(str)
            .str.strip()
            .str.replace("^chr", "", regex=True)
        )
    
        if not all_chromosomes:
            chrom_df = chrom_df[chrom_df["Chromosome"].isin(valid_chroms)].copy()
        chrom_df["Chromosome"] = "chr" + chrom_df["Chromosome"]
        if all_chromosomes:
            chrom_order = sort_chromosomes(chrom_df["Chromosome"])
    
        chrom_counts = (
            chrom_df["Chromosome"]
            .value_counts()
            .reindex(chrom_order, fill_value=0)
            .reset_index()
        )
    
        chrom_counts.columns = ["Chromosome", "Variant Count"]
    
        fig_chr = px.bar(
            chrom_counts,
            x="Chromosome",
            y="Variant Count",
            title="Chromosome-Wise Variant Distribution",
            category_orders={"Chromosome": chrom_order}
        )
    
        fig_chr.update_xaxes(
            categoryorder="array",
            categoryarray=chrom_order
        )
    
        figures.append(dcc.Graph(
            id="chromosome-wise-variant-distribution-figure",
            figure=fig_chr
        ))

    if "INFO" in df.columns:
        df["SVLEN"] = df["INFO"].str.extract(r'SVLEN=(-?\d+)')
        df["SVLEN"] = pd.to_numeric(df["SVLEN"], errors='coerce')
        if df["SVLEN"].notna().any():
            fig_svlen = px.histogram(
                df, x="SVLEN", nbins=30,
                title="Variant Length Distribution"
            )
            
            figures.append(dcc.Graph(
                id="variant-length-distribution-figure",
                figure=fig_svlen
            ))

          # ✅ Violin plot (log-transformed absolute SVLEN)
            df["SVLEN_abs"] = df["SVLEN"].abs()
            df["logSVLEN"] = np.log10(df["SVLEN_abs"] + 1)
            violin_df = df[df["SVTYPE"].notna() & df["logSVLEN"].notna()]

            if not violin_df.empty:
                fig_violin = px.violin(
                    violin_df, x="SVTYPE", y="logSVLEN", color="SVTYPE", color_discrete_map=svtype_color_map, box=True, points="all",
                    title="Log-transformed SV Length by Variant Type",
                    labels={"logSVLEN": "log10(SVLEN + 1)"}
                )
                figures.append(dcc.Graph(
                    id="log-transformed-sv-length-by-variant-type-figure",
                    figure=fig_violin
                ))
                
    return figures

# ---- Circos JSON Builder ----
def detect_genome_version(vcf_path):
    with open_text_maybe_gzip(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue

            chrom = line.split("\t")[0]
            return "hg38" if chrom.startswith("chr") else "hg19"

    return "hg38"
def vcf_to_circos_json(vcf_file_path, output_json_path, source_type, bin_size=10_000_000):
    genome = detect_genome_version(vcf_file_path)
    chromosome_lengths = hg38_lengths if genome == "hg38" else hg19_lengths
    chromosome_lengths = {chrom: max(1, length) for chrom, length in chromosome_lengths.items()}
    valid_chroms = set(chromosome_lengths.keys())

    layout_chromosomes = set()
    raw_chords = []
    chord_metadata = []
    tracks = []
    histograms = defaultdict(lambda: defaultdict(int))
    svtypes_found = set()
    
    with open_text_maybe_gzip(vcf_file_path) as f:
        for line in f:
            if line.startswith("#") or line.strip() == "":
                continue

            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue

            chrom = parts[0]
            try:
                pos = int(parts[1])
            except:
                continue

            # Defaults
            svtype = "UNK"
            end = None
            svlen = None
            qual = 0
            reads = 0
            gt = ""

            if source_type in ["caller", "survivor", "svbenchmark"]:
                info_field = parts[7]
                info = {}
                for kv in info_field.split(";"):
                    if "=" in kv:
                        k, v = kv.split("=", 1)
                        info[k] = v
                svtype = info.get("SVTYPE", "").strip().upper()
                if not svtype and source_type == "svbenchmark":
                    alt_s = parts[4].strip().upper()
                    ref_s = parts[3].strip()
                    if alt_s.startswith("<") and alt_s.endswith(">"):
                        svtype = alt_s[1:-1].split(":", 1)[0]
                    elif "[" in alt_s or "]" in alt_s:
                        svtype = "BND"
                    elif re.fullmatch(r"[ATGCNatgcn]+", ref_s) and re.fullmatch(r"[ATGCNatgcn]+", alt_s):
                        svtype = "DEL" if len(ref_s) > len(alt_s) else ("INS" if len(alt_s) > len(ref_s) else "SNV")
                if not svtype:
                    svtype = "UNK"
                if svtype == "BND":
                    continue

                try:
                    qual = int(float(parts[5])) if parts[5].replace('.', '', 1).isdigit() else 0
                except:
                    qual = 0
                    
                end_str = info.get("END", "")
                svlen_str = info.get("SVLEN", "").split(",")[0]

                if svlen_str:
                    try:
                        svlen = abs(int(svlen_str))
                    except:
                        svlen = None
                elif source_type == "svbenchmark" and re.fullmatch(r"[ATGCNatgcn]+", parts[3].strip()) and re.fullmatch(r"[ATGCNatgcn]+", parts[4].strip()):
                    svlen = abs(len(parts[4].strip()) - len(parts[3].strip()))

                if end_str:
                    try:
                        end = int(end_str)
                    except:
                        end = None

            elif source_type == "evalsvcallers":
                tf_chrom = parts[0].strip().split(" ")
                if len(tf_chrom) != 2 or tf_chrom[0] != "TP":
                    continue
                chrom = tf_chrom[1]

                try:
                    pos = int(parts[1])
                    svtype = parts[2].strip().upper()
                    if svtype == "BND":
                        continue

                    info_field = parts[7]
                    info = {}
                    for kv in info_field.split(";"):
                        if "=" in kv:
                            k, v = kv.split("=", 1)
                            info[k] = v

                    end_str = info.get("END", "")
                    svlen_str = info.get("SVLEN", "").split(",")[0]
                    end = int(end_str) if end_str.isdigit() else None
                    svlen = abs(int(svlen_str)) if svlen_str.lstrip("-").isdigit() else None
                    try:
                        qual = int(float(parts[5])) if parts[5].replace('.', '', 1).isdigit() else 0
                    except:
                        qual = 0
                except Exception as ex:
                    print(f"❌ Exception parsing line: {parts} → {ex}")
                    continue

            # Final fallback logic
            if end is None and svlen is not None:
                end = pos + abs(svlen)
            if svlen is None and end is not None:
                svlen = abs(end - pos)
            if end is None and svlen is None:
                end = pos + 1000
                svlen = 1000

            chrom = f"chr{chrom}" if not chrom.startswith("chr") else chrom
            if chrom not in valid_chroms:
                continue

            layout_chromosomes.add(chrom)
            svtypes_found.add(svtype)

            bin_start = (pos // bin_size) * bin_size
            histograms[svtype][(chrom, bin_start)] += 1

            if end != pos:
                source = {"id": chrom, "start": pos, "end": end}
                target = {"id": chrom, "start": end, "end": end + 1}
                color = svtype_color_map.get(svtype, "#95a5a6")

                raw_chords.append({
                    "source": source,
                    "target": target,
                    "color": color,
                    "value": svlen
                })

                chord_metadata.append({
                    "source": source,
                    "target": target,
                    "svtype": svtype,
                    "gt": gt,
                    "reads": reads,
                    "qual": qual,
                    "svlen": svlen
                })

    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]
    layout = [
        {
            "id": chrom,
            "label": chrom,
            "color": chrom_color_map.get(chrom, "#bbbbbb"),
            "len": chromosome_lengths[chrom],
        }
        for chrom in chrom_order if chrom in layout_chromosomes
    ]

    for svtype, bins in histograms.items():
        data = [
            {
                "block_id": chrom,
                "start": start,
                "end": min(start + bin_size, chromosome_lengths.get(chrom, start + bin_size)),
                "value": count
            }
            for (chrom, start), count in bins.items() if count > 0
        ]
        if data:
            tracks.append({
                "type": "histogram",
                "data": data,
                "name": svtype,
                "color": svtype_color_map.get(svtype, "#95a5a6"),
                "height": 0.08
            })

    circos_json = {
        "layout": layout,
        "chords": raw_chords,
        "chord_metadata": chord_metadata,
        "tracks": tracks,
        "detected_svtypes": sorted(svtypes_found)
    }

    with open(output_json_path, "w") as f:
        json.dump(circos_json, f, indent=2)

def plot_sankey(df, *, all_chromosomes=False):
 
    df["CHROM"] = df["CHROM"].astype(str).str.replace("^chr", "", regex=True)
    chrom_svtype_counts = df.groupby(["CHROM", "SVTYPE"]).size().reset_index(name="count")

    chrom_order = [str(i) for i in range(1, 23)] + ["X", "Y"]
    if all_chromosomes:
        chrom_order = sort_chromosomes(chrom_svtype_counts["CHROM"])
    else:
        chrom_svtype_counts = chrom_svtype_counts[chrom_svtype_counts["CHROM"].isin(chrom_order)]
    if chrom_svtype_counts.empty:
        return html.Div("⚠️ No chromosome records available for Sankey plot.")
    chrom_svtype_counts["Chromosome_Sort"] = chrom_svtype_counts["CHROM"].apply(lambda v: chrom_order.index(v))
    chrom_svtype_counts = chrom_svtype_counts.sort_values("Chromosome_Sort")
    chrom_svtype_counts["CHROM"] = "chr" + chrom_svtype_counts["CHROM"].astype(str)

    chrom_order_sorted = chrom_svtype_counts["CHROM"].unique().tolist()
    svtypes_sorted = chrom_svtype_counts["SVTYPE"].unique().tolist()
    labels = chrom_order_sorted + svtypes_sorted
    label_to_idx = {label: idx for idx, label in enumerate(labels)}

    sources = chrom_svtype_counts["CHROM"].map(label_to_idx)
    targets = chrom_svtype_counts["SVTYPE"].map(label_to_idx)
    values = chrom_svtype_counts["count"]
    
    node_colors = (
        ['#DC143C'] * len(chrom_order_sorted) +  # chromosomes (default light blue)
        [svtype_color_map.get(sv, '#999999') for sv in svtypes_sorted]  # svtypes
    )
    # 🎨 Define link colors based on target SVTYPE
    target_colors = chrom_svtype_counts["SVTYPE"].map(
        lambda sv: svtype_color_map.get(sv, 'rgba(160,160,160,0.4)')
    )
    link_colors = target_colors.apply(lambda c: c.replace("rgb(", "rgba(").replace(")", ",0.5)") if c.startswith("rgb(") else c)
    
    fig = go.Figure(go.Sankey(
        node=dict(
            pad=15,
            thickness=20,
            line=dict(color="black", width=0.5),
            label=labels,
            color=node_colors
        ),
        link=dict(
            source=sources,
            target=targets,
            value=values,
            color=link_colors
        )
    ))
    fig.update_layout(title_text="Chromosome to SVTYPE Sankey Plot", font_size=14)
    legend = html.Div([
            html.Div([
                html.Span(style={
                    'backgroundColor': svtype_color_map.get(sv, '#999'),
                    'display': 'inline-block',
                    'width': '15px',
                    'height': '15px',
                    'marginRight': '5px',
                    'borderRadius': '3px'
                }),
                html.Span(f"{sv}", style={'marginRight': '15px', 'fontSize': '14px'})
            ], style={'display': 'inline-block'}) for sv in svtypes_sorted
        ], style={'padding': '10px 0', 'textAlign': 'left'})


    return html.Div([
        legend,
        dcc.Graph(
            id="chromosome-to-svtype-sankey-figure",
            figure=fig,
            style={"height": "700px", "width": "100%"}
        )
        
    ])
def plot_clustergram(df, selected_chroms=None, *, selected_svtype=None, all_chromosomes=False):
    # ✅ Always re-extract SVTYPE from INFO
    df = df.copy()
    df["SVTYPE"] = df["INFO"].astype(str).str.extract(r"(?:^|;)SVTYPE=([^;]+)")
    df = df[df["SVTYPE"].notnull()]
    df["CHROM"] = df["CHROM"].astype(str).str.strip().str.replace("^chr", "", regex=True)
    if not all_chromosomes:
        df = df[df["SVTYPE"] != "BND"]
        df = df[df["CHROM"].isin([str(i) for i in range(1, 23)] + ["X", "Y"])]
    df["CHROM"] = "chr" + df["CHROM"]

    pivot_df = df.groupby(["CHROM", "SVTYPE"]).size().unstack(fill_value=0)
    chrom_order = sort_chromosomes(pivot_df.index)
    pivot_df = pivot_df.reindex(chrom_order)

    if pivot_df.empty:
        return html.Div("⚠️ No data available for Clustergram.")

    if selected_chroms is None:
        selected_chroms = [c for c in chrom_order if c in pivot_df.index]
    else:
        selected_chroms = [c for c in selected_chroms if c in pivot_df.index]
    if not selected_chroms:
        return html.Div("⚠️ No selected chromosomes available for Clustergram.")
    pivot_df = pivot_df.loc[selected_chroms]

    if selected_svtype and selected_svtype != "ALL":
        if selected_svtype not in pivot_df.columns:
            return html.Div(f"⚠️ No {selected_svtype} variants available for Clustergram.")
        pivot_df = pivot_df[[selected_svtype]]
    else:
        pivot_df = pivot_df.loc[(pivot_df != 0).any(axis=1), (pivot_df != 0).any(axis=0)]

    if pivot_df.empty:
        return html.Div("⚠️ No data available for Clustergram.")
    if 1 in pivot_df.shape:
        # A single row or column has no dendrogram on that axis.
        fig = go.Figure(go.Heatmap(
            x=pivot_df.columns.tolist(), y=pivot_df.index.tolist(), z=pivot_df.values,
            colorscale="Blues", zmin=0, colorbar=dict(title="Variant count"),
            hovertemplate="%{y} · %{x}<br>%{z:,} variants<extra></extra>",
        ))
        fig.update_layout(
            title="Clustergram Variant Counts", template="plotly_white",
            height=max(320, min(800, 180 + 24 * len(pivot_df))),
            xaxis_title="SV type", yaxis=dict(title="Chromosome", autorange="reversed"),
        )
        return dcc.Graph(id="clustergram-visualization-figure", figure=fig)

    # 1) Figure'ı üret
    fig = Clustergram(
        data=pivot_df.values,
        row_labels=pivot_df.index.tolist(),
        column_labels=pivot_df.columns.tolist(),
        color_map="RdBu",
        color_threshold={'row': 250, 'col': 700},
        height=800,
        width=900,
        display_ratio=[0.85, 0.15],
        # hidden_labels=[]  # gerekirse aç
    )
    
    # 2) Tüm x/y eksenlerinde tick label’ları AÇ
    layout_dict = fig.layout.to_plotly_json()
    
    axis_updates = {}
    for key in layout_dict.keys():
        if str(key).startswith("xaxis") or str(key).startswith("yaxis"):
            axis_updates[key] = dict(showticklabels=True)
    
    fig.update_layout(
        **axis_updates,
        title="Clustergram Visualization",
        margin=dict(l=110, r=60, t=50, b=110)
    )
    
    return dcc.Graph(
        id="clustergram-visualization-figure",
        figure=fig
    )
    
def plot_manhattan(df, selected_svtypes, threshold, *, scaled_qual_label=False):
    import numpy as np
    import pandas as pd
    import plotly.graph_objects as go
    from dash import dcc, html
    import re

    highlight_df_list = []
    score_label = "Scaled QUAL (QUAL / 200)" if scaled_qual_label else "-log10(P)"
    axis_label = score_label if scaled_qual_label else "-log10(P) estimated from QUAL"
    score_note = (
        "ℹ️ The Manhattan score is QUAL divided by 200."
        if scaled_qual_label
        else "ℹ️ QUAL-based Manhattan score is calculated as QUAL / 200, equivalent to −log10(P) where P = 10^(−QUAL / 200)."
    )

    df = df.copy()

    if selected_svtypes:
        df = df[df["SVTYPE"].isin(selected_svtypes)]

    if df.empty:
        return html.Div(
            "⚠️ Manhattan plot could not be generated because no selected SVTYPE records were found.",
            style={"color": "orange", "fontWeight": "bold"}
        )

    # ✅ Normalize CHROM and map only valid chromosomes
    df["CHROM"] = df["CHROM"].astype(str).str.strip().str.replace("^chr", "", regex=True)

    chromosomes = sort_chromosomes(df["CHROM"]) if scaled_qual_label else [str(i) for i in range(1, 23)] + ["X", "Y"]
    valid_chr_map = {chrom: index for index, chrom in enumerate(chromosomes)}

    df = df[df["CHROM"].isin(valid_chr_map.keys())].copy()

    if df.empty:
        return html.Div(
            "⚠️ Manhattan plot could not be generated because no valid chromosomes were found.",
            style={"color": "orange", "fontWeight": "bold"}
        )

    df["CHR"] = df["CHROM"].map(valid_chr_map).astype(int)

    # ✅ POS and QUAL numeric conversion
    df["BP"] = pd.to_numeric(df["POS"], errors="coerce")

    # QUAL can be "." in Truvari FN / truth-side records.
    # Convert invalid QUAL values to NaN instead of crashing.
    df["QUAL"] = pd.to_numeric(df["QUAL"], errors="coerce")

    # ✅ If SVLEN is missing, extract it from INFO for tooltip compatibility.
    if "SVLEN" not in df.columns or df["SVLEN"].isnull().all():
        df["SVLEN"] = df["INFO"].apply(
            lambda x: int(re.search(r"SVLEN=-?\d+", x).group().split("=")[1])
            if pd.notnull(x) and isinstance(x, str) and re.search(r"SVLEN=-?\d+", x)
            else None
        )

    # ✅ Remove records without usable QUAL for QUAL-based Manhattan.
    df = df.dropna(subset=["CHR", "BP", "QUAL", "SVTYPE"]).copy()

    if df.empty:
        return html.Div(
            "⚠️ Manhattan plot could not be generated because this file does not contain valid numeric QUAL values.",
            style={"color": "orange", "fontWeight": "bold"}
        )

    # ✅ IMPORTANT FIX:
    # Instead of calculating P = 10^(-QUAL/200) and then -log10(P),
    # directly use the mathematically equivalent value QUAL/200.
    # This avoids divide-by-zero warnings when P underflows to 0.
    df["neglog10P"] = df["QUAL"] / 200.0

    df = df.dropna(subset=["CHR", "BP", "neglog10P", "SVTYPE"]).copy()

    offset = 0
    tick_positions = []
    tick_labels = []
    fig = go.Figure()

    for chrom in sorted(df["CHR"].unique()):
        chr_df = df[df["CHR"] == chrom].copy()
        chr_df["cumulative_bp"] = chr_df["BP"] + offset

        midpoint = chr_df["cumulative_bp"].median()
        tick_positions.append(midpoint)
        chrom_label = f"chr{chromosomes[chrom]}"
        tick_labels.append(chrom_label)

        for svtype in chr_df["SVTYPE"].unique():
            sv_df = chr_df[chr_df["SVTYPE"] == svtype].copy()

            fig.add_trace(go.Scatter(
                x=sv_df["cumulative_bp"],
                y=sv_df["neglog10P"],
                mode="markers",
                name=f"{chrom_label}-{svtype}",
                marker=dict(
                    color=svtype_color_map.get(svtype, "#999999"),
                    size=4
                ),
                customdata=sv_df[["CHROM", "POS", "SVTYPE", "SVLEN", "QUAL"]],
                hovertemplate=(
                    "CHROM: chr%{customdata[0]}<br>"
                    "POS: %{customdata[1]}<br>"
                    "SVTYPE: %{customdata[2]}<br>"
                    "SVLEN: %{customdata[3]}<br>"
                    "QUAL: %{customdata[4]}<br>"
                    f"{score_label}: %{{y}}<extra></extra>"
                )
            ))

        highlight_chr_df = chr_df[chr_df["neglog10P"] > threshold].copy()

        if not highlight_chr_df.empty:
            highlight_df_list.append(highlight_chr_df)

        offset = chr_df["cumulative_bp"].max() + 1_000_000

    if highlight_df_list:
        all_high = pd.concat(highlight_df_list)

        fig.add_trace(go.Scatter(
            x=all_high["cumulative_bp"],
            y=all_high["neglog10P"],
            mode="markers",
            name="Points of Interest",
            marker=dict(color="red", size=6),
            showlegend=True
        ))

    fig.add_shape(
        type="line",
        x0=0,
        x1=offset,
        y0=threshold,
        y1=threshold,
        line=dict(color="red", dash="dash")
    )

    fig.update_layout(
        title="Interactive Manhattan Plot for Structural Variants",
        xaxis=dict(
            tickmode="array",
            tickvals=tick_positions,
            ticktext=tick_labels
        ),
        yaxis_title=axis_label,
        height=600,
        margin=dict(t=50, l=60, r=30, b=60)
    )

    # === SVTYPE Legend ===
    svtypes = df["SVTYPE"].dropna().unique().tolist()

    legend = html.Div([
        html.Div([
            html.Span(style={
                "backgroundColor": svtype_color_map.get(sv, "#999999"),
                "display": "inline-block",
                "width": "15px",
                "height": "15px",
                "marginRight": "5px",
                "borderRadius": "3px"
            }),
            html.Span(
                f"{sv}",
                style={"marginRight": "15px", "fontSize": "14px"}
            )
        ], style={"display": "inline-block"})
        for sv in svtypes
    ], style={"padding": "10px 0", "textAlign": "left"})

    return html.Div([
        html.Div(
            score_note,
            style={
                "color": "#555",
                "fontWeight": "normal",
                "textAlign": "left",
                "marginTop": "0px",
                "marginBottom": "20px",
                "fontSize": "13px"
            }
        ),
        legend,
        dcc.Graph(
            id="qual-based-manhattan-figure",
            figure=fig
        )
        
    ])
def plot_manhattan_svlen(df, selected_svtypes, log10_threshold):
    """
    Manhattan plot using SV length (SVLEN) on the Y-axis (log₁₀ scale).

    Parameters
    ----------
    df : pd.DataFrame
        Parsed VCF data frame containing CHROM, POS, SVTYPE, SVLEN columns.
    selected_svtypes : list of str
        SV types to include in the plot (e.g. ['DEL', 'INS']).
    log10_threshold : float
        Threshold expressed in log₁₀(SVLEN) space, consistent with the
        logarithmic Y-axis.  Variants whose log₁₀(SVLEN) exceeds this value
        are highlighted in red as 'Points of Interest'.
        Default slider value is 4, corresponding to SVLEN > 10,000 bp.
        Examples:
            3  → SVLEN > 1,000 bp
            4  → SVLEN > 10,000 bp  (default)
            5  → SVLEN > 100,000 bp
            6  → SVLEN > 1,000,000 bp
    """
    import numpy as np
    import plotly.graph_objects as go
    from dash import dcc

    highlight_df_list = []

    # ── convert log10 threshold to actual bp for annotation ──────────────
    svlen_threshold_bp = 10 ** log10_threshold

    df = df[df["SVTYPE"].isin(selected_svtypes)]
    df["CHROM"] = df["CHROM"].astype(str).str.strip().str.replace("^chr", "", regex=True)
    valid_chr_map = {str(i): i for i in range(1, 23)}
    valid_chr_map.update({"X": 23, "Y": 24})
    df = df[df["CHROM"].isin(valid_chr_map.keys())]
    df["CHR"] = df["CHROM"].map(valid_chr_map).astype(int)

    df["BP"] = pd.to_numeric(df["POS"], errors="coerce")
    df["SVLEN"] = pd.to_numeric(df["SVLEN"], errors="coerce")
    df = df.dropna(subset=["CHR", "BP", "SVLEN", "SVTYPE"])
    df = df[df["SVLEN"] > 0]   # log scale cannot handle zero

    offset = 0
    tick_positions = []
    tick_labels = []
    fig = go.Figure()

    for chrom in sorted(df["CHR"].unique()):
        chr_df = df[df["CHR"] == chrom].copy()
        chr_df["cumulative_bp"] = chr_df["BP"] + offset
        midpoint = chr_df["cumulative_bp"].median()
        tick_positions.append(midpoint)
        tick_labels.append(f"chr{chrom if chrom <= 22 else ('X' if chrom == 23 else 'Y')}")

        for svtype in chr_df["SVTYPE"].unique():
            sv_df = chr_df[chr_df["SVTYPE"] == svtype]
            fig.add_trace(go.Scatter(
                x=sv_df["cumulative_bp"],
                y=sv_df["SVLEN"],
                mode='markers',
                name=f"chr{chrom}-{svtype}",
                marker=dict(size=4),
                customdata=sv_df[["CHROM", "POS", "SVTYPE", "SVLEN"]],
                hovertemplate=(
                    "CHROM: %{customdata[0]}<br>"
                    "POS: %{customdata[1]}<br>"
                    "SVTYPE: %{customdata[2]}<br>"
                    "SVLEN: %{customdata[3]:,} bp<extra></extra>"
                )
            ))

        # ── highlight in log10 space (consistent with Y-axis) ────────────
        highlight_chr_df = chr_df[np.log10(chr_df["SVLEN"]) > log10_threshold]
        if not highlight_chr_df.empty:
            highlight_df_list.append(highlight_chr_df)

        offset = chr_df["cumulative_bp"].max() + 1_000_000

    if highlight_df_list:
        all_high = pd.concat(highlight_df_list)
        fig.add_trace(go.Scatter(
            x=all_high["cumulative_bp"],
            y=all_high["SVLEN"],
            mode='markers',
            name=f"Points of Interest (SVLEN > {int(svlen_threshold_bp):,} bp)",
            marker=dict(color="red", size=6),
            showlegend=True
        ))

    # ── threshold line in actual SVLEN units (plot is already log-scaled) ─
    fig.add_shape(
        type="line",
        x0=0, x1=offset,
        y0=svlen_threshold_bp, y1=svlen_threshold_bp,
        line=dict(color="red", dash="dash")
    )

    # Annotation on the threshold line
    fig.add_annotation(
        x=offset * 0.02,
        y=svlen_threshold_bp,
        text=f"Threshold: {int(svlen_threshold_bp):,} bp",
        showarrow=False,
        yshift=8,
        font=dict(size=11, color="red"),
        xanchor="left"
    )

    fig.update_layout(
        title="Interactive Manhattan Plot — SV Length Distribution Across Chromosomes",
        xaxis=dict(
            title="Chromosome",
            tickmode='array',
            tickvals=tick_positions,
            ticktext=tick_labels
        ),
        yaxis=dict(
            title="SV Length (bp, log₁₀ scale)",
            type="log"
        ),
        height=600,
        margin=dict(t=60, l=80, r=30, b=60)
    )

    return dcc.Graph(
        id="svlen-based-manhattan-figure",
        figure=fig
    )
def plot_circos(graph_type, selected_svtypes, circos_data, svtype_color_map, component_id='circos-plot'):
    if not circos_data or not circos_data.get("layout"):
        return html.Div("No Circos data available.")

    selected_svtypes = selected_svtypes or []
    tracks = update_tracks(graph_type, selected_svtypes, circos_data, svtype_color_map)
    if not tracks:
        return html.Div("⚠️ Select at least one SVTYPE to render Circos tracks.")
 # 🔶 Create a color legend based on selected SVTYPEs
    legend = html.Div([
        html.Div([
            html.Span(style={
                'backgroundColor': svtype_color_map.get(sv, '#999'),
                'display': 'inline-block',
                'width': '15px',
                'height': '15px',
                'marginRight': '5px',
                'borderRadius': '3px'
            }),
            html.Span(f"{sv}", style={'marginRight': '15px', 'fontSize': '14px'})
        ], style={'display': 'inline-block'}) for sv in selected_svtypes
    ], style={'padding': '10px 0', 'textAlign': 'left'})

    
    return html.Div([
        legend,
        dashbio.Circos(
        id=component_id,
        layout=circos_data["layout"],
        selectEvent={"0": "hover"},
        tracks=tracks,
        config={
            "innerRadius": 250,
            "outerRadius": 300,
            "ticks": {
                "display": True,
                "spacing": 10000000,
                "labelSpacing": 5
            },
            "labelLayout": {
                "spacing": 60,
                "radialOffset": 90
            },
            "tooltipContent": {
                "source": "source.id + ':' + source.start + '-' + source.end",
                "target": "target.id + ':' + target.start + '-' + target.end"
            }
        },
        size=800
    )
])

def load_vcf_dataframe(file_path, source_type):

    try:
        if not file_path or not os.path.exists(file_path):
            return None

        if source_type == 'svbenchmark':
            df = _normalize_svbenchmark_df(file_path)
            return None if df.empty else df

        if source_type == 'evalsvcallers':
            df = read_table_maybe_gzip(file_path, sep="\t", comment="#", header=None)
            # ✅ Step 1: Split TF + CHROM from column 0 if needed
            
            tf_chrom = df[0].astype(str).str.strip().str.split(" ", expand=True)
            df.insert(0, "TF", tf_chrom[0])
            df.insert(1, "CHROM", tf_chrom[1])
            df = df.drop(columns=[0])
            df = df[df["TF"] == "TP"]
            df = df.drop(columns=["TF"])
            # ✅ Rename columns if not already done
            if df.shape[1] == 8 and not all(col in df.columns for col in ["CHROM", "POS", "SVTYPE", "QUAL", "INFO"]):
                df.columns = ["CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO"]
        else:
            try:
                df = read_table_maybe_gzip(file_path, sep="\t", comment="#", header=None)
                if df.shape[1] >= 8:
                    df = df.iloc[:, :8]
                    df.columns = ["CHROM", "POS", "SVTYPE", "col4", "col5", "QUAL", "FILTER", "INFO"]
                else:
                    raise ValueError("VCF/Caller file must have at least 8 columns.")
            except Exception as e:
                print(f"❌ Failed to load VCF/Caller file: {e}")
                return None

        # Clean CHROM
        df["CHROM"] = df["CHROM"].astype(str).str.strip().str.replace("^chr", "", regex=True)

        # Extract SVTYPE from INFO if missing or empty
        if df["SVTYPE"].isnull().all() or df["SVTYPE"].astype(str).str.strip().eq("").all():
            df["SVTYPE"] = df["INFO"].str.extract(r"SVTYPE=([^;]+)")

        # Ensure QUAL is numeric
        df["QUAL"] = pd.to_numeric(df["QUAL"], errors='coerce')

        # Extract SVLEN from INFO
        df["SVLEN"] = df["INFO"].apply(
            lambda x: int(re.search(r"SVLEN=-?\d+", x).group().split("=")[1])
            if pd.notnull(x) and isinstance(x, str) and re.search(r"SVLEN=-?\d+", x)
            else None
        )

        return df

    except Exception as e:
        print(f"❌ Unexpected error in load_vcf_dataframe(): {e}")
        return None
def update_tracks(graph_type, selected_svtypes, circos_data, svtype_color_map):
    if graph_type == "histogram":
        tracks = []
        for track in circos_data.get("tracks", []):
            if track["name"] in selected_svtypes:
                tracks.append({
                    "type": "HISTOGRAM",
                    "data": track["data"],
                    "config": {
                        "color": svtype_color_map.get(track["name"], "#95a5a6"),
                        "innerRadius": 200,
                        "outerRadius": 250,
                        "opacity": 0.9,
                        "tooltipContent": {"name": "block_id", "value": "value"}
                    }
                })
        return tracks

    return []

# ---- File Download ----
def serve_file_for_download(filename):
    return flask.send_from_directory(os.path.abspath(session_path(VISUALIZATION_OUTPUT_DIR)), filename, as_attachment=True)

from dash import html, dcc
import dash_bootstrap_components as dbc
from layouts.truvari_functions import get_reference_options


def get_svbenchmark_layout():
    """Render the left-panel inputs and parameters for SVbenchmark (SVanalyzer v0.36)."""
    shared_input_style = {
        'fontFamily': '"Times New Roman", Times, serif',
        'width': '200px',
        'marginLeft': '0px'
    }

    shared_label_style = {
        'fontFamily': '"Times New Roman", Times, serif',
        'width': '400px',
        'display': 'inline-block'
    }

    shared_row_style = {
        'marginBottom': '8px'
    }

    ref_options = get_reference_options()

    return html.Div([
        html.H3(
            "Select Truth VCF File (.vcf / .vcf.gz)",
            style={'marginTop': '20px', 'fontFamily': '"Times New Roman", Times, serif', 'fontSize': '20px'}
        ),

        dcc.RadioItems(
            id="svb_truth_choice",
            options=[
                {"label": "Univar SV Katalog", "value": "univar"},
                {"label": "Upload Custom Truth Set", "value": "custom"}
            ],
            value="custom",
            inline=True,
            labelStyle={'display': 'block', 'fontFamily': '"Times New Roman", Times, serif'}
        ),

        html.Div(
            id='svb-truth-upload-container',
            children=[
                dcc.Upload(
                    id='svb-truth-upload',
                    children=html.Div(['📎 Drag and Drop or Select File']),
                    style={
                        'width': '100%', 'height': '60px', 'lineHeight': '60px',
                        'borderWidth': '1px', 'borderStyle': 'dashed', 'borderRadius': '5px',
                        'textAlign': 'center', 'margin': '10px', 'fontFamily': '"Times New Roman", Times, serif'
                    },
                    multiple=False
                )
            ],
            style={'width': '100%'}
        ),

        html.H3(
            "Upload Test VCF File (.vcf / .vcf.gz)",
            style={'marginTop': '20px', 'fontFamily': '"Times New Roman", Times, serif', 'fontSize': '20px', 'whiteSpace': 'nowrap'}
        ),
        html.Div([
            dcc.Upload(
                id='svb-test-upload',
                children=html.Div(['📎 Drag and Drop or Select File']),
                style={
                    'width': '100%', 'height': '60px', 'lineHeight': '60px',
                    'borderWidth': '1px', 'borderStyle': 'dashed', 'borderRadius': '5px',
                    'textAlign': 'center', 'margin': '10px', 'fontFamily': '"Times New Roman", Times, serif'
                },
                multiple=False
            )
        ], style={'width': '100%'}),

        html.Div([
            html.Label("Reference genome input:", style=shared_label_style),

            dcc.RadioItems(
                id="svb-ref-input-mode",
                options=[
                    {"label": "Select from reference folder", "value": "folder"},
                    {"label": "Upload custom reference FASTA", "value": "upload"}
                ],
                value="folder",
                inline=False,
                labelStyle={
                    'display': 'block',
                    'fontFamily': '"Times New Roman", Times, serif',
                    'marginBottom': '5px'
                }
            ),

            html.Div(
                id="svb-ref-dropdown-container",
                children=[
                    html.Label("Select reference genome:", style=shared_label_style),

                    dcc.Dropdown(
                        id='svb-ref-selector',
                        options=ref_options,
                        placeholder="Select reference FASTA from reference_files folder",
                        style={'width': '100%'}
                    ),

                    html.Div(
                        id='svb-ref-selected-info',
                        style={
                            'marginTop': '5px',
                            'fontFamily': '"Times New Roman", Times, serif'
                        }
                    ),

                    html.Small(
                        "If the required reference genome is not listed, copy the FASTA file into "
                        "`uploaded_files/reference_files/` in a local deployment, or mount this directory in Docker. "
                        "After refreshing the page, the reference FASTA will appear in this dropdown.",
                        style={
                            'display': 'block',
                            'color': 'gray',
                            'fontFamily': '"Times New Roman", Times, serif',
                            'marginTop': '5px',
                            'marginBottom': '10px'
                        }
                    )
                ],
                style={'display': 'block', 'width': '100%'}
            ),

            html.Div(
                id="svb-ref-upload-container",
                children=[
                    dbc.Alert(
                        [
                            html.Div("Upload mode selected.", style={"fontWeight": "bold"}),
                            html.Div(
                                "After selecting a reference FASTA file, please wait until the upload-completed message appears. "
                                "Large reference files may take several minutes and the browser may appear inactive during upload."
                            ),
                            html.Div(
                                "For large reference genomes, copying the FASTA file into the reference_files folder or mounting it with Docker is recommended."
                            )
                        ],
                        color="warning",
                        style={
                            "fontFamily": '"Times New Roman", Times, serif',
                            "fontSize": "13px",
                            "marginTop": "10px"
                        }
                    ),

                    dcc.Upload(
                        id='svb-ref-upload',
                        children=html.Div(['📎 Upload custom reference FASTA (.fa/.fasta/.fna)']),
                        style={
                            'width': '100%',
                            'height': '60px',
                            'lineHeight': '60px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center',
                            'margin': '10px 0',
                            'fontFamily': '"Times New Roman", Times, serif',
                            'backgroundColor': '#f8f9fa'
                        },
                        multiple=False
                    )
                ],
                style={'display': 'none', 'width': '100%'}
            )
        ], style={'width': '100%', 'marginBottom': '20px'}),

        html.Div([
            html.Label("High-confident region BED restriction (--includebed):", style=shared_label_style),

            dcc.RadioItems(
                id="svb-bed-mode",
                options=[
                    {"label": "Do not use BED file", "value": "no_bed"},
                    {"label": "Use BED file", "value": "use_bed"}
                ],
                value="no_bed",
                inline=False,
                labelStyle={
                    'display': 'block',
                    'fontFamily': '"Times New Roman", Times, serif',
                    'marginBottom': '5px'
                }
            ),

            html.Div(
                id="svb-bed-upload-container",
                children=[
                    dcc.Upload(
                        id='svb-bed-upload',
                        children=html.Div(['📎 Drag and Drop or Select BED File']),
                        style={
                            'width': '100%',
                            'height': '60px',
                            'lineHeight': '60px',
                            'borderWidth': '1px',
                            'borderStyle': 'dashed',
                            'borderRadius': '5px',
                            'textAlign': 'center',
                            'margin': '10px',
                            'fontFamily': '"Times New Roman", Times, serif'
                        },
                        multiple=False
                    ),

                    html.Div(
                        id='svb-bed-upload-info',
                        style={
                            'marginTop': '5px',
                            'fontFamily': '"Times New Roman", Times, serif'
                        }
                    ),

                    html.Small(
                        "If provided, SVbenchmark evaluation will be restricted to the genomic regions in this BED file via bedtools.",
                        style={
                            'display': 'block',
                            'color': 'gray',
                            'fontFamily': '"Times New Roman", Times, serif',
                            'marginLeft': '10px',
                            'marginBottom': '15px'
                        }
                    )
                ],
                style={'display': 'none', 'width': '100%'}
            )
        ], style={'width': '100%', 'marginBottom': '20px'}),

        html.Div([
            html.Div([
                html.Label("Max breakpoint distance (--maxdist):", style=shared_label_style),
                dcc.Input(id='svb-param-maxdist', type='number', min=0, placeholder='default: 100000', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Max normalized alignment shift (--normshift):", style=shared_label_style),
                dcc.Input(id='svb-param-normshift', type='number', min=0, max=1, step=0.01, placeholder='default: 1.0', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Max normalized size difference (--normsizediff):", style=shared_label_style),
                dcc.Input(id='svb-param-normsizediff', type='number', min=0, max=1, step=0.01, placeholder='default: 1.0', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Max normalized edit distance (--normdist):", style=shared_label_style),
                dcc.Input(id='svb-param-normdist', type='number', min=0, step=0.01, placeholder='default: 1.0', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Min variant size (--minsize):", style=shared_label_style),
                dcc.Input(id='svb-param-minsize', type='number', min=0, placeholder='default: 0', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Test VCF FILTER value (--testfilter):", style=shared_label_style),
                dcc.Input(id='svb-param-testfilter', type='text', placeholder='optional single token (e.g., PASS)', style=shared_input_style)
            ], style=shared_row_style),

            html.Div([
                html.Label("Truth VCF FILTER value (--truthfilter):", style=shared_label_style),
                dcc.Input(id='svb-param-truthfilter', type='text', placeholder='optional single token (e.g., PASS)', style=shared_input_style)
            ], style=shared_row_style),
        ]),

        html.Small(
            "SVbenchmark (SVanalyzer v0.36) compares sequence-resolved variants (ATGC REF/ALT) and symbolic <DEL> records "
            "with INFO/END via local alternate-haplotype alignment (edlib). Note: SVbenchmark v0.36 applies size >= minsize "
            "to Truth variants vs strict size > minsize to Test variants, and unresolved symbolic calls (<DUP>, <INV>, "
            "<INS> without sequence, BND) cannot be haplotype-aligned and are still counted as automatic FP/FN if not filtered.",
            style={
                'display': 'block',
                'color': '#555',
                'fontFamily': '"Times New Roman", Times, serif',
                'marginTop': '8px',
                'marginBottom': '8px'
            }
        ),

        dbc.Button(
            'Run SVbenchmark',
            id='svb-run-btn',
            color='primary',
            className='mt-3',
            style={'fontFamily': '"Times New Roman", Times, serif'}
        )
    ])

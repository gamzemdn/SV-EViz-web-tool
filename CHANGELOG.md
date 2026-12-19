# Changelog

## [1.1.0](https://github.com/gamzemdn/SV-EViz-web-tool/releases/tag/v1.1.0)

- Added SVbenchmark v0.36 to Comparison, Visualization, and Metrics, with a shared genome-wide HG002 example.
- Added interactive Circos histograms and per-variant inspection. Applied the Visualization variant-type filter to Clustergram examples and uploads.
- Isolated uploads and downloads by browser session, preserved EvalSVcallers inputs for retries, and made exports safe to write and download concurrently.
- Updated the app title to **SV Evaluation & Visualization** and initialized Dash component assets before Gunicorn accepts requests.

See the [release notes](docs/releases/v1.1.0.md) for verification evidence and deployment details.

## [1.0.0](https://github.com/gamzemdn/SV-EViz-web-tool/tree/v1.0.0)

Preserves the originally published SV-EViz source with SURVIVOR, Truvari, and EvalSVcallers.

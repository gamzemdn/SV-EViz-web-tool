# Genome-wide HG002 SVbenchmark example

SV-EViz uses this one run for the Comparison example, the FP Visualization example, and the Metrics report. The earlier chromosome 20–22 example files remain in place as validation evidence.

## Inputs and scope

| Role | Input |
| --- | --- |
| Truth | `example_data/comparison/truvari/GRCh38_HG002-T2TQ100-V1.0_stvar.vcf` |
| Test | `example_data/comparison/truvari/HG002_manta.vcf` |
| Regions | `example_data/comparison/truvari/GRCh38_HG2-T2TQ100-V1.1_stvar.benchmark.bed` |
| Reference | Local GRCh38.p12 `hg38.p12.fa` and its adjacent `.fai` |
| Benchmark | SVanalyzer v0.36, Bioconda build `0.36-pl5321hdfd78af_2` |

The run used all 9,658 intervals in the benchmark BED across chr1–chr22, chrX, and chrY. There was no chromosome-subset filter. The VCF contig lengths matched the reference for records on those chromosomes. Reference alleles agreed on all 86,139 truth and 10,912 caller records with A/C/G/T-only REF alleles on those chromosomes. Input preparation excluded 535 caller records on contigs absent from the reference. The complete BED yielded the same truth and test record multisets before and after preparation when IDs were ignored.

## Command and reproduction

Use the existing `run_svbenchmark_pipeline` to prepare the inputs, run the native tool, and derive DTP and PTP VCFs. Use a disposable output directory and the v0.36 tool environment. The pipeline passed the following options to SVbenchmark, alongside the prepared input and output paths.

```text
--ref /path/to/hg38.p12.fa
--includebed include.prepared.bed
--testfilter PASS --minsize 50 --maxdist 100000
--normshift 1.0 --normsizediff 1.0 --normdist 1.0
```

The locale was `C`. The truth FILTER was unset. The release used v0.36's native handling of unresolved symbolic calls. The reference, intermediate prepared VCFs, and logs are kept outside this example directory. [Input and output checksums](manifest.json)

## Native results and verification

| Metric | Value |
| --- | ---: |
| Detected truth variants (DTP) | 6,316 |
| True test predictions (PTP) | 5,750 |
| False positives (FP) | 652 |
| False negatives (FN) | 21,862 |
| Precision | 89.82% |
| Recall | 22.41% |
| F1 | 0.358759886691266 |

ChrY is present in FN. The DTP, PTP, and FP groups contain records on chr1–chr22 and chrX. The distance file has 16,983 candidate-pair records plus its header. Native rescoring with that file reproduced the report and the FP/FN files byte for byte. A separate replay of the distance matrix checked the exact VCF record multiset for each of DTP, PTP, FP, and FN. DTP and PTP are derived VCFs. The report, distances, and FP/FN records are native outputs.

| Packaged artifact | Bytes |
| --- | ---: |
| Native report | 321 |
| Native distances, gzip | 466,414 |
| Native FP VCF, gzip | 39,426 |
| Native FN VCF, gzip | 3,114,063 |
| Derived DTP VCF, gzip | 1,072,290 |
| Derived PTP VCF, gzip | 458,901 |
| Checksum and parameter manifest | 4,707 |

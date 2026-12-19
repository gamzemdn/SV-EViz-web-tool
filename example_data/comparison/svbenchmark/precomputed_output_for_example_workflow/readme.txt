Pre-computed SVBenchmark Example Outputs (SVanalyzer v0.36)

Note: Running SVBenchmark live requires a ~3 GB indexed GRCh38 reference FASTA
(not bundled in the repository or Docker image). Therefore, the Comparison Tab
example workflow uses these authentic pre-computed outputs generated with
official SVanalyzer v0.36 (`SVbenchmark`).

Command parameters used to generate this example output:
- Reference genome: GRCh38 (`hg38.p12.fa`)
- Truth VCF: `example_data/comparison/truvari/GRCh38_HG002-T2TQ100-V1.0_stvar.vcf`
- Test VCF: `example_data/comparison/truvari/HG002_manta.vcf`
- Included BED regions (`--includebed`): `chr20`, `chr21`, and `chr22` subset of
  `example_data/comparison/truvari/GRCh38_HG2-T2TQ100-V1.1_stvar.benchmark.bed`
  (471 intervals; keeps example repository files small while preserving real
  multi-chromosome HG002 comparisons)
- `--testfilter PASS`
- `--minsize 50`
- `--maxdist 100000`
- `--normshift 1.0`
- `--normsizediff 1.0`
- `--normdist 1.0`

Summary metrics reported in `svbenchmark.report`:
- Detected true variants (DTP): 377
- Undetected true variants (FN): 1577
- Recall (DTP/(DTP+FN)): 19.29%
- True predictions (PTP): 332
- False positives (FP): 44
- Precision (PTP/(PTP+FP)): 88.30%
- F1: 0.31667847383868

Files included:
- `svbenchmark.report`: Native precision/recall/F1 summary report
- `svbenchmark.falsepositives.vcf.gz`: Native headerless FP VCF calls (44 rows)
- `svbenchmark.falsenegatives.vcf.gz`: Native headerless FN VCF calls (1577 rows)
- `derived_dtp.vcf.gz`: Truth DTP calls derived by excluding FN rows from
  filtered/size-selected prepared truth VCF (377 rows)
- `derived_ptp.vcf.gz`: Test PTP calls derived by excluding FP rows from
  filtered/size-selected prepared test VCF (332 rows)
- `svbenchmark.distances.gz`: Native SVBenchmark normalized haplotype alignment
  distance table (1413 rows)

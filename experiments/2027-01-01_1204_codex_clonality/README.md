# Candidate clonality evidence and cohort totals

Does restricting detailed records to eligible candidates reduce memory and archive size without changing the cohort summary or candidate decisions? The experiment log has no earlier comparison for this reader. Compare the complete 4.11.0 reader (df29291) and the scoped reader on one deterministic, synthetic canonical TSV with 42,000 distinct identifiers and 181 candidates. Use the same CPU and environment for each process. Run a 512-row smoke case first, then three pairs.

Require identical summary counts, matched records and gate decisions and at least a 90% reduction in the primary metric, uncompressed JSON bytes of the clonality bundle. Also measure elapsed load and merge time, serialization time and peak process memory. Stop on mismatch, 2 GiB of resident memory per process or five minutes of local compute. This comparison does not estimate end-to-end runtime.

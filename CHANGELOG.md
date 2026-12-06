# Changelog

All notable changes to savont will be documented in this file.

## [0.9.1] - 2026-12-06

- Fixed `--pooled-samples` when an input file has no reads (e.g. a sample removed by QC): savont exited if it was the first file, and otherwise ignored the files after it when counting k-mers. Empty samples are now reported with a warning and zero counts. Reported in https://github.com/bluenote-1577/savont/issues/25.
- Warns when no reads pass length/quality filtering, instead of silently finishing with no ASVs.

## [0.9.0] - 2026-11-20

**Big performance improvements**. 

- Much faster iterative reclustering (~25x on a 1M-read pool), which could stall for days on large pooled runs (https://github.com/bluenote-1577/savont/issues/23).
- Faster chimera detection and read-to-ASV mapping; pooled per-sample counts reuse the main mapping (~2.4x faster end-to-end on a 1M-read pool).
- ~3x lower peak memory (10.8 → 3.7 GB on a 1M-read pool): reads store k-mer positions instead of k-mers, and pileups are stored more compactly.
- SNPmer clustering now uses the same filtered SNPmers as reclustering. **ASV outputs may change slightly** for diverse pooled samples.

## [0.8.2] - 2026-11-17

- Fixed chimera detection ignoring parent similarity since v0.4. Mosaics of near-identical parents (e.g. rRNA copy variants) were occasionally removed. **ASV outputs will change.**  Reported in https://github.com/bluenote-1577/savont/issues/22. Overall, there will be less aggressive chimera filtering (slightly more ASVs), but a few extra ASVs may be filtered due to a new single-parent chimera filter step. 

## [0.8.1] - 2026-10-28

- Fixed `final_assignments.tsv` showing every read as `unassigned` when read names contain tabs (dorado writes BAM tags there). `read_id` is now the name up to the first whitespace.
- Now reports the percentage of reads carrying cutadapt's trailing `rc` marker, and warns when none do.

## [0.8.0] - 2026-10-10 

- Reduced peak memory in Stage 4 (pileup analysis). Memory is now, for some datasets, reduced to a third of peak RAM (~2.9x less memory)
- Increased speed substantially: ~1.3x faster end-to-end, with read clustering ~3.3x faster and EM refinement ~1.6x faster. About 1.7x faster. 
- Ran a `rustfmt` - will look like huge code changes occurred. 
- Fixed a bug where empty consensus ASVs could cause savont to crash. 

Technical changes:
- Greedy clustering verified candidates with `Vec::contains` (a linear scan). Representative k-mer sets are now prebuilt, making the inner loop hash lookups instead. ~3x speedup.
- EM refinement rebuilt each candidate ASV's minimizer set and uppercased sequence inside the per-read loop; both are now precomputed once per ASV. Stage 7: 1.5x speedup. 
- Pileups were all materialized at once, so peak memory grew with cluster count (tens of GB on diverse communities). They are now built and analyzed in batches under a memory budget, and error-rate estimation only builds the deepest 10% it actually uses.
- Preallocated pileup base vectors (`Vec::with_capacity`), removing thousands of reallocations per cluster.
- Lowered minimap2 `bucket_bits` from 14 to 4 for short references, cutting index construction ~5-9x where an index serves only a few queries. `bucket_bits` only shards the minimizer hash table, so alignments are unaffected.

## [0.7.0] - 2026-8-30

- Added `final_assignments.tsv` to the output directory: a clean read-to-ASV assignment table with columns `read_id`, `asv`, `alignment_identity`, and `est_read_identity` (Phred-estimated per-base read accuracy). Covers all reads that passed length/quality filters; reads with no valid EM alignment are marked `unassigned`.
- Renamed the primary ASV identifier from `final_consensus_N` to `final_asv_N` in `final_asvs.fasta` headers and `feature-table.tsv` row IDs.
- Moved `final_clusters.tsv` to `temp/final_clusters.tsv` (internal Stage 5 cluster membership, not user-facing).
- Made default ASV outputs more deterministic across repeated runs and thread counts.
- Fixed SILVA database download to point at correct download URL. 

## [0.6.4] - 2026-8-17

- Added the UNITE database for ITS classification. 

## [0.6.3] - 2026-8-3

- Fixed a bug in `--pooled-samples` mode where per-sample read counts were assigned to the wrong ASVs. The EM FASTA (`final_asvs_for_em.fasta`) was written before a depth-based re-sort of the consensus array, so Stage 7b's ASV indices no longer matched the final consensus ordering. The FASTA is now rewritten after the sort.
- Clarified `read_to_asv_mappings.tsv`: ASV column now uses `debug_id:N` instead of `asv:N` to make clear it refers to the internal debug ID, not the final `final_consensus_N` number.

## [0.6.2] - 2026-7-20

- Replaced SPOA C++ bindings (`spoa_rs`) with `spoars`, a native pure-Rust POA implementation (no C++ build toolchain required)
- Banded POA alignment is now the default for consensus generation (`--no-band` to revert to exact alignment). This makes consensus generation quite a bit faster for long amplicons. 

## [0.6.1] - 2026-6-29

- Fixing cross-platform build issues and ISA architecture issues due to spoa-rs not having the right flags. 

## [0.6.0] - 2026-6-25

- Renamed `savont merge` to `savont export` to better reflect its dual use: exporting a single run to QIIME2 format and combining multiple runs.
- Added support for pooling samples during `savont asv` with `--pooled-samples`. 
- Fixed a bug with `savont export` (formerly `savont merge`) that failed to merge reverse complemented sequences. 
- Made the cluster IDs in the TSV files more transparent and correspond to the main final_asvs.fasta file. 
- Fixed out-of-index bug.
- Made things less non-deterministic. More testing still needed, but looks better. 

## [0.5.1] - 2026-6-14

- Added a way to autodetect samples with low polymorphism. In this case, we don't proceed with SNPmer clustering and just proceed with k-mer clusters + polishing.
- Added `-m` and `-M` for min read length and max read length CLI arguments. 

## [0.5.0] - 2026-05-11

### Changed

- **`savont merge`** command added. Allows merging of multiple savont runs with outputs that are easily useable by QIIME. Merges ASVs across multiple samples with a simple fuzzy clustering algorithm. 
- **Fixed ASV sequence boundary issues**: ASV ends were getting cut off during consensus generation. This is now fixed -- ASV boundaries should be more consistent across samples.
- **Fixed `savont classify` thresholds**: Using taxonomic thresholds for sequence identity for `savont classify` from Yarza et al. by default. 

## [0.4.0] - 2026-04-28

### Changed

- **Classify / Download command** usage changed. Databases are refactored, download logic are changed, and greengenes2 is added. 
- Tax IDs are removed from `species_abundance.tsv`. 

### Added

- **`savont sintax` command**: new k-mer bootstrap classification subcommand implementing the SINTAX algorithm for genus-level taxonomic classification. Uses 12-mers with 100 bootstrap iterations (32 k-mers sampled per iteration) to produce per-rank confidence scores. Key options: `--min-bootstrap` (default 0.8), `--n-iter` (default 100).
- **GreenGenes2 2024.09 database**: support for the GreenGenes2 species-level trainset via `savont download --dbs greengenes2-2024.09`. Ranks missing annotation are reported as `Greengenes_unannotated`.
- **Multiple database downloads**: `savont download --dbs` now accepts multiple database keywords in one invocation.
- **Auto-detection of database type**: `savont classify` and `savont sintax` auto-detect the database type from a `.savont_db` marker file or the directory name, removing the need to specify the database format manually.
- **`--detailed-unclassified` flag** for `savont classify` and `savont sintax`: outputs `UNCLASSIFIED-(asv_header)` instead of `UNCLASSIFIED` for ranks below the confidence threshold. Previously, `...-(asv_header)` was the standard behavior. 
- **`feature-table.tsv` output** from `savont asv`: QIIME2-compatible feature table (TSV format) written alongside `final_asvs.fasta`. Import with `biom convert` and `qiime tools import --type 'FeatureTable[Frequency]'`.


## [0.3.2] - 2025-1-10

### Added

- Detects cutadapt "rc" flag in fastq file and appropriately handles reverse complements.
- Added `--use-blockmers` flag to enable experimental blockmer-based polymorphic marker clustering
- Slightly tweaked consensus generation algorithm. Not too much of a change
- Fixed bugs with detecting chimeras. Should yield much better results for super high depth stuff. 
- Much better logging.  
- Added presets for operon processing. 

## [0.2.0] - 2025-12-29

### Added
- Added `--min-read-length` and `--max-read-length` parameters for flexible read length filtering
- Added `--posterior-threshold-ln` parameter for consensus quality control (default: 30.0)
- Added `--max-iterations-recluster` parameter to control reclustering iterations (default: 10)

### Changed
- **Significantly improved chimera detection algorithm**: Enhanced depth-aware, alignment-based detection
- **Major performance improvements**: Optimized runtime across all clustering steps

### Removed
- Removed `--not-full-16s` flag 


## [0.1.0] - 2024-12-XX

### Added
- Initial release of savont

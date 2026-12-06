use clap::Parser;
use flexi_logger::style;
use flexi_logger::{DeferredNow, Duplicate, FileSpec, Record};
use fxhash::FxHashSet;
use savont::alignment;
use savont::asv_cluster;
use savont::chimera;
use savont::classify;
use savont::cli;
use savont::constants::*;
use savont::databases;
use savont::download;
use savont::kmer_comp;
use savont::merge;
use savont::seeding;
use savont::seq_parse;
use savont::sintax;
use savont::types;
use savont::types::decode_kmer48;
use savont::types::ConsensusSequence;
use savont::utils::*;
use std::path::Path;
use std::path::PathBuf;
use std::time::Instant;
use sysinfo::System;

fn main() {
    let args = cli::Cli::parse();

    match &args.command {
        cli::Commands::Cluster(cluster_args) => {
            run_cluster(cluster_args, &args);
        }
        cli::Commands::Classify(classify_args) => {
            run_classify(classify_args, &args);
        }
        cli::Commands::Download(download_args) => {
            run_download(download_args, &args);
        }
        cli::Commands::Sintax(sintax_args) => {
            run_sintax(sintax_args, &args);
        }
        cli::Commands::Export(export_args) => {
            run_export(export_args, &args);
        }
    }
}

fn run_cluster(args: &cli::ClusterArgs, cli_args: &cli::Cli) {
    let mut args = args.clone();
    let output_dir = initialize_setup_cluster(&mut args, cli_args);

    let time_start = Instant::now();

    // Create temp directory for intermediate files
    let temp_dir = output_dir.join("temp");
    std::fs::create_dir_all(&temp_dir).expect("Failed to create temp directory");
    log::info!(
        "Created temp directory for intermediate files: {}",
        temp_dir.display()
    );

    log::info!("=== SAVONT STARTED: Generating ASVs ===");
    log::info!("=== STAGE 1: Processing k-mers and polymorphic markers ===");

    // Step 1: Process k-mers, count k-mers, and get SNPmers
    let (mut kmer_info, mut blockmer_info) = get_kmers_and_snpmers(&args, &temp_dir);
    log_memory_usage(true, "STAGE 1 DONE: Obtained SNPmers");
    log::info!("Using blockmers: {}", args.use_blockmers);

    // Step 1.5: Get twin reads from SNPmers
    let (twin_reads, detected_low_poly) = get_twin_reads_from_kmer_info(
        &mut kmer_info,
        &mut blockmer_info,
        &args,
        &temp_dir,
        &temp_dir.join("binary_temp"),
    );
    if detected_low_poly && !args.low_polymorphism {
        log::warn!("Auto-enabling --low-polymorphism: >75% of reads have no SNPmers. SNPmer clustering and index will be skipped.");
        args.low_polymorphism = true;
    }
    log_memory_usage(true, "STAGE 1.5 DONE: Loaded twin reads");
    let args = args; // make immutable after setup

    log::info!("=== STAGE 2: Clustering reads by k-mers ===");
    let clusters = asv_cluster::cluster_reads_by_kmers(&twin_reads, &args, &temp_dir);
    log_memory_usage(true, "STAGE 2 DONE: Clustered reads by k-mers");

    log::info!("=== STAGE 3: Secondary clustering of reads by polymorphic markers ===");
    let clusters = asv_cluster::cluster_reads_by_snpmers(&twin_reads, &clusters, &args, &temp_dir);
    log_memory_usage(true, "STAGE 3 DONE: Clustered reads by polymorphic markers");

    log::info!("=== STAGE 4: Generating consensus sequences and analyzing pileupes ===");
    let mut consensuses = alignment::align_and_consensus(&twin_reads, clusters, &args, &temp_dir);

    // Keep the pileup batch sizes so compact observations lower peak memory.
    let batches = alignment::plan_pileup_batches(&consensuses, &args);
    log::info!(
        "Generating pileups for {} clusters in {} batch(es)",
        consensuses.len(),
        batches.len()
    );

    // Pass 1: error rates only need the deepest 10% of clusters, so build just those,
    // under the same memory budget as pass 2 (the counts are summed batch by batch).
    let top_indices = alignment::top_cluster_indices(&consensuses, 0.1);
    let mut quality_stats = alignment::QualityStats::default();
    for batch in alignment::plan_pileup_batches_for(&consensuses, &top_indices, &args) {
        let top_pileups =
            alignment::generate_consensus_pileups(&twin_reads, &mut consensuses, &args, &batch);
        alignment::accumulate_quality_stats(&mut quality_stats, &top_pileups);
    }
    let quality_error_map =
        alignment::estimate_quality_error_rates(quality_stats, top_indices.len());

    // Pass 2: analyze every cluster, one batch at a time. Regenerating the top 10% is
    // safe — pileup contents depend only on the consensus sequence and its reads.
    for batch in &batches {
        let batch_pileups =
            alignment::generate_consensus_pileups(&twin_reads, &mut consensuses, &args, batch);
        alignment::analyze_pileup_consensuses(
            batch_pileups,
            batch,
            &mut consensuses,
            &quality_error_map,
            &args,
        );
    }

    let mut low_qual_consensus = alignment::collect_low_quality_consensuses(
        &mut consensuses,
        &twin_reads,
        &args,
        &temp_dir,
    );
    log_memory_usage(
        true,
        "STAGE 4 DONE: Analyzed pileups and estimated consensus qualities",
    );

    // Decompress HPC sequences before merging and chimera detection
    for consensus in &mut consensuses {
        consensus.decompress();
    }

    // Decompress low quality consensus sequences as well
    for consensus in &mut low_qual_consensus {
        consensus.decompress();
    }

    alignment::write_consensus_fasta(
        &low_qual_consensus,
        &temp_dir.join("low_quality_consensus_sequences.fasta"),
        "lowqual",
    )
    .expect("Failed to write low_quality_consensus_sequences.fasta");

    // Merge similar consensus sequences based on alignment and depth (using decompressed sequences)
    // This also merges low quality consensuses into high quality ones
    log::info!("=== STAGE 5: Merging similar consensus sequences ===");
    let mut consensuses = alignment::merge_similar_consensuses(
        &twin_reads,
        consensuses,
        low_qual_consensus,
        &args,
        &temp_dir,
    );
    log_memory_usage(true, "STAGE 5 DONE: Merged similar consensus sequences");

    // Detect and filter chimeric consensus sequences
    if args.skip_chimera_detection {
        log::info!("Skipping chimera detection as per user request.");
        return;
    }

    log::info!("=== STAGE 6: Detecting and filtering chimeric consensus sequences ===");
    let chimeras = chimera::detect_chimeras(&mut consensuses, &args);
    let mut consensuses = chimera::filter_chimeras(consensuses, &chimeras);
    log_memory_usage(true, "STAGE 6 DONE: Filtered chimeric consensus sequences");

    log::info!(
        "=== Final consensus count after chimera filtering: {} ===",
        consensuses.len()
    );

    // Check for within-ASV heterogeneity
    // if args.phase_heterogeneous {
    //     log::info!("Checking for heterogeneous ASVs to phase...");
    //     alignment::check_asv_heterogeneity(&twin_reads, &mut consensuses, &args);
    // }

    // Refine ASV depths using EM algorithm on read-level mappings
    log::info!("=== STAGE 7: Refining ASV depths with alignments and EM algorithm ===");
    // In pooled mode, keep each read's Stage 7 result so Stage 7b can reuse it.
    let per_sample_quantification = args.pooled_samples && args.input_files.len() > 1;
    let stage7_hits = alignment::refine_asv_depths_with_em(
        &twin_reads,
        &mut consensuses,
        &kmer_info,
        &args,
        &temp_dir,
        per_sample_quantification,
    );
    consensuses.sort_by(|a, b| {
        b.depth
            .cmp(&a.depth)
            .then_with(|| a.sequence.cmp(&b.sequence))
            .then_with(|| a.id.cmp(&b.id))
    });
    // Build debug_id → final_asv_index before id reassignment.
    // Used to translate read_to_asv_mappings.tsv debug_ids into final_asv_N labels.
    let debug_to_final: std::collections::HashMap<usize, usize> = consensuses
        .iter()
        .enumerate()
        .map(|(i, c)| (c.id, i))
        .collect();
    // Rewrite the EM FASTA in the new sorted order so Stage 7b's asv_idx aligns with consensuses[].
    // The FASTA was written inside refine_asv_depths_with_em before this sort, so without this
    // rewrite, compute_per_sample_depths would assign per-sample counts to the wrong ASVs.
    alignment::write_consensus_fasta(
        &consensuses,
        &temp_dir.join("final_asvs_for_em.fasta"),
        "em_refinement",
    )
    .expect("Failed to rewrite sorted EM FASTA for Stage 7b");
    log_memory_usage(true, "STAGE 7 DONE: Refined ASV depths with EM algorithm");

    log::info!(
        "Final consensus count after EM refinement: {}",
        consensuses.len()
    );

    // Write final consensus sequences after EM refinement
    let output_dir = std::path::PathBuf::from(&args.output_dir);
    let final_fasta = output_dir.join(ASV_FILE);

    // Per-sample quantification (--pooled-samples)
    let sample_names_owned: Vec<String> = args
        .input_files
        .iter()
        .map(|f| {
            Path::new(f)
                .file_stem()
                .and_then(|s| s.to_str())
                .unwrap_or("sample")
                .to_string()
        })
        .collect();
    if per_sample_quantification {
        log::info!(
            "=== STAGE 7b: Per-sample quantification for {} samples ===",
            args.input_files.len()
        );
        let n_samples = args.input_files.len();
        let asv_fasta_for_per_sample = temp_dir.join("final_asvs_for_em.fasta");
        let per_sample = alignment::compute_per_sample_depths(
            &twin_reads,
            n_samples,
            &consensuses,
            &kmer_info,
            &args,
            &asv_fasta_for_per_sample,
            stage7_hits.as_ref(),
        );
        for (i, c) in consensuses.iter_mut().enumerate() {
            c.per_sample_depths = per_sample[i].clone();
        }
        log::info!("Per-sample quantification complete");
    }

    alignment::write_consensus_fasta(&consensuses, &final_fasta, "final")
        .expect(format!("Failed to write {}", ASV_FILE).as_str());
    log::info!(
        "Wrote {} final consensus sequences to {}",
        consensuses.len(),
        ASV_FILE
    );

    // Write QIIME2-compatible feature table
    let sample_name_refs: Vec<&str> = sample_names_owned.iter().map(|s| s.as_str()).collect();
    let feature_table_sample_names: &[&str] = if args.pooled_samples && args.input_files.len() > 1 {
        &sample_name_refs
    } else {
        &sample_name_refs[..1]
    };
    let feature_table = output_dir.join("feature-table.tsv");
    write_feature_table(&consensuses, &feature_table, feature_table_sample_names)
        .expect("Failed to write feature-table.tsv");
    log::info!("Wrote feature-table.tsv (QIIME2-compatible)");

    if log::log_enabled!(log::Level::Trace) {
        debug_consensus_twin_read(&kmer_info, &consensuses, &args);
    }

    // Write cluster information to temp (internal file, not user-facing)
    let final_clusters = temp_dir.join("final_clusters.tsv");

    // Change ids to the order to match up with the final asvs
    consensuses
        .iter_mut()
        .enumerate()
        .for_each(|(i, c)| c.id = i);

    alignment::write_clusters_tsv(&consensuses, &twin_reads, &final_clusters, "final")
        .expect("Failed to write final_clusters.tsv");

    // Write user-facing read → ASV assignments with clean final_asv_N naming
    let assignments_path = output_dir.join("final_assignments.tsv");
    alignment::write_final_assignments(
        &twin_reads,
        &consensuses,
        &temp_dir.join("read_to_asv_mappings.tsv"),
        &debug_to_final,
        &assignments_path,
    )
    .expect("Failed to write final_assignments.tsv");

    log::info!(
        "=== SAVONT COMPLETED SUCCESSFULLY in {:?} SECONDS ===",
        time_start.elapsed().as_secs()
    );
}

fn run_classify(args: &cli::ClassifyArgs, cli_args: &cli::Cli) {
    let _output_dir = initialize_setup_classify(args, cli_args);

    log::info!("Starting classification...");
    let db_path = Path::new(&args.db);
    let db = databases::load_database(db_path).unwrap_or_else(|e| {
        log::error!("{}", e);
        std::process::exit(1);
    });

    classify::classify(args, &db);
}

fn run_sintax(args: &cli::SintaxArgs, cli_args: &cli::Cli) {
    let output_dir = if let Some(ref dir) = args.output_dir {
        Path::new(dir).to_path_buf()
    } else {
        Path::new(&args.input_dir).to_path_buf()
    };

    if !output_dir.exists() {
        std::fs::create_dir_all(&output_dir).expect("Could not create output directory");
    }

    let log_spec = format!("{},skani=info", cli_args.log_level_filter().to_string());
    let filespec = FileSpec::default()
        .directory(&output_dir)
        .basename("savont_sintax");
    let _logger_handle = flexi_logger::Logger::try_with_str(log_spec)
        .expect("Something went wrong with logging")
        .log_to_file(filespec)
        .duplicate_to_stderr(Duplicate::Info)
        .format(my_own_format_colored)
        .format_for_files(my_own_format)
        .start()
        .expect("Something went wrong with creating log file");

    let command_args: Vec<String> = std::env::args().collect();
    log::info!("COMMAND: {}", command_args.join(" "));
    log::info!("VERSION: {}", env!("CARGO_PKG_VERSION"));

    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .stack_size(16 * 1024 * 1024)
        .build_global()
        .unwrap();

    let db_path = Path::new(&args.db);
    let db = databases::load_database(db_path).unwrap_or_else(|e| {
        log::error!("{}", e);
        std::process::exit(1);
    });

    sintax::sintax(args, &db);
}

fn run_export(args: &cli::ExportArgs, cli_args: &cli::Cli) {
    let output_dir = Path::new(&args.output_dir);
    if !output_dir.exists() {
        std::fs::create_dir_all(output_dir).expect("Could not create output directory");
    }

    let log_spec = format!("{}", cli_args.log_level_filter().to_string());
    let filespec = FileSpec::default()
        .directory(output_dir)
        .basename("savont_export");
    let _logger_handle = flexi_logger::Logger::try_with_str(log_spec)
        .expect("Something went wrong with logging")
        .log_to_file(filespec)
        .duplicate_to_stderr(Duplicate::Info)
        .format(my_own_format_colored)
        .format_for_files(my_own_format)
        .start()
        .expect("Something went wrong with creating log file");

    let command_args: Vec<String> = std::env::args().collect();
    log::info!("COMMAND: {}", command_args.join(" "));
    log::info!("VERSION: {}", env!("CARGO_PKG_VERSION"));

    merge::export(args);
}

fn run_download(args: &cli::DownloadArgs, cli_args: &cli::Cli) {
    // Initialize simple console logger for download command
    let log_spec = format!("{}", cli_args.log_level_filter().to_string());
    let _logger_handle = flexi_logger::Logger::try_with_str(log_spec)
        .expect("Something went wrong with logging")
        .duplicate_to_stderr(flexi_logger::Duplicate::All)
        .format(my_own_format_colored)
        .start()
        .expect("Something went wrong with creating logger");

    log::info!("Starting database download...");

    download::download(&args);

    log::info!("Download complete!");
}

fn initialize_setup_classify(args: &cli::ClassifyArgs, cli_args: &cli::Cli) -> PathBuf {
    let output_dir = if let Some(dir) = args.output_dir.as_ref() {
        Path::new(dir)
    } else {
        Path::new(&args.input_dir)
    };

    if !output_dir.exists() {
        std::fs::create_dir_all(output_dir).expect("Could not create output directory. Exiting.");
    } else {
        if !output_dir.is_dir() {
            eprintln!(
                "ERROR [savont] Output directory specified by `-o` exists and is not a directory."
            );
            std::process::exit(1);
        }
    }

    // Initialize logger
    let log_spec = format!("{},skani=info", cli_args.log_level_filter().to_string());
    let filespec = FileSpec::default()
        .directory(output_dir)
        .basename("savont_classify");
    let _logger_handle = flexi_logger::Logger::try_with_str(log_spec)
        .expect("Something went wrong with logging")
        .log_to_file(filespec)
        .duplicate_to_stderr(Duplicate::Info)
        .format(my_own_format_colored)
        .format_for_files(my_own_format)
        .start()
        .expect("Something went wrong with creating log file");

    let command_args: Vec<String> = std::env::args().collect();
    log::info!("COMMAND: {}", command_args.join(" "));
    log::info!("VERSION: {}", env!("CARGO_PKG_VERSION"));

    // Initialize thread pool
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .stack_size(16 * 1024 * 1024)
        .build_global()
        .unwrap();

    output_dir.to_path_buf()
}

fn my_own_format_colored(
    w: &mut dyn std::io::Write,
    now: &mut DeferredNow,
    record: &Record,
) -> Result<(), std::io::Error> {
    let mut paintlevel = record.level();
    if paintlevel == log::Level::Info {
        paintlevel = log::Level::Debug;
    }
    write!(
        w,
        "({}) {} [{}] {}",
        now.format(TS_DASHES_BLANK_COLONS_DOT_BLANK),
        style(paintlevel).paint(record.level().to_string()),
        record.module_path().unwrap_or(""),
        &record.args()
    )
}

fn my_own_format(
    w: &mut dyn std::io::Write,
    now: &mut DeferredNow,
    record: &Record,
) -> Result<(), std::io::Error> {
    write!(
        w,
        "({}) {} [{}] {}",
        now.format(TS_DASHES_BLANK_COLONS_DOT_BLANK),
        record.level(),
        record.module_path().unwrap_or(""),
        &record.args()
    )
}

fn write_feature_table(
    consensuses: &[types::ConsensusSequence],
    path: &Path,
    sample_names: &[&str],
) -> std::io::Result<()> {
    use std::io::Write;
    let mut f = std::fs::File::create(path)?;
    writeln!(f, "#OTU ID\t{}", sample_names.join("\t"))?;
    for (i, c) in consensuses.iter().enumerate() {
        if c.per_sample_depths.is_empty() {
            let depth = c.depth + c.appended_depth;
            writeln!(f, "final_asv_{}_depth_{}\t{}", i, depth, depth)?;
        } else {
            let depth_str: Vec<String> =
                c.per_sample_depths.iter().map(|d| d.to_string()).collect();
            let otu_id = format!("final_asv_{}_depth_{}", i, depth_str.join("-"));
            writeln!(f, "{}\t{}", otu_id, depth_str.join("\t"))?;
        }
    }
    Ok(())
}

fn initialize_setup_cluster(args: &mut cli::ClusterArgs, cli_args: &cli::Cli) -> PathBuf {
    if args.markdown_help {
        let markdown_options = clap_markdown::MarkdownOptions::default();
        markdown_options.show_table_of_contents(true);
        clap_markdown::print_help_markdown::<cli::Cli>();
        std::process::exit(0);
    }

    for file in &args.input_files {
        if !Path::new(file).exists() && file != MAGIC_EXIST_STRING {
            eprintln!(
                "ERROR [savont] Input file {} does not exist. Exiting.",
                file
            );
            std::process::exit(1);
        }
    }

    let output_dir = Path::new(args.output_dir.as_str());

    if !output_dir.exists() {
        std::fs::create_dir_all(output_dir).expect("Could not create output directory. Exiting.");
    } else {
        if !output_dir.is_dir() {
            eprintln!(
                "ERROR [savont] Output directory specified by `-o` exists and is not a directory."
            );
            std::process::exit(1);
        }
    }

    // Initialize logger with CLI-specified level
    let log_spec = format!("{},skani=info", cli_args.log_level_filter().to_string());
    let filespec = FileSpec::default().directory(output_dir).basename("savont");
    let _logger_handle = flexi_logger::Logger::try_with_str(log_spec)
        .expect("Something went wrong with logging")
        .log_to_file(filespec) // write logs to file
        .duplicate_to_stderr(Duplicate::Info) // print warnings and errors also to the console
        .format(my_own_format_colored) // use a simple colored format
        .format_for_files(my_own_format)
        .start()
        .expect("Something went wrong with creating log file");

    let command_args: Vec<String> = std::env::args().collect();
    log::info!("COMMAND: {}", command_args.join(" "));
    log::info!("VERSION: {}", env!("CARGO_PKG_VERSION"));
    log::info!(
        "SYSTEM NAME: {}",
        System::name().unwrap_or(format!("Unknown"))
    );
    log::info!(
        "SYSTEM HOST NAME: {}",
        System::host_name().unwrap_or(format!("Unknown"))
    );
    //log::debug!("BINARY BUILD DATE: {}",  built_info::BUILT_TIME_UTC);
    // The built info is available in the `built` module

    // Validate k-mer size
    if args.kmer_size % 2 == 0 {
        log::error!("K-mer size must be odd");
        std::process::exit(1);
    }

    // Inputs with no reads, e.g. a sample that upstream QC removed entirely. In pooled mode
    // they stay in the outputs as samples with zero counts.
    if args.input_files != [MAGIC_EXIST_STRING] {
        let empty: Vec<&String> = args
            .input_files
            .iter()
            .filter(|file| seq_parse::open_reads(file).is_none())
            .collect();
        if empty.len() == args.input_files.len() {
            log::error!("None of the input files contain reads. Exiting.");
            std::process::exit(1);
        }
        for file in empty {
            if args.pooled_samples {
                log::warn!("Input file {} contains no reads; its sample will have zero counts.", file);
            } else {
                log::warn!("Input file {} contains no reads; skipping it.", file);
            }
        }
    }

    // Preset matching
    if args.rrna_operon {
        log::info!("=== PRESET: Using rRNA operon preset. Adjusting parameters... ===");
        args.min_read_length = 3500;
        args.max_read_length = 5000;
    }

    if args.hifi {
        log::info!("=== PRESET: Using PacBio HiFi preset. Adjusting parameters... ===");
        args.min_cluster_size = 4;
    }

    // Initialize thread pool, bigger stack size because sorting k-mers fails otherwise...
    rayon::ThreadPoolBuilder::new()
        .num_threads(args.threads)
        .stack_size(16 * 1024 * 1024)
        .build_global()
        .unwrap();

    return output_dir.to_path_buf();
}

fn get_kmers_and_snpmers(
    args: &cli::ClusterArgs,
    output_dir: &PathBuf,
) -> (types::KmerGlobalInfo, types::BlockmerGlobalInfo) {
    let saved_input = args.input_files == [MAGIC_EXIST_STRING];

    let binary_temp_dir = output_dir.join("binary_temp");
    let snpmer_info_path = binary_temp_dir.join("snpmer_info.bin");

    let kmer_info;
    let blockmer_info;
    if saved_input {
        if !snpmer_info_path.exists() {
            log::error!("No input files provided. See --help for usage.");
            std::process::exit(1);
        }
    }

    let start = Instant::now();
    let (big_snpmer_map, big_blockmer_map) =
        seq_parse::read_to_split_kmers(args.kmer_size, args.blockmer_length, args.threads, &args);
    log::info!(
        "Time elapsed in for counting k-mers is: {:?}",
        start.elapsed()
    );

    let start = Instant::now();
    if args.use_blockmers {
        blockmer_info = kmer_comp::get_blockmers_inplace_sort(
            big_blockmer_map,
            &big_snpmer_map,
            args.kmer_size,
            args.blockmer_length,
            &args,
        );
        log::info!(
            "Time elapsed in for parsing blockmers is: {:?}",
            start.elapsed()
        );
    } else {
        blockmer_info = types::BlockmerGlobalInfo::default();
    }

    //kmer_info = kmer_comp::get_snpmers(big_snpmer_map, args.kmer_size, &args);
    kmer_info = kmer_comp::get_snpmers_inplace_sort(big_snpmer_map, args.kmer_size, &args);
    log::info!(
        "Time elapsed in for parsing snpmers is: {:?}",
        start.elapsed()
    );

    return (kmer_info, blockmer_info);
}

fn get_twin_reads_from_kmer_info(
    kmer_info: &mut types::KmerGlobalInfo,
    blockmer_info: &mut types::BlockmerGlobalInfo,
    args: &cli::ClusterArgs,
    _output_dir: &PathBuf,
    _cleaning_temp_dir: &PathBuf,
) -> (Vec<types::TwinRead>, bool) {
    log::info!("Getting reads...");
    let mut twin_reads_raw = kmer_comp::twin_reads_from_snpmers(kmer_info, blockmer_info, &args);
    twin_reads_raw.sort_by(|a, b| {
        b.est_id
            .unwrap_or(100.0)
            .partial_cmp(&a.est_id.unwrap_or(100.0))
            .unwrap()
    });
    let num_reads_without_snpmers = twin_reads_raw
        .iter()
        .filter(|tr| tr.snpmer_count() == 0)
        .count();
    if twin_reads_raw.is_empty() {
        log::warn!(
            "No reads passed length and quality filtering (--min-read-length {}, --max-read-length {}, --quality-value-cutoff {}); no ASVs will be produced.",
            args.min_read_length,
            args.max_read_length,
            args.quality_value_cutoff
        );
    }
    let fraction_without =
        num_reads_without_snpmers as f64 / twin_reads_raw.len().max(1) as f64;
    log::info!(
        "Total reads: {}, Reads without SNPmers: {} ({:.2}%)",
        twin_reads_raw.len(),
        num_reads_without_snpmers,
        fraction_without * 100.0
    );
    let auto_low_poly = fraction_without > 0.75;
    if fraction_without > 0.10 {
        log::warn!("High fraction of reads without SNPmers: {:.2}%. This may indicate low polymorphism in the sample. SAVONT MAY FAIL!", fraction_without * 100.0);
    }
    (twin_reads_raw, auto_low_poly)
}

fn debug_consensus_twin_read(
    kmer_info: &types::KmerGlobalInfo,
    consensuses: &[ConsensusSequence],
    args: &cli::ClusterArgs,
) {
    use std::collections::HashSet;
    let mut snpmer_set = HashSet::default();
    for snpmer_i in kmer_info.snpmer_info.iter() {
        let k = snpmer_i.k as usize;
        let snpmer1 = snpmer_i.split_kmer as u64 | ((snpmer_i.mid_bases[0] as u64) << (k - 1));
        let snpmer2 = snpmer_i.split_kmer as u64 | ((snpmer_i.mid_bases[1] as u64) << (k - 1));
        snpmer_set.insert(snpmer1);
        snpmer_set.insert(snpmer2);
    }

    for (i, consensus) in consensuses.iter().enumerate() {
        log::trace!(
            "Consensus ID: {}, Index {}, Depth: {}, Length: {}",
            consensus.id,
            i,
            consensus.depth,
            consensus.decompressed_sequence.as_ref().unwrap_or(&Vec::new()).len()
        );
        let tr_rep = seeding::get_twin_read_syncmer(
            consensus.decompressed_sequence.as_ref().unwrap_or(&Vec::new()).clone(),
            None,
            args.kmer_size,
            args.c,
            args.blockmer_length,
            &snpmer_set,
            &FxHashSet::default(),
            String::new(),
            args.minimum_base_quality,
        )
        .unwrap();
        let snpmers = tr_rep
            .snpmers_vec()
            .into_iter()
            .map(|(pos, kmer48)| (pos, decode_kmer48(kmer48, args.kmer_size as u8)))
            .collect::<Vec<_>>();
        log::trace!("SNPmer bases are: {:?}", snpmers);
    }
}

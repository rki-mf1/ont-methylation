include { bam2fastq; zipfastq; minimap2 } from '../modules/map_index_bam.nf'
include { modkit_pileup; compress_index_modkit_bed } from '../modules/modkit.nf'
include { verify_same_reference; reclassify_coverage; compress_index_reclassified;
          dmr_pair; filter_dmr; volcano_plot; annotate_dmr; combine_dmr_results;
          discover_motifs; rank_dmr_genes; dmr_qc_check } from '../modules/dmr.nf'

// builds the all-vs-one pairing (every non-reference sample vs the reference) for one
// coverage mode's set of samples. "venn_label" is just the non-reference sample's own id --
// under all-vs-one every sample maps to exactly one comparison, so the overlap/Venn step can
// unambiguously name each circle after the sample itself ("does X differ from the reference").
def buildPairs(samples) {
    samples = samples.sort { it[0] }
    def n = samples.size()
    if (n < 2) {
        error "❌ --flow dmr needs at least 2 samples, found ${n}"
    }
    def ids = samples.collect { it[0] }
    def dupes = ids.findAll { ids.count(it) > 1 }.unique()
    if (dupes) {
        error "❌ Duplicate sample id(s) among --flow dmr inputs: ${dupes.join(', ')}. " +
              "This happens if multiple input files share the same basename (e.g. globbing " +
              "'results/*/modkit_pileup_output.bed.gz', which is identical per sample) -- use --list with an explicit sample_id,path CSV instead."
    }
    def ref_id = params.dmr_reference_sample ?: ids[0]
    def ref_sample = samples.find { it[0] == ref_id }
    if (!ref_sample) {
        error "❌ --dmr_reference_sample '${ref_id}' not found among input samples (${ids.join(', ')})"
    }
    def pairs = []
    samples.findAll { it[0] != ref_id }.each { s -> pairs << [ref_sample, s, s[0].toString()] }
    log.info "\033[0;33mDMR: ${n} samples, comparing all against reference '${ref_id}' -> ${pairs.size()} comparison(s)\033[0m"
    pairs
}

workflow DMR_FLOW {
    take:
        sample_input_ch   // tuple(sample_id, path) -- a BAM or an already-compressed pileup bed.gz, depending on input_is_bam
        fasta_ch          // value channel: the single reference every sample must share
        input_is_bam      // boolean

    main:
        if (input_is_bam) {
            fastq_files = bam2fastq(sample_input_ch)
            zipfastq(fastq_files)
            fastq_ref_pairs = fastq_files.combine(fasta_ch)
            mapped_bams = minimap2(fastq_ref_pairs)
            pileup_ch = modkit_pileup(mapped_bams)
            bed_gz_ch = compress_index_modkit_bed(pileup_ch)
                .map { unit_id, sample_id, bed_gz, bed_gz_tbi -> tuple(sample_id, bed_gz, bed_gz_tbi) }
            qc_bam_ch = mapped_bams.map { sample_id, bam, bai, reference -> tuple(sample_id, bam, bai) }
        } else {
            bed_with_tbi_ch = sample_input_ch.map { sample_id, bed_gz ->
                def tbi = file("${bed_gz}.tbi")
                if (!tbi.exists()) {
                    error "❌ Missing tabix index for ${bed_gz} (expected ${bed_gz}.tbi next to it). bgzip + tabix your pileup beds before using --flow dmr with --modkit_bed."
                }
                tuple(sample_id, bed_gz, tbi)
            }
            // already-compressed input skips mapping entirely, so we can't be sure every
            // sample was actually pileup'd against the same reference -- check contig names.
            bed_gz_ch = verify_same_reference(bed_with_tbi_ch.combine(fasta_ch))

            if (params.dmr_bam_list) {
                qc_bam_ch = Channel.fromPath(params.dmr_bam_list, checkIfExists: true)
                    .splitCsv()
                    .map { row ->
                        def bam = file(row[1], checkIfExists: true)
                        def bai = file("${row[1]}.bai")
                        if (!bai.exists()) {
                            error "❌ Missing index for ${bam} (expected ${bam}.bai). Run samtools index first."
                        }
                        tuple(row[0], bam, bai)
                    }
            } else {
                println "\033[0;33mNote: --dmr_bam_list not provided -- DMR sites will not be checked for variants and basecalling-error hotspots.\033[0m"
                qc_bam_ch = Channel.empty()
            }
        }

        // "valid" coverage mode = modkit's own native behavior (confidently-classified
        // reads only). "strict" = reclassify ambiguous reads as unmodified first, so modkit's
        // statistics get computed against total coverage instead -- a stricter subset of the
        // valid-mode hits, see TODO_dmr_reimplementation.md. Strict only runs with --dmr_strict;
        // only "valid" feeds de novo motif discovery (see below).
        modifications_ch = Channel.fromList(params.dmr_modifications.split(",").collect { it.trim() })

        // DSL2 forbids calling the same process twice in one workflow scope, so rather than
        // running dmr_pair/filter_dmr/... once per coverage mode, tag every sample with its
        // mode up front and run each process exactly once over the merged stream -- the mode
        // just rides along as a value in the tuple and fans back out into separate
        // publishDir/filenames naturally (see modules/dmr.nf).
        bed_gz_tagged_ch = bed_gz_ch.map { sample_id, bed_gz, tbi -> tuple("valid", sample_id, bed_gz, tbi) }

        if (params.dmr_strict) {
            bed_gz_strict_ch = compress_index_reclassified(reclassify_coverage(bed_gz_ch))
            bed_gz_tagged_ch = bed_gz_tagged_ch
                .mix(bed_gz_strict_ch.map { sample_id, bed_gz, tbi -> tuple("strict", sample_id, bed_gz, tbi) })
        }

        pairs_ch = bed_gz_tagged_ch
            .map { mode, sample_id, bed_gz, tbi -> tuple(mode, [sample_id, bed_gz, tbi]) }
            .groupTuple(by: 0)
            .flatMap { mode, samples -> buildPairs(samples).collect { pair -> tuple(mode, pair[0], pair[1], pair[2]) } }
            .map { mode, a, b, venn_label -> tuple(a[0], a[1], a[2], b[0], b[1], b[2], venn_label, mode) }

        dmr_raw_ch = dmr_pair(
            pairs_ch.combine(modifications_ch)
                .map { sample_a, bed_a, tbi_a, sample_b, bed_b, tbi_b, venn_label, mode, modification ->
                    tuple(sample_a, bed_a, tbi_a, sample_b, bed_b, tbi_b, venn_label, modification, mode) }
                .combine(fasta_ch)
        )
        dmr_filtered_ch = filter_dmr(dmr_raw_ch).dmr

        volcano_plot(dmr_filtered_ch)

        // combine_dmr_results needs gene names in its overlap summary (so "sites shared
        // between samples" can show *which* genes they're in, not just coordinates) --
        // feed it the gene-annotated table when one exists, the bare filtered one otherwise
        def combine_source_ch

        if (!params.gff3) {
            println "\033[0;33mNote: --gff3 not provided -- DMR sites will not be annotated with gene names, de novo motif discovery and gene ranking (which both need that step's output) will be skipped.\033[0m"
            combine_source_ch = dmr_filtered_ch
                .map { sample_a, sample_b, modification, venn_label, coverage_mode, raw_bed, filtered_tsv -> tuple(modification, coverage_mode, venn_label, filtered_tsv) }
            qc_source_ch = dmr_filtered_ch
                .map { sample_a, sample_b, modification, venn_label, coverage_mode, raw_bed, filtered_tsv -> tuple(sample_a, sample_b, modification, coverage_mode, filtered_tsv) }
        } else {
            gff3_ch = Channel.value(file(params.gff3, checkIfExists: true))
            annotated_ch = annotate_dmr(dmr_filtered_ch.combine(fasta_ch).combine(gff3_ch)).annotated

            // de novo motif discovery is off by default -- it's an exploratory step, and see
            // TODO_dmr_reimplementation.md for why streme was replaced by detect_motifs.py.
            //
            // It runs on BOTH coverage modes when enabled. It used to be restricted to
            // "valid" on the grounds that "strict" is a subset carrying no extra information,
            // but that is wrong in the one way that matters here: the motif table's
            // pct_total is a purity measure, and on "valid" it is diluted by false-positive
            // calls that "strict" removes. Measured on an isogenic WT/dam-dcm/WGA set, the
            // GATC share of 6mA DMR sites reads 94.6% on valid and 99.5% on strict -- the
            // 5% gap being neighbour-effect calls a few bp from a Dcm site, not a second
            // motif. Reporting both tells you how much of the site list is motif-explained
            // under each definition of coverage, which is exactly the question pct_total is
            // there to answer.
            if (params.dmr_discover_motifs) {
                motif_input_ch = annotated_ch
                    .map { sample_a, sample_b, modification, venn_label, coverage_mode, annotated_tsv, meme_fasta -> tuple(sample_a, sample_b, modification, coverage_mode, meme_fasta) }

                discover_motifs(motif_input_ch)
            }

            // gene ranking runs per coverage mode, so you can compare the "strict" ranking
            // against the full "valid" one the same way we did by hand earlier.
            gene_rank_input_ch = annotated_ch
                .map { sample_a, sample_b, modification, venn_label, coverage_mode, annotated_tsv, meme_fasta -> tuple(coverage_mode, annotated_tsv) }
                .groupTuple(by: 0)

            rank_dmr_genes(gene_rank_input_ch)

            combine_source_ch = annotated_ch
                .map { sample_a, sample_b, modification, venn_label, coverage_mode, annotated_tsv, meme_fasta -> tuple(modification, coverage_mode, venn_label, annotated_tsv) }
            qc_source_ch = annotated_ch
                .map { sample_a, sample_b, modification, venn_label, coverage_mode, annotated_tsv, meme_fasta -> tuple(sample_a, sample_b, modification, coverage_mode, annotated_tsv) }
        }

        // combine every pairwise comparison's sites (per modification and coverage mode)
        // into one long table plus a reproducibility/overlap check
        combine_input_ch = combine_source_ch
            .groupTuple(by: [0, 1])

        combine_dmr_results(combine_input_ch)

        qc_input_ch = qc_source_ch
            .combine(qc_bam_ch, by: 0)
            .map { sample_a, sample_b, modification, coverage_mode, sites_tsv, bam_a, bai_a -> tuple(sample_b, sample_a, modification, coverage_mode, sites_tsv, bam_a, bai_a) }
            .combine(qc_bam_ch, by: 0)
            .map { sample_b, sample_a, modification, coverage_mode, sites_tsv, bam_a, bai_a, bam_b, bai_b -> tuple(sample_a, sample_b, modification, coverage_mode, sites_tsv, bam_a, bai_a, bam_b, bai_b) }
            .combine(fasta_ch)

        dmr_qc_check(qc_input_ch).summary
            .collectFile(name: "dmr_qc_summary.tsv", keepHeader: true, skip: 1, sort: true,
                         storeDir: "${params.outdir}/dmr_analysis/dmr_sites/tables")
}

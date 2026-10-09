/*
* Collect read and peak metrics and generate replicated and consensus peaks
*/

include { MAKE_REPORT      } from '../../modules/local2/make_report'
include { MAKE_REPORT as MAKE_REPORT_COMB_IGG      } from '../../modules/local2/make_report'

workflow GENERATE_REPORT {
    take:
    ch_read_qc
    samplesheet
    ch_original_peak_qc
    ch_consensus_peak_qc
    ch_dp
    samplesheet_comb_igg
    ch_original_peak_qc_comb_igg
    ch_consensus_peak_qc_comb_igg
    ch_dp_comb_igg
    use_igg
    report_dir
    srcdir


    main:
    ch_versions = Channel.empty()

    if (!params.run_read_qc){
        ch_read_qc = file("${srcdir}/${params.cache_dir}/read_qc.rds").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/read_qc.rds", checkIfExists: true) : Channel.empty()
    }

    if ('individual' in use_igg){
        if (!params.run_peak_qc){
            ch_original_peak_qc = file("${srcdir}/${params.cache_dir}/individual_igg/original_peak_qc.rds").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/individual_igg/original_peak_qc.rds", checkIfExists: true) : Channel.empty()
            ch_consensus_peak_qc = file("${srcdir}/${params.cache_dir}/individual_igg/consensus_peak_qc.rds").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/individual_igg/consensus_peak_qc.rds", checkIfExists: true) : Channel.empty()

        }

        if (!params.run_differential_peaks){
            ch_dp = file("${srcdir}/${params.cache_dir}/individual_igg/differential_peaks/").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/individual_igg/differential_peaks/*", checkIfExists: true) : Channel.empty()
        }

        MAKE_REPORT(
                samplesheet,
                ch_read_qc,
                ch_original_peak_qc.ifEmpty([]),
                ch_consensus_peak_qc.ifEmpty([]),
                ch_dp.collect().ifEmpty([]),
                report_dir
        )
        ch_versions = MAKE_REPORT.out.versions
    }

    if ([ 'group', 'all', 'custom' ].any { it in use_igg }){
        if (!params.run_peak_qc){
            ch_original_peak_qc_comb_igg = file("${srcdir}/${params.cache_dir}/combined_igg/original_peak_qc.rds").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/combined_igg/original_peak_qc.rds", checkIfExists: true) : Channel.empty()
            ch_consensus_peak_qc_comb_igg = file("${srcdir}/${params.cache_dir}/combined_igg/consensus_peak_qc.rds").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/combined_igg/consensus_peak_qc.rds", checkIfExists: true) : Channel.empty()

        }

        if (!params.run_differential_peaks){
            ch_dp = file("${srcdir}/${params.cache_dir}/combined_igg/differential_peaks/").exists() ? Channel.fromPath("${srcdir}/${params.cache_dir}/combined_igg/differential_peaks/*", checkIfExists: true) : Channel.empty()
        }


        MAKE_REPORT_COMB_IGG(
                samplesheet_comb_igg,
                ch_read_qc,
                ch_original_peak_qc_comb_igg.ifEmpty([]),
                ch_consensus_peak_qc_comb_igg.ifEmpty([]),
                ch_dp_comb_igg.collect().ifEmpty([]),
                report_dir
        )
        ch_versions = MAKE_REPORT_COMB_IGG.out.versions
    }

    emit:
    versions = ch_versions
}

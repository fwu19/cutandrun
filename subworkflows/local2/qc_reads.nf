/*
* Collect read and peak metrics and generate replicated and consensus peaks
*/

include { FRAGMENT_LENGTHS           } from '../../modules/local2/fragment_lengths'
include { READ_METRICS              } from '../../modules/local2/read_metrics'

workflow QC_READS {
    take:
    samplesheet
    ch_multiqc_data
    ch_samtools_bam


    main:
    ch_read_qc = Channel.empty()
    ch_frag_lens = Channel.empty()
    ch_versions = Channel.empty()

    /*
    * Compute fragment length
    */

    FRAGMENT_LENGTHS(
        ch_samtools_bam
    )
    ch_frag_lens = FRAGMENT_LENGTHS.out.txt
    ch_versions = ch_versions.mix(FRAGMENT_LENGTHS.out.versions)
    // ch_frag_lens.view()
    // [ meta, path(txt) ]

    /*
    * Collect reads metrics from MultiQC data
    */

    READ_METRICS(
        samplesheet,
        ch_multiqc_data,
        ch_frag_lens.collect()
    )
    ch_read_qc = READ_METRICS.out.data
    ch_versions = ch_versions.mix(READ_METRICS.out.versions)
    //ch_read_metrics.view()
    // path(csv)


    emit:

    read_qc = ch_read_qc
    versions = ch_versions

}

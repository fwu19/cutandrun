/*
* Collect read and peak metrics and generate replicated and consensus peaks
*/

include { READS_IN_PEAK             } from '../../modules/local2/reads_in_peak'
include { ORIGINAL_PEAKS                } from '../../modules/local2/original_peaks'
include { ORIGINAL_PEAK_WIDTHS          } from '../../modules/local2/original_peak_widths'
include { RECALL_REFERENCE_PEAKS              } from '../../modules/local2/recall_reference_peaks'

workflow QC_PROCESS_CONTROLS {
    take:
    samplesheet
    genome
    ch_samtools_bam
    ch_peaks_all
    ch_peaks_final
    ch_hiconf_peaks

    main:
        ch_orig_csv = Channel.empty()
        ch_orig_widths = Channel.empty()
        ch_rip_csv = Channel.empty()
        ch_recall_csv = Channel.empty()
        ch_versions = Channel.empty()

        /*
        * Compute reads in peak
        */
        ch_peaks_final
            .join(ch_samtools_bam)
            .set{ch_peak_bam}

        READS_IN_PEAK(
            ch_peak_bam
        )
        ch_rip_csv = READS_IN_PEAK.out.csv
        ch_versions = ch_versions.mix(READS_IN_PEAK.out.versions)


        /*
        * Collect metrics for original peaks
        */
        ORIGINAL_PEAKS(
            ch_peaks_all
        )
        ch_orig_csv = ORIGINAL_PEAKS.out.csv
        ch_versions = ch_versions.mix(ORIGINAL_PEAKS.out.versions)

        /*
        * Collect peak widths for final peaks
        */

        ORIGINAL_PEAK_WIDTHS(
            ch_peaks_final
        )
        ch_orig_widths = ORIGINAL_PEAK_WIDTHS.out.csv
        ch_versions = ch_versions.mix(ORIGINAL_PEAK_WIDTHS.out.versions)

        /*
        * Generate replicated peaks and collect metrics
        */
        RECALL_REFERENCE_PEAKS(
                ch_peaks_final
                    .combine(ch_hiconf_peaks)
        )
        ch_recall_csv = RECALL_REFERENCE_PEAKS.out.csv
        ch_versions = ch_versions.mix(RECALL_REFERENCE_PEAKS.out.versions)


    emit:
    rip_csv = ch_rip_csv
    orig_csv = ch_orig_csv
    orig_widths = ch_orig_widths
    recall_csv = ch_recall_csv
    versions = ch_versions

}

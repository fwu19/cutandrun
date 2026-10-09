process PEAK_METRICS {
    //module = ['fhR/4.1.2-foss-2021b']
    container "docker://fwu19/r-libs:4.1.2"

    label "process_single"

    tag "Collect peak metrics "

    input:
    path( "sample_sheet.csv" )
    path( "read_qc.rds" )
    path( "original_peaks/?/*")
    path( "original_peak_widths/?/*")
    path( "reads_in_peak/?/*" )
    path( "replicated_peaks/*" )
    path( "consensus_peaks/*" )
    path( "consensus_beds/*" )
    path( "consensus_annotation/*" )

    output:
    path ( "original_peak_qc.rds" ), emit: original_peak_qc, optional: true
    path ( "consensus_peak_qc.rds" ), emit: consensus_peak_qc, optional: true
    path ( 'versions.yml' ), emit: versions

    script:
    def args = task.ext.args ?: ''
    def suffix = task.ext.suffix ?: ""
    """
    peak_metrics.r

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(R --version | head -n 1)
    END_VERSIONS

    """
}

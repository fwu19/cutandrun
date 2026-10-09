process MAKE_REPORT {
    //module = ['fhR/4.1.2-foss-2021b']
    container "docker://fwu19/r-libs:4.1.2"

    label "process_single"

    tag "Make plots of read and peak metrics "

    input:
    path( "sample_sheet.csv" )
    path( "read_qc.rds" )
    path( "original_peak_qc.rds")
    path( "consensus_peak_qc.rds" )
    path( "differential_peaks/" )
    path( "report" )

    output:
    path ( "*.{Rmd,rmd,html}" )
    path ( 'versions.yml' ), emit: versions

    script:
    def args = task.ext.args ?: ''
    def suffix = task.ext.suffix ?: ""
    """
    render_rmd.r $suffix

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(R --version | head -n 1)
    END_VERSIONS

    """
}

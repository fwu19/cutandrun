process GET_FASTQ_PATHS {
    //module = ['fhR/4.1.2-foss-2021b']
    container "docker://fwu19/r-libs:4.1.2"

    label 'process_single'

    tag "Get paths to fastq files."

    input:
    path( "fastq/*" )
    val( workflow )

    output:
    path '*.csv'        , emit: csv
    path  "versions.yml", emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    get_fastq_paths.r workflow=$workflow r1_pattern="${params.r1_pattern}" r2_pattern="${params.r2_pattern}" pc_pattern="${params.pc_pattern}" $args

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        R: \$(R --version | head -n 1)
    END_VERSIONS
    """
}

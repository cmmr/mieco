process MIECO_LOGRATIO {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(counts)
    val numerator
    val denominator

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.moxi"), emit: moxi
    tuple val(meta), path("${prefix}.*.tsv"), emit: parts, optional: true
    tuple val("${task.process}"), val('mieco'), eval("mieco --version | sed 's/^mieco //'"), topic: versions, emit: versions_mieco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def numerator_arg = [numerator].flatten().collect { it -> "'${it}'" }.join(' ')
    def denominator_arg = [denominator].flatten().collect { it -> "'${it}'" }.join(' ')
    if ([counts].flatten().any { it -> "${it}" in ["${prefix}.tsv", "${prefix}.moxi"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco log_ratio \\
        --counts ${counts} \\
        --numerator ${numerator_arg} \\
        --denominator ${denominator_arg} \\
        $args \\
        --cpus $task.cpus \\
        --out ${prefix}.tsv \\
        --result ${prefix}.moxi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.tsv
    touch ${prefix}.moxi
    """
}

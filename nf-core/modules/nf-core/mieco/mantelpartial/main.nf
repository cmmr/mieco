process MIECO_MANTELPARTIAL {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(dm)
    tuple val(meta2), path(y)
    tuple val(meta3), path(given)
    tuple val(meta4), path(data)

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
    def y_arg = y ? "--y @${y}" : ''
    def given_arg = given ? "--given @${given}" : ''
    def data_arg = data ? "--data ${data}" : ''
    if ([dm, y, given, data].flatten().any { it -> "${it}" in ["${prefix}.tsv", "${prefix}.moxi"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco mantel_partial \\
        --dm ${dm} \\
        ${y_arg} \\
        ${given_arg} \\
        ${data_arg} \\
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

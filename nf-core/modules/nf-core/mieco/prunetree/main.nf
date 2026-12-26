process MIECO_PRUNETREE {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(tree)
    val tips

    output:
    tuple val(meta), path("${prefix}.nwk"), emit: nwk
    tuple val("${task.process}"), val('mieco'), eval("mieco --version | sed 's/^mieco //'"), topic: versions, emit: versions_mieco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def tips_arg = [tips].flatten().collect { it -> "'${it}'" }.join(' ')
    if ([tree].flatten().any { it -> "${it}" in ["${prefix}.nwk"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco prune_tree \\
        --tree ${tree} \\
        --tips ${tips_arg} \\
        $args \\
        --cpus $task.cpus \\
        --out ${prefix}.nwk
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.nwk
    """
}

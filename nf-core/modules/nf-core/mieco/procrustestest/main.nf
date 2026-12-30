process MIECO_PROCRUSTESTEST {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(ord)
    tuple val(meta2), path(target)
    tuple val(meta3), path(data)

    output:
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.moxi"), emit: moxi
    tuple val(meta), path("${prefix}.*.tsv"), emit: parts, optional: true
    tuple val(meta), path("*.svg"), emit: svg, optional: true
    tuple val(meta), path("*.pdf"), emit: pdf, optional: true
    tuple val(meta), path("*.png"), emit: png, optional: true
    tuple val("${task.process}"), val('mieco'), eval("mieco --version | sed 's/^mieco //'"), topic: versions, emit: versions_mieco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    def data_arg = data ? "--data ${data}" : ''
    if ([ord, target, data].flatten().any { it -> "${it}" in ["${prefix}.tsv", "${prefix}.moxi"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco procrustes_test \\
        --ord ${ord} \\
        --target ${target} \\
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

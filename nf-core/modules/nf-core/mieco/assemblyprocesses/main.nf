process MIECO_ASSEMBLYPROCESSES {
    tag "$meta.id"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(counts)
    tuple val(meta2), path(tree)
    tuple val(meta3), path(data)
    tuple val(meta4), path(beta_nti)
    tuple val(meta5), path(rc_bray)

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
    def counts_arg = counts ? "--counts ${counts}" : ''
    def tree_arg = tree ? "--tree ${tree}" : ''
    def data_arg = data ? "--data ${data}" : ''
    def beta_nti_arg = beta_nti ? "--beta_nti ${beta_nti}" : ''
    def rc_bray_arg = rc_bray ? "--rc_bray ${rc_bray}" : ''
    if ([counts, tree, data, beta_nti, rc_bray].flatten().any { it -> "${it}" in ["${prefix}.tsv", "${prefix}.moxi"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco assembly_processes \\
        ${counts_arg} \\
        ${tree_arg} \\
        ${data_arg} \\
        ${beta_nti_arg} \\
        ${rc_bray_arg} \\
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

process MIECO_CODADENDROGRAM {
    tag "$meta.id"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mieco:0.1.0--py312h577a1d6_0' :
        'quay.io/biocontainers/mieco:0.1.0--py312h577a1d6_0' }"

    input:
    tuple val(meta), path(counts)
    tuple val(meta2), path(tree)
    tuple val(meta3), path(data)

    output:
    tuple val(meta), path("${prefix}.${suffix}"), emit: figure
    tuple val(meta), path("${prefix}.tsv"), emit: tsv
    tuple val(meta), path("${prefix}.moxi"), emit: moxi
    tuple val("${task.process}"), val('mieco'), eval("mieco --version | sed 's/^mieco //'"), topic: versions, emit: versions_mieco

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = args.find(/(?i)--plot\.format[\s=]+['"]?(svg|pdf|png)/) { found -> found[1].toLowerCase() } ?: 'svg'
    def tree_arg = tree ? "--tree ${tree}" : ''
    def data_arg = data ? "--data ${data}" : ''
    if ([counts, tree, data].flatten().any { it -> "${it}" in ["${prefix}.tsv", "${prefix}.moxi"] }) { error("Input and output names are the same, set prefix in module configuration to disambiguate!") }
    """
    mieco coda_dendrogram \\
        --counts ${counts} \\
        ${tree_arg} \\
        ${data_arg} \\
        $args \\
        --cpus $task.cpus \\
        --plot ${prefix}.${suffix} \\
        --out ${prefix}.tsv \\
        --result ${prefix}.moxi
    """

    stub:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    suffix = args.find(/(?i)--plot\.format[\s=]+['"]?(svg|pdf|png)/) { found -> found[1].toLowerCase() } ?: 'svg'
    """
    touch ${prefix}.${suffix}
    touch ${prefix}.tsv
    touch ${prefix}.moxi
    """
}

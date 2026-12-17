nextflow.enable.dsl = 2

params.reference = null
params.samples = null
params.word = 15
params.outdir = 'results'
params.extra = ''

def className(String name) {
    def base = new File(name).getName()
    return base.replaceFirst(/(?i)(\.(fasta|fa|fna|fas))?(\.(gz|bz2|xz|zst))?$/, '')
}

process GET_MUTATIONS {
    tag "$cls"
    publishDir params.outdir, mode: 'copy'

    input:
    tuple val(cls), path(samples)
    path reference

    output:
    path "${cls}/mutations.vcf"
    path "${cls}/mutations.tsv"
    path "${cls}/mutations.bed"
    path "${cls}/per_sample.tsv"
    path "${cls}/kmers.tsv"
    path "${cls}/threshold.tsv"
    path "${cls}/structural_signals.tsv"
    path "${cls}/density.bedGraph"
    path "${cls}/hotspots.tsv"
    path "${cls}/hotspots.bed"
    path "${cls}/consensus.fasta"
    path "${cls}/stability.tsv"
    path "${cls}/run.json"
    path "${cls}/report.html"

    script:
    """
    gramep get-mutations \\
        --rpath ${reference} \\
        --spath ${samples} \\
        --word ${params.word} \\
        --step 1 \\
        --save-path . \\
        --force \\
        --quiet \\
        ${params.extra}
    """
}

workflow {
    if (!params.reference) {
        error 'Missing required parameter: --reference'
    }
    if (!params.samples) {
        error 'Missing required parameter: --samples'
    }

    ch = Channel.fromPath(params.samples).map { f -> tuple(className(f.name), f) }
    GET_MUTATIONS(ch, file(params.reference))
}

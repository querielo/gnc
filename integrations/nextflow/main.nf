nextflow.enable.dsl=2

params.fasta = null
params.outdir = 'results'

process ARCHIVE {
    publishDir params.outdir, mode: 'copy'

    input:
    path fasta

    output:
    path 'sample.gnc', emit: archive
    path 'verified.json', emit: verification

    script:
    if (!(fasta.name ==~ /[A-Za-z0-9_][A-Za-z0-9_.-]*/)) error 'Use a simple FASTA filename'
    """
    gnc pack './${fasta}' sample.gnc
    gnc verify sample.gnc > verified.json
    """
}

process REPORTS {
    publishDir params.outdir, mode: 'copy'

    input:
    path archive

    output:
    path 'sizes.tsv'
    path 'qc.json'
    path 'sketch.json'

    script:
    """
    gnc sizes --zero-decode ${archive} > sizes.tsv
    gnc qc --zero-decode ${archive} > qc.json
    gnc sketch --zero-decode ${archive} > sketch.json
    """
}

workflow {
    if (!params.fasta) error 'Supply --fasta sample.fa[.gz]'
    ARCHIVE(file(params.fasta, checkIfExists: true, glob: false))
    REPORTS(ARCHIVE.out.archive)
}

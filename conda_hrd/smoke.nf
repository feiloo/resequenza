// One tiny real Nextflow + Conda process; no BAM/WES inputs.
params.hrd_env = null

process HRD_CONDA_SMOKE {
    conda params.hrd_env

    input:
    path smoke

    output:
    stdout

    script:
    """
    command -v hrd-score
    hrd-score --version
    Rscript --vanilla "${smoke}"
    """
}

workflow {
    if (!params.hrd_env) error 'Supply --hrd_env /absolute/path/to/environment.yml'
    HRD_CONDA_SMOKE(file("${projectDir}/smoke.R")) | view
}

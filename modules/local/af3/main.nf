process convert_alignments {
    publishDir "${params.output_dir}", mode: params.publish_mode

    input:
    path alignments

    output:
    path "AF_data/"

    script:
    """
    af3_prepare_alignments.py ${alignments} AF_data/
    """
}

process parse_features_af3 {
    publishDir "${params.output_dir}", mode: params.publish_mode

    input:
    path fasta
    path af_data

    output:
    path "json_cache/*.json"

    script:
    def skip_templates = params.skip_templates ? "--notemplates" : ''
    """
    mkdir -p json_cache
    af3_parse_features.py --output_dir ${af_data} \\
                        --fasta_paths ${fasta} \\
                        --json_cache json_cache/ \\
                        --flagfile ${params.af3_flagfile} \\
                        --seqres_database_path ${params.pdb_seqres_database_path} \\
                        --pdb_database_path ${params.template_mmcif_dir} \\
                        ${skip_templates} \\
                        --undefok=num_diffusion_samples,model_dir
    """
}

process format_jobs {

    input:
    path fasta
    path json_cache
    path pair_list

    output:
    path "chunk_*"

    script:
    def plist = pair_list ? "--file_list ${pair_list}" : ''
    def include_homomers = params.include_homomers ? '--include_homomers': ''
    """
    af3_format_jobs.py ${fasta} AF_data_multimer/ \\
                        --json_dir ${json_cache} \\
                        --flagfile ${params.af3_flagfile} \\
                        --model_dir ${params.af3_model_dir} \\
                        --n_seeds ${params.af3_n_prediction_seeds} \\
                        --first_seed ${params.af3_first_seed} \\
                        --norun_data_pipeline \\
                        ${include_homomers} \\
                        ${plist}
    """
}

process collect_jsons {
    input:
    path "json_cache/*"

    output:
    path "json_cache"

    script:
    """
    echo "directory ready"
    """
}

process run_af3_jobs {
    publishDir "${params.output_dir}", mode: params.publish_mode

    input:
    path chunk
    path cache

    output:
    path "AF3_data_multimer/*"
    path "logs_AF3/${chunk}.log"

    script:
    if (params.af3_use_module)
    // AF3 from an environment module (params.af3_module, e.g. Berzelius AlphaFold/3.0.1-hpc1)
    // with the module's own run_alphafold.py; nextflow.config then runs this process
    // without the container. bin/run_alphafold3.py is not used here: it needs a newer AF3.
    """
    mkdir AF3_data_multimer
    mkdir logs_AF3
    set +u
    source /etc/profile.d/nsc-lmod.sh 2>/dev/null || true
    module purge
    module load ${params.af3_module}
    set -u
    echo "AF3 from module ${params.af3_module}: \${ALPHAFOLD_PREFIX}"
    python3 \${ALPHAFOLD_PREFIX}/run_alphafold.py --flagfile ${chunk}/chunk.flags --output_dir AF3_data_multimer/ \$(cat ${chunk}/other.flags)
    cp .command.log logs_AF3/${chunk}.log
    """
    else
    """
    mkdir AF3_data_multimer
    mkdir logs_AF3
    check_ccd.py
    run_alphafold3.py --flagfile ${chunk}/chunk.flags --output_dir AF3_data_multimer/ \$(cat ${chunk}/other.flags)
    if ${params.pack_outputs}; then
        pack_predictions.py AF3_data_multimer/ AF3_data_multimer/${chunk}.zip
    fi
    cp .command.log logs_AF3/${chunk}.log
    """
}

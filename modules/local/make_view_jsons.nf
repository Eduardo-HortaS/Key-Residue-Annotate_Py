process MAKE_VIEW_JSONS {
    tag "make_view_jsons"
    label 'process_medium'

    conda "${projectDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/mulled-v2-kra:latest' :
        'quay.io/nf-core/kra:latest' }"

    input:
    path sequence_dirs, stageAs: 'sequences/*'

    output:
    path "sequences/*", includeInputs: true , emit: sequence_reports
    path "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = [task.ext.args ?: '', params.debug ? '--debug' : ''].findAll { it }.join(' ')
    """
    mkdir -p logs

    # Run make_view_jsons for every sequence; a sequence without domains exits 0 and gets no views. Any other
    # failure is recorded, and once every sequence has run the step fails listing them, so no sequence is left
    # without its views while the run reports success.
    mkdir -p errors
    : > failed_sequences.txt
    for seq_dir in sequences/*/; do
        seq_name=\$(basename \$seq_dir)
        if ! python ${projectDir}/make_view_jsons.py \\
            --sequence-dir \$seq_dir \\
            --sequence "\$seq_name" \\
            --log logs/make_views_\${seq_name}.log \\
            ${args} 2> errors/\${seq_name}.err; then
            echo "\$seq_name" >> failed_sequences.txt
        fi
    done
    if [ -s failed_sequences.txt ]; then
        echo "MAKE_VIEW_JSONS: \$(wc -l < failed_sequences.txt) sequence(s) failed:" >&2
        sort failed_sequences.txt | while read -r seq_name; do
            echo "  \$seq_name: \$(awk 'NF' errors/\${seq_name}.err | tail -n 1)" >&2
        done
        exit 1
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    """
    # Stub mode - create sequence directories with expected outputs
    mkdir -p sequences/tr-A7K9T9-A7K9T9_9PHYC
    echo '{}' > sequences/tr-A7K9T9-A7K9T9_9PHYC/aggregated_report.json
    echo '[]' > sequences/tr-A7K9T9-A7K9T9_9PHYC/PF00005_ranges.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | cut -d' ' -f2 || echo "stub")
    END_VERSIONS
    """
}

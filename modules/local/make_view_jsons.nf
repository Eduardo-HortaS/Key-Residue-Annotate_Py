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
    path "run_summary.json"           , emit: run_summary
    path "versions.yml"               , emit: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    // --readable-json: indented JSON as before the option (default compact); --debug: DEBUG logs
    def args = [task.ext.args ?: '', params.debug ? '--debug' : '', params.readable_json ? '--readable-json' : ''].findAll { it }.join(' ')
    """
    mkdir -p logs

    # The staged sequence folders are links into MERGE_REPORTS' task folder. Make each a real folder of hard links to
    # the same files (a copy where hard links cannot be made), so that the views are written into this task's own
    # folder and link mode publishes real files.
    for d in sequences/*; do
        if [ -L "\$d" ]; then
            target=\$(readlink -f "\$d")
            cp -al "\$target" "\$d.real" 2>/dev/null || { rm -rf "\$d.real"; cp -a "\$target" "\$d.real"; }
            rm "\$d" && mv "\$d.real" "\$d"
        fi
    done

    # Run make_view_jsons for every sequence, task.cpus at a time (bin/run_per_sequence.sh, as executor.py's
    # run_per_sequence_step); a sequence without domains exits 0 and gets no views. Any other failure is recorded,
    # and once every sequence has run the step fails listing them, so no sequence is left without its views while
    # the run reports success.
    make_views_one() {
        python ${projectDir}/make_view_jsons.py \\
            --sequence-dir \$2 \\
            --sequence "\$1" \\
            --log logs/make_views_\$1.log \\
            ${args}
    }
    export -f make_views_one
    bash ${projectDir}/bin/run_per_sequence.sh MAKE_VIEW_JSONS ${task.cpus} make_views_one

    # Every sequence's view_summary.json joined into the run's run_summary.json (published at the top of out/)
    python ${projectDir}/make_run_summary.py --sequences-dir sequences --output run_summary.json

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
    echo '{}' > sequences/tr-A7K9T9-A7K9T9_9PHYC/view_summary.json
    echo '{"summary_version": 1, "proteins": {}}' > run_summary.json

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | cut -d' ' -f2 || echo "stub")
    END_VERSIONS
    """
}

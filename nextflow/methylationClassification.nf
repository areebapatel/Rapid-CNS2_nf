// Rapid-CNS2 random-forest methylation classification
process methylationClassification {
    label 'heavy'

    publishDir "${params.outDir}/methylation_classification/", mode: 'copy'

    input:
        path(classificationScript)
        path(bedmethyl)
        val(id)
        path(topProbes)
        path(trainingData)
        path(arrayFile)

    output:
        path "${id}_votes.tsv",                      emit: votes
        path "${id}_rf_details.tsv",                 emit: rfDetails
        path "${id}_calibrated_classification.tsv",  emit: calibrated
        path "${id}_methylation_hg38_HM450.RDS"
        path "${id}_probes_for_training.csv"

    script:
        """
        Rscript ${classificationScript} \
            --sample ${id} \
            --out_dir . \
            --in_file ${bedmethyl} \
            --probes_file ${topProbes} \
            --training_data ${trainingData} \
            --array_file ${arrayFile} \
            --threads ${task.cpus}
        """
}

// Prepares the input file for the external MNP-Flex classifier.
// Upload the resulting BED on the Epignostix platform, or with --mnpFlexUpload
process mnpFlex {
    label 'rapid_cns'

    publishDir "${params.outDir}/mnpflex/", mode: 'copy'

    input:
        path(mnpFlexScript)
        path(bedmethyl)
        path(mnpFlexBed)
        val(id)

    output:
        // name must match what mnp-flex_preprocessing.sh writes
        path "${id}.MNPFlex.input.bed", emit: mnpFlexBed

    script:
        """
        bash ${mnpFlexScript} ${bedmethyl} ${mnpFlexBed} .
        """
}

// Optional upload of the MNP-Flex input to the Epignostix research platform.
//
// Off by default; runs only with --mnpFlexUpload. The API token is read from
// EPX_API_TOKEN and the base URL from EPX_API_URL in the environment; do not
// put them in a config file, which Nextflow copies into the task directory.
process mnpFlexUpload {
    label 'rapid_cns'

    publishDir "${params.outDir}/mnpflex/", mode: 'copy'

    input:
        path(uploadScript)
        path(bed)
        val(id)

    output:
        path "${id}_mnpflex_upload.json", emit: response, optional: true

    script:
        def api   = params.mnpFlexApi          ? "--api '${params.mnpFlexApi}'"                  : ''
        def loc   = params.mnpFlexLocalisation ? "--localisation '${params.mnpFlexLocalisation}'" : ''
        def diag  = params.mnpFlexDiagnosis    ? "--diagnosis '${params.mnpFlexDiagnosis}'"       : ''
        def note  = params.mnpFlexComment      ? "--comment '${params.mnpFlexComment}'"           : ''
        def group = params.mnpFlexGroupId      ? "--group-id ${params.mnpFlexGroupId}"            : ''
        def runPars = params.mnpFlexRunParams
            ? params.mnpFlexRunParams.split(',').collect { "--parameter '${it.trim()}'" }.join(' ')
            : ''
        """
        python3 ${uploadScript} \
            --bed ${bed} \
            --sample ${id} \
            ${api} \
            --workflow-id ${params.mnpFlexWorkflowId} \
            --technology '${params.mnpFlexTechnology}' \
            --target-coverage '${params.mnpFlexCoverage}' \
            --extraction-type '${params.mnpFlexExtraction}' \
            --sex '${params.mnpFlexSex}' \
            ${loc} ${diag} ${note} ${group} ${runPars} \
            --out ${id}_mnpflex_upload.json
        """
}

// Fetch MNP-Flex results for the uploaded sample. Polls up to
// params.mnpFlexWait seconds; if the analysis is still running the process
// produces nothing and the report simply omits the section.
process mnpFlexResults {
    label 'rapid_cns'

    publishDir "${params.outDir}/mnpflex/", mode: 'copy'

    input:
        path(resultsScript)
        path(uploadJson)
        val(id)

    output:
        path "${id}_mnpflex_predictions.tsv", emit: predictions, optional: true
        path "${id}_results.json",            emit: results,     optional: true
        path "${id}_*.pdf",                                      optional: true
        path "${id}_*.png",                                      optional: true
        path "${id}_*.zip",                                      optional: true

    script:
        def api = params.mnpFlexApi ? "--api '${params.mnpFlexApi}'" : ''
        """
        RUN_ID=\$(python3 -c "import json;r=json.load(open('${uploadJson}')).get('run') or {};print(r.get('id') or '')")
        if [ -n "\${RUN_ID}" ]; then
            python3 ${resultsScript} --run-id "\${RUN_ID}" \
                ${api} --outdir . --prefix ${id} \
                --wait ${params.mnpFlexWait}
        fi
        """
}

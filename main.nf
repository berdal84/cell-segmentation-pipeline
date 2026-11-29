nextflow.enable.types = true

params {
    
    // CSV file, requires column 'path' and 'C1', 'C2', etc.
    sample_file: Path

    // Number of samples to segment per process
    sample_per_process_max: Integer = 10

    // The folder where you put your images in (their path in the spreadsheet must be relative to it)
    image_dir: Path

    // The marker to use for segmentation, must be a value present in C1, C2, C3 or C4 (ex: DAPI)
    marker: String

    percentile_min: Float = 0.0
    percentile_max: Float = 100.0

    // https://cellpose.readthedocs.io/en/latest/settings.html#diameter
    diameter:       Float = 30.0

    // https://cellpose.readthedocs.io/en/latest/settings.html#flow-threshold
    flow_threshold: Float = 0.0

    // https://cellpose.readthedocs.io/en/latest/settings.html#cellprob-threshold
    cellprob_threshold: Float = 0.0
}

process SEGMENT {
    input:
    tuple(
        sample_file: Path,
        images: Set<Path>
    )

    output:
    record(
        results: file("results.csv"),
        images: files("*.tif")
    )

    script:
    """
    SEGMENT.py \
        --sample_file "${sample_file}" \
        --outdir './' \
        --normalize \
        --marker ${params.marker} \
        --flow_threshold ${params.flow_threshold} \
        --cellprob_threshold ${params.cellprob_threshold} \
        --diameter ${params.diameter} \
        --percentile_min ${params.percentile_min} \
        --percentile_max ${params.percentile_max}
    """
}

workflow {
    main:
        // Split the sample file by chunk of N rows
        def ch_chunks: Channel<Path> = channel.of(params.sample_file)
            .splitText(
                by: params.sample_per_process_max, // Split CSV file by chunks of N rows
                keepHeader: true,
                file: true // will save each chunk to a file
            )

        // print each chunk
        ch_chunks
            .collect()
            .map { List<Path> paths ->
                println "--- Chunks ---"
                println "${paths.join('\n')}"
                println "--- Chunks (end) ---"
            }

        // combine each chunk with the related images (resolved relative to image_dir)
        def ch_in = ch_chunks.map { chunk ->
            def images: Set<Path> = chunk
                .splitCsv(header: true)
                .collect{ row ->
                    params.image_dir.resolve(row.path)
                }.toSet()
            tuple(chunk, images)
        }

        // run segmentation on each chunk
        def ch_out = SEGMENT(ch_in)
        
    publish:
        results = ch_out // merge results in a single file
            .map{ it ->it.results }
            .collectFile(
                name: 'results.csv',
                keepHeader: true, // keep once
                skip: 1 // skip header for each file
            )
        images = ch_out.map{ it -> it.images }
}

output {
    // relative to outputDir
    results {
        path '.'
        mode 'copy'
    }
    images {
        path './images'
        mode 'copy'
    }
}
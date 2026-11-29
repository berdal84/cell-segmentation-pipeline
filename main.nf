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
        images: List<Path>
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
        ch_chunks = channel.of(params.sample_file)
            .splitText(
                by: params.sample_per_process_max, // Split CSV file by chunks of N rows
                keepHeader: true,
                file: true // will save each chunk to a file
            )

        // print each chunk
        ch_chunks.view{ v -> "chunk: $v"}

        // combine each chunk with the related images (resolved relative to image_dir)
        ch_in = ch_chunks.map { c ->
            def rows   = c.splitCsv(header: true)
            def images = rows.collect{ row ->
                params.image_dir.resolve(row.path)
            }
            tuple(c, images)
        }

        // run segmentation on each chunk
        ch_out = SEGMENT(ch_in)
        
        // merge results in a single file
        merged_results = ch_out
            .map{ it ->it.results }
            .collectFile(
                name: 'results.csv',
                keepHeader: true, // keep once
                skip: 1 // skip header for each file
            )

    publish:
        merged_results = merged_results
        images         = ch_out.map{ it -> it.images }
}

output {
    // relative to outputDir
    merged_results {
        path './results.csv'
    }
    images {
        path './images'
    }
}
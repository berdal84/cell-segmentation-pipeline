nextflow.enable.types = true


process SEGMENT {
    publishDir 'results', mode: 'copy'
    
    input:
    tuple(sample_file: Path, images: List<Path>)

    output:
    record(
        results: file("results.csv"),
        images_cp: files("*_cp_masks.tif"),
        images_cp_colorized: files("*_cp_masks_colorized.tif"),
        images_normalized: files("*_normalized.tif"),
    )

    script:
    """
    SEGMENT.py \
        --sample_file "${sample_file}" \
        --output_dir './' \
        --normalize \
        --marker ${params.marker} \
        --flow_threshold ${params.flow_threshold} \
        --cellprob_threshold ${params.cellprob_threshold} \
        --diameter ${params.diameter} \
        --percentile_min ${params.percentile_min} \
        --percentile_max ${params.percentile_max}
    """
}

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

workflow {

    ch_chunks = channel.of(params.sample_file)
        // Split CSV file by chunks of N rows
        .splitText(
            by: params.sample_per_process_max,
            keepHeader: true,
            file: true // will save each chunk to a file
        )

    ch_chunks.view{ v -> "chunk: $v"}

    ch_chunks_with_images = ch_chunks.map { c ->
        def rows   = c.splitCsv(header: true)
        def images = rows.collect{ row ->
            params.image_dir.resolve(row.path)
        }
        tuple(c, images)
    }

    // Pass the CSV and all the images to the process
    segment_out = SEGMENT(ch_chunks_with_images)

    segment_out.view()
}

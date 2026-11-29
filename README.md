# Cell Segmentation Pipeline

This is a Nextflow pipeline for segmentation of cell microscopy images (*.czi or *.tif only) using Cellpose v4.

# Usage

## Prerequisites

- Nextflow v26+

## Data Preparation

Requires a CSV file listing the samples with the following columns: `path`, `C1`, `C2`, `C3`, `C4`.
- `path`: should contain the path to the image (relative to `image_dir`)
- `C1`, `C2`, `C3`, `C4`: should contain the name of the marker (ex: `DAPI`) for that channel, or nothing.

Example:

|path|C1|C2|C3|C4|
| :--- | :--- | :--- | :--- | :--- 
|folder1/imageB.czi|CRX|KI67|DAPI|
|folder2/imageA.czi|KI67|DAPI|

Note: it's fine if cells are empty, default name will be the column (C1, C2, etc.)

Once you're samples are listed in the CSV file, you can write the a `nextflow.config` file (to place in the directory in which you'll launch the pipeline).
Here is an example:

```
params {
    sample_file             = "inputs/samples.csv"
    image_dir               = "inputs/images"
    marker                  = "DAPI"
    percentile_min          = 1.0
    percentile_max          = 100.0
    diameter                = 30.0
    sample_per_process_max  = 10 // files are processed by chunk of N files.
}
```

## Run

```
nextflow run berdal84/cell-segmentation-pipeline [-r <tag/branch>]
```

> Note: **never** try to pass a params via a command line argument, it would be interpreted as String by Nextflow. Always use `nextflow.config` file.

## Results

Pipeline will output its results in the `./results` folder, relative to the directory you launched it.
This folder should contain a `results.csv` file, it's a copy of your samples with an additionnal column for the cell count.
For diagnostic, some images are also exported in `./results/images`.

# Notes:

I do not plan to accept any contribution.

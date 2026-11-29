#!/usr/bin/env python3
import argparse
import numpy as np
import pandas as pd
from pathlib import Path
from cellpose import models, io
import cv2
import bdc
import czifile
import tifffile

def get_channel_name(channel_i):
        return f"C{channel_i + 1}"

def get_marker_name(row: pd.Series, field: str) -> str | None:
    if field not in row.index:
        return None

    marker_name = row[field]
    if pd.isna(marker_name) or marker_name == "":
        return None

    return str(marker_name)

def make_channel_suffix(channel: str, marker: str | None) -> str:
    if marker is None or marker == "":
        return f"_{channel}"
    return f"_{channel}_{marker}"
            
def main():

    # parse arguments
    parser = argparse.ArgumentParser(description="Segmentation Tool (uses cellpose to segmentize cell microscopy images)")
    parser.add_argument("--sample_file", type=Path, help="Path to a spreadsheet (CSV or XLSX), requires a column 'path' and at least 'C1', 'C2', 'C3', or 'C3'")
    parser.add_argument("--output_dir", type=Path, help="Path to the desired output path")
    parser.add_argument("--marker", type=str, help="Name of the marker to use for segmentation, must be present in some of the cells of your C_ columns, (ex: DAPI)")
    parser.add_argument("--use_gpu", default=False,  action=argparse.BooleanOptionalAction)
    parser.add_argument('--normalize', action=argparse.BooleanOptionalAction, default=False, help="When true, the image is normalized globally (outside cellpose) using the two percentiles.")
    parser.add_argument('--save_normalized', action=argparse.BooleanOptionalAction, default=True, help="If normalization is ON, when this argument is ON it will save the normalized images to disk. ON by default since it helps to understand the results.")
    parser.add_argument('--percentile_min', type=float, default=1)
    parser.add_argument('--percentile_max', type=float, default=99)
    parser.add_argument('--flow_threshold', type=float, default=0.0)
    parser.add_argument('--cellprob_threshold', type=float, default=0.0)
    parser.add_argument('--diameter', type=float, default=None)
    args = parser.parse_args()

    output_dir = Path(args.output_dir)

    # Load Spreadsheet
    samples = bdc.io.read_spreadsheet(path=args.sample_file)

    # Prepare results
    results = samples.copy()
    results['cell_count'] = 0

    # Init Model
    print("Initializing Cellpose Model ...")
    cellpose_model = models.CellposeModel(
        gpu=args.use_gpu,
        pretrained_model='cpsam'
    )

    # Iterate over Samples to:
    # - split channels
    # - run segmentation on the channels corresponding to args.marker
    for index, sample in samples.iterrows():
        print(f"Sample {index+1}/{len(samples)} Processing ...")

        print(f"sample: {sample}")
        image_path = Path(sample.path)

        print(f"-- Loading {image_path.name} ...")
        split_channels: list[np.ndarray] = []

        match image_path.suffix:
            case ".czi":
                with czifile.CziFile(image_path.name) as czi:
                    
                    scene = czi.scenes[0]
                    print(f"-- dims: {scene.dims}, shape: {scene.shape}, dtype: {scene.dtype}")

                    data = scene.asarray()

                    if "Z" in scene.sizes and scene.sizes["Z"] > 1:
                        print(f"-- Found {scene.sizes['Z']} Z planes; max-projecting before channel split ...")
                        data = data.max(axis=scene.axes.index("Z"))

                    data = np.squeeze(data)

                    if data.ndim == 3: # (C, Y, X)
                        channel_count = data.shape[0]
                        for channel_i in range(channel_count):
                            print(f"-- Extracting channel {channel_i}/{channel_count} ...")
                            split_channels.append(data[channel_i])
                    elif data.ndim == 2: #  (Y, X) single channel
                        split_channels.append(data)
                    else:
                        raise ValueError(f"Unexpected dims after squeeze: {data.shape}")


            case ".tif":
                data: np.ndarray = cv2.imread(image_path.name)
                if data is None:
                    raise FileNotFoundError("Could not load TIFF image.")

                print(f"-- shape: {data.shape}, dtype: {data.dtype}")
                if len(data.shape) == 3: # (C, Y, X)
                    # TODO: handle single channel *.tif, possibly sqeezed (with 2 axis only)
                    channel_count = data.shape[2]
                    for channel_i in range(channel_count):
                        print(f"-- Extracting channel {channel_i}/{channel_count} ...")
                        channel_data = data[:, :, channel_i]
                        split_channels.append(channel_data)
                elif len(data.shape) == 2: # (Y, X) single channel
                    split_channels.append(data)
                else:
                     raise ValueError(f"Unexpected shape: {data.shape}")
                
            case _:
                raise RuntimeError(f"ERROR: *.czi or *.tif is expected. File format not handled: '{image_path.suffix}'.")


        # Export images
        print("-- Processing channels...")
        for channel_i, channel_data in enumerate(split_channels): 

            # Write the channel as a *.tif
            # with a name like: <image_stem>_<channel_name>[_<marker_name>].tif
            channel_name = get_channel_name(channel_i)
            marker_name  = get_marker_name(sample, channel_name)
            channel_path = args.output_dir / f"{image_path.stem}{make_channel_suffix(channel_name, marker_name)}.tif",            
            channel_path.parent.mkdir(parents=True, exist_ok=True)
            print(f"Writing '{channel_path}' (shape: {channel_data.shape}) ...")
            tifffile.imwrite(channel_path, channel_data, compression='lzw')

            if channel_path.stem.endswith(args.marker):
                print(f"This channel matches with marker: '{args.marker}'")

                # convert to float32
                channel_data_f32 = bdc.img.to_float32(channel_data)

                if (args.normalize):
                    print(f"Normalizing at percentiles: min={args.percentile_min}, max={args.percentile_max} ...")
                    channel_data_f32 = bdc.img.normalize_at_percentile(channel_data_f32, args.percentile_min, args.percentile_max)
                    if (args.save_normalized):
                        normalized_path = output_dir / f"{channel_path.stem}_normalized.tif"
                        print(f"Writing {normalized_path} ...")
                        cv2.imwrite(normalized_path, channel_data_f32, [cv2.IMWRITE_TIFF_COMPRESSION, cv2.IMWRITE_TIFF_COMPRESSION_LZW])
        
                print("Running cellpose ...")
                try:
                    mask, flows, styles = cellpose_model.eval(
                        channel_data_f32,
                        diameter=args.diameter,  # None = auto-estimate
                        flow_threshold=args.flow_threshold,
                        cellprob_threshold=args.cellprob_threshold,
                        normalize=False, # We do normalize if --normalize is set outside cellpose
                    )
                except Exception as e:
                    print(f"An error occurred during cp_model.eval(): {e}")
                
                cell_count = int(mask.max())
                results.loc[index, 'cell_count'] = cell_count
                print(f"Cellpose found {cell_count} cell(s).")
        
                def random_label_cmap_image(mask, seed=None):
                    range          = np.random.default_rng(seed)
                    colors         = range.integers(50, 256, size=(mask.max()+1, 3), dtype=np.uint8) # min is 50, we don't want dark colors, background is dark too
                    colors[0]      = (0,0,0) # black bg!
                    return colors[mask]
                
                mask_colorized  = random_label_cmap_image(mask)
                cp_masks_suffix = "_cp_masks"
                mask_colorized_path = output_dir / f"{channel_path.stem}{cp_masks_suffix}_colorized.tif"
                mask_colorized_path.parent.mkdir(parents=True, exist_ok=True)
                print(f"Writing {mask_colorized_path} ...")
                cv2.imwrite(mask_colorized_path, mask_colorized, [cv2.IMWRITE_TIFF_COMPRESSION, cv2.IMWRITE_TIFF_COMPRESSION_LZW])
        
                # Save masks (using cellpose method)
                # - precise method, it uses 16 or 32bits when needed, cellpose code switches from PNG to TGA when necessary.
                # - default image viewers won't display well 16/32bits images, open with FiJi or other softwares.
                io.save_masks(
                    images=[channel_data_f32], masks=[mask], flows=[flows],
                    file_names=[channel_path.stem],
                    suffix=cp_masks_suffix,
                    savedir=str(output_dir),
                    tif=True, png=False, # we always want the same format
                    )
                
        print(f"Sample {index+1}/{len(samples)} DONE")

    # Write result as CSV
    results_path = output_dir / "results.csv"
    results_path.parent.mkdir(exist_ok=True, parents=True)
    print(f"Writting results in {results_path} ...")
    results.to_csv(results_path, index=None)

if __name__ == "__main__":
    main()

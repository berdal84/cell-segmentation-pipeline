import numpy as np

def clamp( x, x_min: float = 0.0, x_max: float = 1.0 ):
    """
    x is modified in-place.
    """
    return np.clip(x, x_min, x_max, out=x)

def remap(x: np.ndarray, xmin: float, xmax: float ):
    """
    Remap x to make sure xmin and xmax becomes 0.0, and 1.0 respectively, x < 0.0 or x > 1.0 is still possible (see remap_clamped).
    x is modified in-place.
    """
    x -= xmin
    x /= (xmax - xmin)
    return x

def remap_clamped(x: np.ndarray, x_min: float, x_max: float ):
    """
    Remap x to make sure xmin and xmax becomes 0.0, and 1.0 respectively, and ensure x is in [0.0, 1.0].
    x is modified in-place.
    """
    return clamp(
        remap(x, x_min, x_max), 0.0, 1.0)

def normalize_at_percentile(x: np.ndarray, percentile_min: float = 1.0, percentile_max: float = 99.0):
    """
        Filter channel using percentile_min/percentile_max and remap the result to a [0.0, 1.0] range.
        x is modified in-place.
    """
    [x_min, x_max] = np.percentile(x, [percentile_min, percentile_max] )
    return remap_clamped(x, x_min, x_max ) # in-place

def to_float32(img: np.array) -> np.array:
    if img.dtype == np.uint8:
        print("Image type is uint8, converting to float32 ...")
        return img.astype(np.float32) / 255.0
    elif img.dtype == np.uint16:
        print("Image type is uint16, converting to float32 ...")
        return img.astype(np.float32) / 65535.0
    elif np.issubdtype(img.dtype, np.floating):
        print("Image type is floating, ensures is float32 ...")
        return img.astype(np.float32)
    else:
        raise ValueError(f"Unsupported image dtype: {img.dtype}, cannot convert to float32.")

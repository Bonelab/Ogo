# /------------------------------------------------------------------------------+
# | 19-JUL-2022                                                                  |
# | Copyright (c) Bone Imaging Laboratory                                        |
# | All rights reserved                                                          |
# | bonelab@ucalgary.ca                                                          |
# +------------------------------------------------------------------------------+

"""Threshold integer images and expose ``ogo threshold-image``."""

import argparse
import io
import json
import logging
from numbers import Integral
import os

import SimpleITK as sitk

import ogo.dat.OgoMasterLabels as lb
from ogo.util.cli_tools import (
    load_config_from_json, save_config_to_json, print_image_info,
    validate_integer_range,
)


logger = logging.getLogger(__name__)

# Preserve the existing supported input types and their threshold ranges.
PIXEL_TYPE_RANGES = {
    sitk.sitkInt8: (-128, 127),
    sitk.sitkUInt8: (0, 255),
    sitk.sitkInt16: (-32768, 32767),
    sitk.sitkUInt16: (0, 65535),
    sitk.sitkInt32: (-2147483648, 2147483647),
    sitk.sitkUInt32: (0, 4294967295),
}


# ===== Helpers 

def _validate_thresholds(lower, upper, inside, outside):
    for name, value in (("lower", lower), ("upper", upper),
                        ("inside", inside), ("outside", outside)):
        if isinstance(value, bool) or not isinstance(value, Integral):
            raise ValueError(f"{name} must be an integer")
    if lower > upper:
        raise ValueError("Lower threshold cannot be greater than upper threshold")
    if not (0 <= inside <= 255 and 0 <= outside <= 255):
        raise ValueError("Inside and outside values must be between 0 and 255")


def threshold_image(image, lower=250, upper=3000, inside=127, outside=0):
    """ Dedicated thresholding function for CLI and other callers.
    
    Return a UInt8 image using inclusive binary thresholding.

    Accept the six existing 8/16/32-bit signed/unsigned integer input types.
    Clamp lower below the type minimum and upper above its maximum, preserving
    the existing policy. Preserve geometry. Invalid settings/types raise
    ValueError; SimpleITK processing errors propagate. No parsing or process exit.
    Diagnostics use standard logging without configuring application handlers.
    """
    _validate_thresholds(lower, upper, inside, outside)
    pixel_type = image.GetPixelIDValue()
    if pixel_type not in PIXEL_TYPE_RANGES:
        raise ValueError(f"Unsupported input pixel type: {image.GetPixelIDTypeAsString()}")
    type_min, type_max = PIXEL_TYPE_RANGES[pixel_type]
    if lower < type_min:
        logger.warning("Lower threshold %s < type minimum %s. Adjusted to %s",
                       lower, type_min, type_min)
        lower = type_min
    if upper > type_max:
        logger.warning("Upper threshold %s > type maximum %s. Adjusted to %s",
                       upper, type_max, type_max)
        upper = type_max
    if lower > upper:
        raise ValueError("Threshold interval does not intersect the input type range")
    if inside == outside:
        logger.warning("Inside and outside values are equal; the output will be constant")
    logger.info("Threshold parameters:\n  lower:   %s\n  upper:   %s\n  inside:  %s\n  outside: %s",
                lower, upper, inside, outside)
    filt = sitk.BinaryThresholdImageFilter()
    filt.SetInsideValue(int(inside))
    filt.SetOutsideValue(int(outside))
    filt.SetLowerThreshold(int(lower))
    filt.SetUpperThreshold(int(upper))
    return filt.Execute(image)


def _log_image_info(name, filename, image):
    if logger.isEnabledFor(logging.INFO):
        text = io.StringIO()
        print_image_info(filename, image, stream=text)
        logger.info("%s image:\n%s", name, text.getvalue().rstrip())


def _log_label_statistics(output, image):
    if not logger.isEnabledFor(logging.INFO):
        return
    stats = sitk.LabelIntensityStatisticsImageFilter()
    stats.Execute(output, image)
    if not stats.GetNumberOfLabels():
        logger.info("No labels found in output image.")
        return
    lines = [f'{"Label":<20s} {"Volume":<12s} {"N Voxels":<12s} {"Centroid":>19s}']
    dimension = image.GetDimension()
    for label in stats.GetLabels():
        desc = lb.labels_dict.get(label, {}).get("LABEL", "unknown label")
        bbox = stats.GetBoundingBox(label)
        # Retain the historical bounding-box centre values in this summary.
        center = ",".join(f"{bbox[i] + bbox[i + dimension] // 2:>5d}"
                          for i in range(dimension))
        lines.append(f'{desc:<15s}({label:<3d}) '
                     f'{stats.GetPhysicalSize(label):>10.1f} mm³ '
                     f'{stats.GetNumberOfPixels(label):>10d}   ({center})')
    logger.info("Label Statistics:\n%s", "\n".join(lines))


def threshold_image_file(input_file, output_file, lower=250, upper=3000,
                         inside=127, outside=0, overwrite=False):
    """ Acts as the main entry point to read, threshold, and write and image file.
    
    Read, threshold, and write an image; return the output path as a string.
    
    Enforce overwrite permission without prompting. Raise validation/I/O errors
    to the caller. A later write failure does not promise rollback or atomic
    replacement. Image and parameter summaries use standard logging.
    """
    _validate_thresholds(lower, upper, inside, outside)
    source, target = os.fspath(input_file), os.fspath(output_file)
    if os.path.lexists(target) and not overwrite:
        raise FileExistsError(f"Output already exists: {target}. Use --overwrite to replace it")
    if not os.path.isfile(source):
        raise FileNotFoundError(f"Input image is not a file: {source}")
    logger.info("Reading input image: %s", source)
    image = sitk.ReadImage(source)
    _log_image_info("Input", source, image)
    output = threshold_image(image, lower, upper, inside, outside)
    _log_label_statistics(output, image)
    logger.info("Writing output image: %s", target)
    sitk.WriteImage(output, target)
    _log_image_info("Output", target, output)
    logger.info("Completed: %s", target)
    return target


def add_arguments(parser):
    """Retain threshold options and the JSON export/load grammar."""
    parser.add_argument("--json", nargs="?", const="", metavar="FILE",
                        help="Export arguments as JSON (no FILE), or load FILE")
    parser.add_argument("input_file", nargs="?", help="Input NIfTI (*.nii, *.nii.gz)")
    parser.add_argument("output_file", nargs="?", help="Output NIfTI (*.nii, *.nii.gz)")
    parser.add_argument("--lower", "-l", type=int, default=250, metavar="VAL")
    parser.add_argument("--upper", "-u", type=int, default=3000, metavar="VAL")
    parser.add_argument("--inside", "-i", type=validate_integer_range(0, 255), default=127)
    parser.add_argument("--outside", "-o", type=validate_integer_range(0, 255), default=0)
    parser.add_argument("--overwrite", "-ow", action="store_true",
                        help="Permit replacement of an existing output")
    parser.add_argument("--quiet", "-q", action="store_true",
                        help="Suppress INFO diagnostics; retain warnings/errors and JSON output")


def _load_arguments(parser, argv):
    args = parser.parse_args(argv)
    if args.json:
        if not args.json.endswith(".json"):
            parser.error("JSON file must have .json extension")
        config = load_config_from_json(args.json)
        if not isinstance(config, dict):
            parser.error("JSON configuration must be an object")
        # Preserve actual historical precedence, including explicit default values.
        for key, value in config.items():
            if key != "json" and hasattr(args, key):
                if getattr(args, key) == parser.get_default(key):
                    setattr(args, key, value)
    for key in ("lower", "upper", "inside", "outside"):
        value = getattr(args, key)
        if isinstance(value, bool) or not isinstance(value, int):
            parser.error(f"{key} must be an integer")
    for key in ("overwrite", "quiet"):
        if not isinstance(getattr(args, key), bool):
            parser.error(f"{key} must be a boolean")
    if not (0 <= args.inside <= 255 and 0 <= args.outside <= 255):
        parser.error("Inside and outside values must be between 0 and 255")
    if args.json != "":
        for key in ("input_file", "output_file"):
            path = getattr(args, key)
            if not isinstance(path, str) or not path:
                parser.error("input_file and output_file are required paths")
            if not path.lower().endswith((".nii", ".nii.gz")):
                parser.error(f"{key} must end with .nii or .nii.gz")
    return args


def main(argv=None):
    """Resolve CLI/configuration, report diagnostics, and return an exit status."""
    parser = argparse.ArgumentParser(
        prog="ogo threshold-image",
        description="Inclusive binary thresholding of integer NIfTI images. "
                    "Defaults: lower=250, upper=3000, inside=127, outside=0. "
                    "Output is UInt8; geometry is preserved.",
        epilog="JSON values replace CLI values that equal their defaults, even when "
               "explicitly supplied. Use nondefault CLI values to override JSON. "
               "Export with: ogo threshold-image input.nii.gz output.nii.gz --json. "
               "Root --quiet/--verbose precede the command. -o means outside, not overwrite.",
    )
    add_arguments(parser)
    try:
        args = _load_arguments(parser, argv)
    except (json.JSONDecodeError, UnicodeError) as error:
        parser.error(f"Invalid JSON configuration: {error}")
    except OSError as error:
        logger.error("Cannot read JSON configuration: %s", error)
        logger.debug("Configuration read failed", exc_info=True)
        return 1
    if args.json == "":
        save_config_to_json(args, None)
        return 0
    previous_level = logger.level
    if args.quiet:
        logger.setLevel(logging.WARNING)
    try:
        threshold_image_file(args.input_file, args.output_file, args.lower, args.upper,
                             args.inside, args.outside, args.overwrite)
    except (OSError, RuntimeError, ValueError) as error:
        logger.error("Thresholding failed: %s", error)
        logger.debug("Thresholding failure details", exc_info=True)
        return 1
    finally:
        logger.setLevel(previous_level)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

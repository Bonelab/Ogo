"""Integer threshold results, metadata, configuration, and installed behavior."""

import io
import json
import re

import numpy as np
import pytest
import SimpleITK as sitk

from ogo.cli.ImageThreshold import threshold_image, threshold_image_file
from ogo.util.cli_tools import print_image_info


@pytest.fixture
def segmentation(tmp_path):
    values = np.array([249, 250, 251, 2999, 3000, 3001], dtype=np.int16)
    image = sitk.GetImageFromArray(np.tile(values, (2, 2, 1)))
    image.SetSpacing((0.75, 1.25, 2.5))
    image.SetOrigin((11.0, -7.0, 3.0))
    image.SetDirection((0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0))
    source = tmp_path / "input.nii.gz"
    sitk.WriteImage(image, str(source))
    return source


@pytest.mark.parametrize("dtype", [np.int8, np.uint8, np.int16, np.uint16, np.int32, np.uint32])
def test_reusable_threshold_includes_boundaries_and_preserves_geometry(dtype, capsys):
    data = np.tile(np.array([9, 10, 11, 19, 20, 21], dtype=dtype), (2, 2, 1))
    image = sitk.GetImageFromArray(data)
    image.SetSpacing((0.75, 1.25, 2.5))
    image.SetOrigin((11.0, -7.0, 3.0))
    image.SetDirection((0.0, -1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0))
    output = threshold_image(image, lower=10, upper=20, inside=5, outside=2)
    np.testing.assert_array_equal(sitk.GetArrayFromImage(output), np.tile([2, 5, 5, 5, 5, 2], (2, 2, 1)))
    np.testing.assert_array_equal(sitk.GetArrayFromImage(image), data)
    assert output.GetPixelID() == sitk.sitkUInt8
    assert output.GetSize() == image.GetSize()
    assert output.GetSpacing() == image.GetSpacing()
    assert output.GetOrigin() == image.GetOrigin()
    assert output.GetDirection() == image.GetDirection()
    assert capsys.readouterr() == ("", "")


@pytest.mark.parametrize("dtype,values", [
    (np.uint8, [0, 1, 10, 100, 254, 255]),
    (np.int8, [-128, -100, -1, 0, 100, 127]),
])
def test_threshold_clamping_retains_type_limits(dtype, values, caplog):
    image = sitk.GetImageFromArray(np.tile(np.array(values, dtype=dtype), (2, 2, 1)))
    output = threshold_image(image, lower=-1000, upper=1000, inside=1)
    np.testing.assert_array_equal(sitk.GetArrayFromImage(output), np.ones((2, 2, 6), dtype=np.uint8))
    assert "Adjusted to" in caplog.text


@pytest.mark.parametrize("dtype", [np.float32, np.float64, np.int64, np.uint64])
def test_unsupported_types_are_not_silently_converted(dtype):
    image = sitk.GetImageFromArray(np.zeros((2, 2, 2), dtype=dtype))
    with pytest.raises(ValueError, match="Unsupported input pixel type"):
        threshold_image(image)


@pytest.mark.parametrize("options", [
    {"lower": 11, "upper": 10}, {"inside": -1}, {"outside": 256},
    {"lower": 1.5}, {"inside": True},
])
def test_direct_invalid_parameters_raise_before_writing(segmentation, tmp_path, options):
    target = tmp_path / "output.nii.gz"
    with pytest.raises(ValueError):
        threshold_image_file(segmentation, target, **options)
    assert not target.exists()


def test_interval_outside_type_range_fails():
    image = sitk.GetImageFromArray(np.zeros((2, 2, 2), dtype=np.uint8))
    with pytest.raises(ValueError, match="does not intersect"):
        threshold_image(image, lower=400, upper=500)


def test_default_file_result_and_metadata(run_installed_command, segmentation, tmp_path):
    target = tmp_path / "output.nii.gz"
    original = segmentation.read_bytes()
    result = run_installed_command("ogo", "threshold-image", segmentation, target)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""
    output, source = sitk.ReadImage(str(target)), sitk.ReadImage(str(segmentation))
    np.testing.assert_array_equal(sitk.GetArrayFromImage(output), np.tile([0, 127, 127, 127, 127, 0], (2, 2, 1)))
    for getter in ("GetSize", "GetSpacing", "GetOrigin", "GetDirection"):
        assert getattr(output, getter)() == getattr(source, getter)()
    assert output.GetPixelID() == sitk.sitkUInt8
    assert segmentation.read_bytes() == original
    assert "Input image:" in result.stderr and "Output image:" in result.stderr
    assert "Label Statistics:" in result.stderr
    assert "16-bit signed integer" in result.stderr
    assert "8-bit unsigned integer" in result.stderr
    for label, expected in (("dim", [6, 2, 2]), ("element size in mm", [0.75, 1.25, 2.5]),
                            ("origin in mm", [11.0, -7.0, 3.0])):
        line = next(line for line in result.stderr.splitlines() if f"!> {label} " in line)
        numbers = re.findall(r"-?\d+(?:\.\d+)?", line.split(label, 1)[1])
        assert list(map(float, numbers)) == expected
    lines = result.stderr.splitlines()
    start = next(i for i, line in enumerate(lines) if "Direction matrix" in line)
    matrix = [float(n) for line in lines[start + 1:start + 4]
              for n in re.findall(r"-?\d+\.\d+", line)]
    assert matrix == list(source.GetDirection())


def test_shared_image_formatter_default_output_is_preserved(segmentation, capsys):
    image = sitk.ReadImage(str(segmentation))
    print_image_info(segmentation, image)
    original = capsys.readouterr()
    stream = io.StringIO()
    print_image_info(segmentation, image, stream=stream)
    assert capsys.readouterr() == ("", "")
    assert original.err == ""
    assert stream.getvalue() == original.out


@pytest.mark.parametrize("interface", ["python", "cli"])
def test_overwrite_permission_is_required_and_explicit(
    run_installed_command, segmentation, tmp_path, monkeypatch, interface,
):
    target = tmp_path / "output.nii.gz"
    target.write_bytes(b"existing result")
    original = segmentation.read_bytes()
    def no_input(*args):
        pytest.fail("Thresholding must not prompt")
    monkeypatch.setattr("builtins.input", no_input)
    if interface == "python":
        with pytest.raises(FileExistsError):
            threshold_image_file(segmentation, target)
    else:
        result = run_installed_command("ogo", "threshold-image", segmentation, target)
        assert result.returncode == 1
        assert result.stdout == ""
        assert "--overwrite" in result.stderr
    assert target.read_bytes() == b"existing result"
    if interface == "python":
        assert threshold_image_file(segmentation, target, overwrite=True) == str(target)
    else:
        result = run_installed_command("ogo", "--quiet", "threshold-image", segmentation, target, "--overwrite")
        assert result.returncode == 0, result.stderr
        assert result.stdout == result.stderr == ""
    assert sitk.ReadImage(str(target)).GetPixelID() == sitk.sitkUInt8
    assert segmentation.read_bytes() == original


@pytest.mark.parametrize("failure", ["missing", "corrupt", "write", "float"])
def test_operational_failures_return_one(run_installed_command, segmentation, tmp_path, failure):
    source, target = segmentation, tmp_path / "output.nii.gz"
    if failure == "missing":
        source = tmp_path / "absent.nii.gz"
    elif failure == "corrupt":
        source = tmp_path / "corrupt.nii.gz"
        source.write_bytes(b"invalid image")
    elif failure == "write":
        target = tmp_path / "missing-directory" / "output.nii.gz"
    else:
        source = tmp_path / "float.nii.gz"
        sitk.WriteImage(sitk.GetImageFromArray(np.zeros((2, 2, 2), dtype=np.float32)), str(source))
    result = run_installed_command("ogo", "threshold-image", source, target)
    assert result.returncode == 1
    assert result.stdout == ""
    assert "[ERROR]" in result.stderr
    assert not target.exists()


@pytest.mark.parametrize("options,status", [
    (["--lower", "4000", "--upper", "3000"], 1),
    (["--inside", "256"], 2), (["--outside", "-1"], 2),
    (["--lower", "nan"], 2),
])
def test_invalid_cli_thresholds(run_installed_command, segmentation, tmp_path, options, status):
    target = tmp_path / "output.nii.gz"
    result = run_installed_command("ogo", "threshold-image", segmentation, target, *options)
    assert result.returncode == status
    assert result.stdout == ""
    assert not target.exists()


def test_json_export_roundtrip_is_requested_stdout(run_installed_command, segmentation, tmp_path):
    target = tmp_path / "output.nii.gz"
    result = run_installed_command("ogo", "--quiet", "threshold-image", segmentation, target, "--json")
    assert result.returncode == 0
    assert result.stderr == ""
    config = json.loads(result.stdout)
    assert config == dict(input_file=str(segmentation), output_file=str(target), lower=250,
                          upper=3000, inside=127, outside=0, overwrite=False, quiet=False)
    assert not target.exists()
    path = tmp_path / "config.json"
    path.write_text(result.stdout)
    result = run_installed_command("ogo", "threshold-image", "--json", path)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""
    np.testing.assert_array_equal(sitk.GetArrayFromImage(sitk.ReadImage(str(target))),
                                  np.tile([0, 127, 127, 127, 127, 0], (2, 2, 1)))


@pytest.mark.parametrize("cli_options,expected", [
    ([], [0, 127, 127, 0, 0, 0]),
    (["--upper", "3000"], [0, 127, 127, 0, 0, 0]),
    (["--upper", "4000"], [0, 127, 127, 127, 127, 127]),
])
def test_json_preserves_historical_default_equality_precedence(
    run_installed_command, segmentation, tmp_path, cli_options, expected,
):
    target = tmp_path / "output.nii.gz"
    path = tmp_path / "config.json"
    path.write_text(json.dumps(dict(input_file=str(segmentation), output_file=str(target), upper=999,
                                    quiet=True, unknown_key="ignored as before")))
    result = run_installed_command("ogo", "threshold-image", "--json", path, *cli_options)
    assert result.returncode == 0, result.stderr
    assert result.stdout == result.stderr == ""
    np.testing.assert_array_equal(sitk.GetArrayFromImage(sitk.ReadImage(str(target))), np.tile(expected, (2, 2, 1)))


@pytest.mark.parametrize("content,status", [
    ('{', 2), ('[]', 2), ('{"inside": 256}', 2), ('{"lower": 1.5}', 2),
    ('{"overwrite": "yes"}', 2), ('{"quiet": 1}', 2), (None, 1),
])
def test_json_failures_are_meaningful(run_installed_command, segmentation, tmp_path, content, status):
    path, target = tmp_path / "config.json", tmp_path / "output.nii.gz"
    if content is not None:
        path.write_text(content)
    result = run_installed_command("ogo", "threshold-image", segmentation, target, "--json", path)
    assert result.returncode == status
    assert result.stdout == ""
    assert result.stderr
    assert not target.exists()


@pytest.mark.parametrize("quiet_options", [["--quiet"], ["-q"]])
def test_command_quiet_retains_warnings(run_installed_command, segmentation, tmp_path, quiet_options):
    target = tmp_path / "output.nii.gz"
    result = run_installed_command("ogo", "threshold-image", segmentation, target,
                                   "--inside", "1", "--outside", "1", *quiet_options)
    assert result.returncode == 0, result.stderr
    assert result.stdout == ""
    assert "[INFO]" not in result.stderr
    assert "[WARNING] Inside and outside values are equal" in result.stderr
    np.testing.assert_array_equal(sitk.GetArrayFromImage(sitk.ReadImage(str(target))), np.ones((2, 2, 6)))


def test_json_explicit_overwrite_is_permission(run_installed_command, segmentation, tmp_path):
    target, config = tmp_path / "output.nii.gz", tmp_path / "config.json"
    target.write_bytes(b"existing result")
    config.write_text(json.dumps(dict(input_file=str(segmentation), output_file=str(target),
                                     overwrite=True, quiet=True)))
    result = run_installed_command("ogo", "threshold-image", "--json", config)
    assert result.returncode == 0, result.stderr
    assert result.stdout == result.stderr == ""
    assert sitk.ReadImage(str(target)).GetPixelID() == sitk.sitkUInt8


def test_threshold_does_not_import_helper_or_vtk(run_python, segmentation, tmp_path):
    target = tmp_path / "output.nii.gz"
    code = """
import importlib.abc
import sys
class BlockUnrelatedImports(importlib.abc.MetaPathFinder):
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in {'vtk', 'vtkmodules', 'vtkbone', 'scipy'} or fullname == 'ogo.util.Helper':
            raise ModuleNotFoundError('Unrelated import blocked: ' + fullname)
sys.meta_path.insert(0, BlockUnrelatedImports())
from ogo.cli.cli import main
raise SystemExit(main(sys.argv[1:]))
"""
    result = run_python("-c", code, "--quiet", "threshold-image", segmentation, target)
    assert result.returncode == 0, result.stderr
    assert result.stdout == result.stderr == ""
    assert target.exists()

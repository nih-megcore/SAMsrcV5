from __future__ import annotations

import os
from pathlib import Path
import shutil
import subprocess

import nibabel as nib
import numpy as np
import pytest


pytestmark = pytest.mark.unit
BIN = Path(__file__).resolve().parents[2] / "bin"

AFFINE = np.array([
    [0, -2.5, 0, -20.25],
    [0, 0, 2.5, 12.5],
    [2.5, 0, 0, 3.75],
    [0, 0, 0, 1],
])


@pytest.fixture(params=["NIFTIPeak", "NIFTIPeak-c"])
def command(request, tmp_path):
    executable = BIN / request.param
    if request.param == "NIFTIPeak-c" and not executable.is_file():
        pytest.skip("build NIFTIPeak-c with SAM_ENABLE_NIFTIPEAK_C=1")

    def run(*args, success=True):
        env = os.environ.copy()
        env.update(HOME=str(tmp_path), USERPROFILE=str(tmp_path))
        for key in ("ds", "param", "imagedir"):
            env.pop(key, None)
        if request.param == "NIFTIPeak-c":
            env["PATH"] = str(tmp_path)
        result = subprocess.run([executable, *args], cwd=tmp_path, env=env,
                                text=True, capture_output=True)
        assert (result.returncode == 0) == success, result.stdout + result.stderr
        return result

    return run


def test_v5_parameter_lookup_and_scaled_nifti2(command, tmp_path):
    (tmp_path / "subject.ds").mkdir()
    image_dir = tmp_path / "images"
    image_dir.mkdir()
    (tmp_path / "analysis.param").write_text("%include imaging.param\nModel Nolte\n")
    (tmp_path / "imaging.param").write_text("ImageDirectory images\nOutName spikes\n")
    data = np.zeros((7, 7, 7), dtype=np.int16)
    data[3, 2, 5] = 5  # Last interior plane.
    data[4, 2, 5] = 5  # Same value, later in voxel order.
    data[2, 4, 3] = 4
    data[2, 1, 2] = -20
    data[0, 5, 5] = 30  # Boundary voxels aren't candidates.
    image = nib.Nifti2Image(data, AFFINE)
    image.header.set_xyzt_units("mm")
    image.header.set_slope_inter(2, 0)
    nib.save(image, image_dir / "subject,spikes.nii.gz")

    args = ("-r", "subject", "-m", "analysis.param", "-o_SAMdir", "peaks")
    command(*args, "-t", "1", "-n", "1")
    targets = tmp_path / "peaks" / "Max" / "subject,spikes.max"
    overlay_path = targets.with_suffix(".peaks.nii.gz")
    np.testing.assert_allclose(np.loadtxt(targets), [2.5, 2.525, 1.125, 10])
    overlay = nib.load(overlay_path)
    assert isinstance(overlay, nib.Nifti2Image)
    np.testing.assert_allclose(overlay.affine, AFFINE)
    expected = np.zeros(data.shape)
    expected[3, 2, 5] = 10
    np.testing.assert_array_equal(overlay.get_fdata(), expected)

    if shutil.which("3dinfo") and shutil.which("3dmaskdump"):
        info = subprocess.check_output(["3dinfo", "-n4", overlay_path], text=True)
        assert [int(value) for value in info.split()] == [7, 7, 7, 1]
        values = subprocess.check_output(
            ["3dmaskdump", "-quiet", "-noijk", "-ibox", "3", "2", "5", overlay_path],
            text=True,
        )
        assert float(values) == 10

    command(*args, "-t", "100")
    assert targets.read_text() == ""
    assert np.count_nonzero(nib.load(overlay_path).get_fdata()) == 0


def test_explicit_image_uses_absolute_radius_and_qform(command, tmp_path):
    (tmp_path / "subject.ds").mkdir()
    sam_input = tmp_path / "input"
    sam_input.mkdir()
    data = np.zeros((7, 7, 7), dtype=np.float32)
    data[2, 2, 2] = -8
    data[4, 2, 2] = 5
    data[5, 5, 5] = 4
    image = nib.Nifti1Image(data, AFFINE)
    image.set_qform(AFFINE, code=1)
    image.set_sform(None, code=0)
    nib.save(image, sam_input / "explicit.nii")

    args = ("-r", "subject.ds", "-i", "explicit", "--InputSAMDirectory", "input", "-p")
    command(*args, "-s", "0.6", "-t", "-2")
    targets = tmp_path / "subject.ds" / "SAM" / "Max" / "explicit.max"
    rows = np.loadtxt(targets)
    np.testing.assert_allclose(rows, [[1.75, 2.525, .875, 8], [2.5, 3.275, 1.625, 4]])
    overlay = nib.load(targets.with_suffix(".peaks.nii.gz"))
    assert int(overlay.header["sform_code"]) == 0
    np.testing.assert_allclose(overlay.affine, AFFINE, atol=1e-6)
    assert overlay.get_fdata()[2, 2, 2] == 8

    # With the default RMS threshold, the isolated largest peak remains.
    command(*args)
    assert np.loadtxt(targets)[-1] == 8

    # Supplying a parameter file switches to the positive local-maximum search.
    (tmp_path / "analysis.param").touch()
    command(*args, "-m", "analysis", "-t", "1")
    np.testing.assert_allclose(np.loadtxt(targets)[:, -1], [5, 4])


def test_scaled_nonfinite_voxels_are_ignored(command, tmp_path):
    (tmp_path / "subject.ds").mkdir()
    volume = tmp_path / "big-endian.nii.gz"
    data = np.full((5, 5, 5), -1, dtype=np.float32)
    data[1, 1, 1] = np.nan
    data[3, 3, 3] = 4
    image = nib.Nifti1Image(data, np.eye(4), header=nib.Nifti1Header(endianness=">"))
    image.header.set_data_dtype(np.float32)
    image.header.set_slope_inter(2, 3)
    nib.save(image, volume)

    command("-r", "subject.ds", "-i", volume, "-t", "-2e0", "-s", "0.1")
    targets = tmp_path / "subject.ds" / "SAM" / "Max" / "big-endian.max"
    np.testing.assert_allclose(np.loadtxt(targets), [.3, -.3, .3, 11])


def test_input_errors_leave_existing_outputs(command, tmp_path):
    (tmp_path / "subject.ds").mkdir()
    path = tmp_path / "volume.nii"
    data = np.zeros((3, 3, 3))
    data[1, 1, 1] = 5
    nib.save(nib.Nifti1Image(data, AFFINE), path)
    args = ("-r", "subject.ds", "-i", path)
    command(*args)
    output = tmp_path / "subject.ds" / "SAM" / "Max" / "volume.max"
    targets = output.read_text()
    assert targets.endswith("\t5\n")
    assert "positive integer" in command(*args, "-n", "0", success=False).stderr
    nib.save(nib.Nifti1Image(np.zeros((3, 3, 3, 2)), AFFINE), path)
    assert "single 3D volume" in command(*args, success=False).stderr
    image = nib.Nifti1Image(data, AFFINE)
    image.set_sform(None, code=0)
    image.set_qform(None, code=0)
    nib.save(image, path)
    assert "spatial transform" in command(*args, success=False).stderr
    assert output.read_text() == targets

"""Find peaks in SAM volumes and export targets and an AFNI overlay."""

from __future__ import annotations

import argparse
from collections import deque
from itertools import product
import math
import os
from pathlib import Path
import sys
import tempfile

import nibabel as nib
import numpy as np
from scipy import ndimage

from .param_editor import ParameterDocument


def _setting_path(path: Path) -> Path:
    return path if path.is_file() else Path(f"{path}.param")


def _settings(args: argparse.Namespace) -> dict[str, str]:
    settings = {name: str(value) for name, value in vars(args).items() if value is not None}
    for key, env in (("DataSet", "ds"), ("param", "param"), ("ImageDirectory", "imagedir")):
        if value := os.environ.get(env):
            settings.setdefault(key, value)

    extra_keys = {
        key.casefold(): key for key in
        ("PeakImage", "Threshold", "NumMaxima", "SearchRadius", "ShowPower")
    }

    def read(path: Path, *, required: bool) -> list[Path]:
        path = _setting_path(path)
        if not required and not path.is_file():
            return []
        includes = []
        for line in ParameterDocument.parse(path.read_text(encoding="utf-8")).lines:
            key, arguments = line.key, line.arguments
            if key is None:
                fields = line.raw.partition("#")[0].split(None, 1)
                if not fields or (key := extra_keys.get(fields[0].casefold())) is None:
                    continue
                arguments = fields[1] if len(fields) == 2 else ""
            if key in ("Verbose", "ShowPower"):
                settings.setdefault(key, "TRUE")
            elif key in ("%include", "DataSet", "ImageDirectory", "InputSAMDirectory",
                          "OutputSAMDirectory", "OutName", "PeakImage", "Threshold",
                          "NumMaxima", "SearchRadius"):
                if not arguments:
                    raise ValueError(f"{path}: {key} requires an argument")
                argument = arguments.split()[0]
                if key == "%include":
                    includes.append(Path(argument))
                else:
                    settings.setdefault(key, argument)
        return includes

    if param := settings.get("param"):
        path = Path(param)
        seen = {_setting_path(path).resolve()}
        includes = deque(read(path, required=True))
        while includes:
            path = includes.popleft()
            resolved = _setting_path(path).resolve()
            if resolved not in seen:
                seen.add(resolved)
                includes.extend(read(path, required=True))
    for directory in (Path.cwd(), Path.home()):
        for name in (".samrc", ".coregrc"):
            read(directory / name, required=False)
    return settings


def _stem(name: str) -> str:
    return name.removesuffix(".nii.gz") if name.endswith(".nii.gz") else name.removesuffix(".nii")


def _image_path(name: Path, directory: Path) -> Path:
    if name.name.endswith((".nii", ".nii.gz")):
        candidates = (name,)
    else:
        candidates = (Path(f"{name}.nii"), Path(f"{name}.nii.gz"))
    for candidate in candidates:
        path = directory / candidate
        if path.is_file():
            return path
    raise ValueError(f"no NIfTI image found for {directory / name}")


def _paths(settings: dict[str, str]) -> tuple[Path, Path]:
    if "DataSet" not in settings or not (settings.get("param") or settings.get("PeakImage")):
        raise ValueError("a dataset (-r) and an image (-i) or parameter file (-m) are required")
    dataset = Path(settings["DataSet"])
    if not dataset.is_dir():
        dataset = Path(f"{dataset}.ds")
    if not dataset.is_dir():
        raise ValueError(f"can't access dataset {dataset}")
    sam = dataset / "SAM"
    input_sam = Path(settings.get("InputSAMDirectory", sam))
    output_sam = Path(settings.get("OutputSAMDirectory", sam))
    image_dir = settings.get("ImageDirectory", "NULL")
    explicit_image = settings.get("PeakImage")
    explicit_path = explicit_image and any(
        separator and separator in explicit_image for separator in (os.sep, os.altsep)
    )
    if explicit_image:
        name = Path(explicit_image)
        directory = Path.cwd() if explicit_path or name.is_absolute() else input_sam
    else:
        out_name = settings.get("OutName", Path(settings["param"]).name.removesuffix(".param"))
        name = Path(f"{dataset.name.removesuffix('.ds')},{out_name}")
        directory = input_sam / "Image"
    if image_dir != "NULL" and not explicit_path and not name.is_absolute():
        directory = Path(image_dir)
    return _image_path(name, directory), output_sam / "Max"


def _radius_peaks(scores: np.ndarray, affine_mm: np.ndarray, radius: float) -> np.ndarray:
    linear = affine_mm[:3, :3]
    limits = np.minimum(
        np.asarray(scores.shape) - 1,
        np.ceil(radius * np.linalg.norm(np.linalg.inv(linear), axis=1)),
    ).astype(int)
    offsets = np.ogrid[tuple(slice(-n, n + 1) for n in limits)]
    distance = sum(sum(row[axis] * offsets[axis] for axis in range(3)) ** 2 for row in linear)
    footprint = distance <= radius * radius * (1 + 1e-12)
    return scores == ndimage.maximum_filter(scores, footprint=footprint, mode="constant")


def _kernel_peaks(scores: np.ndarray) -> np.ndarray:
    centers = scores[1:-1, 1:-1, 1:-1]
    local = centers == ndimage.maximum_filter(scores, size=3, mode="constant")[1:-1, 1:-1, 1:-1]
    ni, nj, nk = scores.shape
    # An equal neighbor earlier in the historical i-fastest scan wins the tie.
    for dk, dj, di in product(range(3), repeat=3):
        if (dk, dj, di) == (1, 1, 1):
            break
        local &= centers > scores[di:ni - 2 + di, dj:nj - 2 + dj, dk:nk - 2 + dk]
    return local


def _peaks(values: np.ndarray, affine_mm: np.ndarray, legacy: bool, threshold: float,
           limit: int, radius: float | None) -> tuple[np.ndarray, np.ndarray]:
    if min(values.shape) < 3:
        return np.empty((0, 3), dtype=int), np.empty(0)
    scores = np.where(np.isfinite(values), np.abs(values) if legacy else values, 0.0)
    if threshold == 0:
        magnitude = np.abs(scores[scores != 0])
        scale = magnitude.max(initial=0)
        threshold = scale * np.sqrt(np.mean((magnitude / scale) ** 2)) if scale else 0
    if legacy:
        radius_mm = radius * 10 if radius is not None else 2 * np.linalg.norm(affine_mm[:3, 2])
        local = _radius_peaks(scores, affine_mm, radius_mm)[1:-1, 1:-1, 1:-1]
        threshold = abs(threshold)
    else:
        local = _kernel_peaks(scores)
    centers = scores[1:-1, 1:-1, 1:-1]
    indices = np.argwhere(local & (centers > 0) & (centers >= threshold)) + 1
    peak_scores = scores[tuple(indices.T)]
    i, j, k = indices.T
    order = np.lexsort((i, j, k, -peak_scores))[:limit]
    return indices[order], peak_scores[order]


def _publish(targets: Path, volume: Path, max_path: Path, overlay_path: Path) -> None:
    # Use the same directory lock as the native command when publishing the pair.
    with (max_path.parent / ".niftipeak.lock").open("a+b") as lock:
        if os.name == "nt":
            import msvcrt

            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_LOCK, 1)
        else:
            import fcntl

            fcntl.flock(lock.fileno(), fcntl.LOCK_EX)
        for path in (max_path, overlay_path):
            if path.is_dir():
                raise IsADirectoryError(path)
        previous = volume.with_name("previous-overlay.nii.gz")
        had_overlay = overlay_path.exists() or overlay_path.is_symlink()
        if had_overlay:
            overlay_path.replace(previous)
        try:
            volume.replace(overlay_path)
            targets.replace(max_path)
        except OSError:
            if had_overlay:
                previous.replace(overlay_path)
            else:
                overlay_path.unlink(missing_ok=True)
            raise


def _export(image_path: Path, output_dir: Path, settings: dict[str, str]) -> None:
    legacy = "param" not in settings
    limit = int(settings.get("NumMaxima", 10 if legacy else 50))
    threshold = float(settings.get("Threshold", 0))
    radius = float(settings["SearchRadius"]) if "SearchRadius" in settings else None
    if limit < 1 or limit > 2**31 - 1 or not math.isfinite(threshold):
        raise ValueError("the maximum count must be a positive integer and the threshold must be finite")
    if radius is not None and (not legacy or not math.isfinite(radius * 10) or radius <= 0):
        raise ValueError("a positive finite search radius is supported in explicit-image mode without -m")

    image = nib.load(image_path)
    if not isinstance(image, (nib.Nifti1Image, nib.Nifti2Image)):
        raise ValueError(f"{image_path}: expected a NIfTI image")
    shape = image.shape
    if len(shape) < 3 or min(shape[:3]) < 1 or any(n != 1 for n in shape[3:]):
        raise ValueError(f"{image_path}: expected a single 3D volume")
    if image.get_data_dtype().kind not in "iuf" or image.get_data_dtype().itemsize > 8:
        raise ValueError(f"{image_path}: expected a real scalar NIfTI datatype of at most 64 bits")
    affine, code = image.get_sform(coded=True)
    if not code:
        affine, code = image.get_qform(coded=True)
    if not code or not np.isfinite(affine).all() or np.linalg.slogdet(affine[:3, :3])[0] == 0:
        raise ValueError(f"{image_path}: missing or invalid NIfTI spatial transform")
    unit = image.header.get_xyzt_units()[0]
    affine_mm = affine.copy()
    affine_mm[:3] *= {"meter": 1000, "micron": 0.001, "mm": 1, "unknown": 1}[unit]
    values = image.get_fdata(dtype=np.float64, caching="unchanged").reshape(shape[:3])
    indices, scores = _peaks(values, affine_mm, legacy, threshold, limit, radius)
    ras_mm = nib.affines.apply_affine(affine_mm, indices)
    target_cm = ras_mm[:, [1, 0, 2]] * [0.1, -0.1, 0.1]

    overlay = np.zeros(shape[:3], dtype=np.float64)
    overlay[tuple(indices.T)] = scores
    overlay_image = type(image)(overlay, image.affine, header=image.header)
    overlay_image.set_data_dtype(np.float64)
    overlay_image.header.set_slope_inter(1, 0)
    overlay_image.header.set_intent("none")
    overlay_image.header.extensions.clear()
    overlay_image.header["cal_min"] = 0
    overlay_image.header["cal_max"] = scores.max(initial=0)

    stem = _stem(image_path.name)
    output_dir.mkdir(parents=True, exist_ok=True)
    max_path = output_dir / f"{stem}.max"
    overlay_path = output_dir / f"{stem}.peaks.nii.gz"
    with tempfile.TemporaryDirectory(prefix=".niftipeak-", dir=output_dir) as temporary:
        targets = Path(temporary) / max_path.name
        volume = Path(temporary) / overlay_path.name
        np.savetxt(targets, np.column_stack((target_cm, scores)), fmt=["%.6f"] * 3 + ["%.17g"], delimiter="\t")
        nib.save(overlay_image, volume)
        _publish(targets, volume, max_path, overlay_path)
    if settings.get("Verbose"):
        print(f"Saved {len(scores)} peaks to {max_path} and {overlay_path}")


def main() -> None:
    parser = argparse.ArgumentParser(prog="NIFTIPeak", description=__doc__, allow_abbrev=False)
    parser.add_argument("-r", "--DataSet", "--dataset_name", dest="DataSet", metavar="DATASET")
    parser.add_argument("-m", "--param", "--parameter_name", metavar="PARAM")
    parser.add_argument("-i", "--PeakImage", "--image_name", dest="PeakImage", metavar="IMAGE")
    parser.add_argument("-i_SAMdir", "--InputSAMDirectory", dest="InputSAMDirectory", metavar="SAMDIR")
    parser.add_argument("-o_SAMdir", "--OutputSAMDirectory", dest="OutputSAMDirectory", metavar="SAMDIR")
    parser.add_argument("-o", "--ImageDirectory", dest="ImageDirectory", metavar="DIRECTORY")
    parser.add_argument("-N", "--OutName", dest="OutName", metavar="NAME")
    parser.add_argument("-t", "--Threshold", "--image_threshold", dest="Threshold", metavar="VALUE")
    parser.add_argument("-n", "--NumMaxima", "--number_of_maxima", dest="NumMaxima", metavar="COUNT")
    parser.add_argument("-s", "--SearchRadius", "--search_radius", dest="SearchRadius", metavar="CM")
    parser.add_argument("-p", "--ShowPower", "--list_value", dest="ShowPower", action="store_true", default=None)
    parser.add_argument("-v", "--verbose", dest="Verbose", action="store_true", default=None)
    # argparse otherwise treats a separate negative scientific literal as a flag.
    arguments = sys.argv[1:]
    numeric_flags = {"-t", "--Threshold", "--image_threshold", "-s", "--SearchRadius", "--search_radius"}
    for index in range(len(arguments) - 2, -1, -1):
        if arguments[index] in numeric_flags and arguments[index + 1].startswith("-"):
            try:
                float(arguments[index + 1])
            except ValueError:
                continue
            arguments[index:index + 2] = [f"{arguments[index]}={arguments[index + 1]}"]
    try:
        settings = _settings(parser.parse_args(arguments))
        _export(*_paths(settings), settings)
    except (OSError, ValueError, nib.filebasedimages.ImageFileError, nib.spatialimages.HeaderDataError) as error:
        parser.exit(1, f"NIFTIPeak: {error}\n")


if __name__ == "__main__":
    main()

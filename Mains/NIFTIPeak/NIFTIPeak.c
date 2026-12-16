// NIFTIPeak -- find volumetric SAM peaks and export SAM targets and a NIfTI overlay.
// Original peak finder by Stephen E. Robinson, NIMH MEG Core Facility.

#include <nifti2_io.h>
#include <errno.h>
#include <limits.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <sys/file.h>
#endif
#include "samlib.h"
#include "sam_parse.h"

#define MINOR_REV 3

typedef struct {
    size_t index;
    double value;
} Peak;

typedef struct {
    int64_t dim[3];
    int64_t limit[3];
    nifti_dmat44 affine;
    double radius_squared;
    int legacy;
} Neighborhood;

static char *staging_dir;
static char *staging_targets;
static char *staging_overlay;
static char *previous_overlay;

static void cleanup_staging(void)
{
    if (staging_targets != NULL)
        remove(staging_targets);
    if (staging_overlay != NULL)
        remove(staging_overlay);
    if (previous_overlay != NULL)
        remove(previous_overlay);
    if (staging_dir != NULL)
        rmdir(staging_dir);
}

static const char *basename_of(const char *path)
{
    const char *name = strrchr(path, '/');
#ifdef _WIN32
    const char *backslash = strrchr(path, '\\');
    if (backslash != NULL && (name == NULL || backslash > name))
        name = backslash;
#endif
    return name == NULL ? path : name + 1;
}

static int ends_with(const char *name, const char *suffix)
{
    size_t length = strlen(name);
    size_t suffix_length = strlen(suffix);
    return length >= suffix_length && strcmp(name + length - suffix_length, suffix) == 0;
}

static char *concat(const char *first, const char *second, const char *third)
{
    size_t length = strlen(first) + strlen(second) + strlen(third);
    char *text = new_string(length);
    snprintf(text, length + 1, "%s%s%s", first, second, third);
    return text;
}

static char *string_parameter(char *key)
{
    PARM *param = get_parm(key);
    return param->set ? param->ptr : NULL;
}

static double double_parameter(char *key)
{
    PARM *param = get_parm(key);
    return param->set ? *(double *)param->ptr : 0;
}

static char *find_image(const PARMINFO *params, char *image, char *out_name, char *input_sam)
{
    char *base;
    int image_directory = strcmp(params->DirName, "NULL") != 0;

    if (image == NULL) {
        const char *dataset = basename_of(params->DataSetName);
        char *stem = copy_string((char *)dataset);
        if (ends_with(stem, ".ds"))
            stem[strlen(stem) - 3] = '\0';
        base = concat(image_directory ? params->DirName : input_sam,
                      image_directory ? "/" : "/Image/",
                      concat(stem, ",", out_name == NULL ? basename_of(params->ParmName) : out_name));
    } else if (image != basename_of(image)
#ifdef _WIN32
               || (strlen(image) > 1 && image[1] == ':')
#endif
    ) {
        base = image;
    } else {
        base = concat(image_directory ? params->DirName : input_sam, "/", image);
    }

    if (ends_with(base, ".nii") || ends_with(base, ".nii.gz")) {
        if (fileexists(base))
            return base;
    } else {
        char *path = concat(base, "", ".nii");
        if (fileexists(path))
            return path;
        free(path);
        path = concat(base, "", ".nii.gz");
        if (fileexists(path))
            return path;
        free(path);
    }
    Cleanup("no NIfTI image found for %s", base);
}

static nifti_dmat44 affine_mm(const nifti_image *image, const char *path)
{
    if (image->sform_code <= 0 && image->qform_code <= 0)
        Cleanup("%s: missing NIfTI spatial transform", path);

    nifti_dmat44 affine = image->sform_code > 0 ? image->sto_xyz : image->qto_xyz;
    double scale = image->xyz_units == NIFTI_UNITS_METER ? 1000.0
                   : image->xyz_units == NIFTI_UNITS_MICRON ? 0.001 : 1.0;
    for (int row = 0; row < 3; row++) {
        for (int col = 0; col < 4; col++) {
            affine.m[row][col] *= scale;
            if (!isfinite(affine.m[row][col]))
                Cleanup("%s: invalid NIfTI spatial transform", path);
        }
    }
    if (nifti_dmat44_inverse(affine).m[3][3] != 1)
        Cleanup("%s: singular NIfTI spatial transform", path);
    return affine;
}

static int real_scalar(int type)
{
    switch (type) {
        case DT_INT8: case DT_UINT8: case DT_INT16: case DT_UINT16:
        case DT_INT32: case DT_UINT32: case DT_INT64: case DT_UINT64:
        case DT_FLOAT32: case DT_FLOAT64:
            return 1;
        default:
            return 0;
    }
}

static double sample(int datatype, const void *data, size_t index)
{
    switch (datatype) {
        case DT_INT8:    return ((const int8_t *)data)[index];
        case DT_UINT8:   return ((const uint8_t *)data)[index];
        case DT_INT16:   return ((const int16_t *)data)[index];
        case DT_UINT16:  return ((const uint16_t *)data)[index];
        case DT_INT32:   return ((const int32_t *)data)[index];
        case DT_UINT32:  return ((const uint32_t *)data)[index];
        case DT_INT64:   return (double)((const int64_t *)data)[index];
        case DT_UINT64:  return (double)((const uint64_t *)data)[index];
        case DT_FLOAT32: return ((const float *)data)[index];
        case DT_FLOAT64: return ((const double *)data)[index];
        default:        return 0; // datatype is validated before loading data
    }
}

static double *load_scores(const nifti_image *image, const char *path, int legacy, double *rms)
{
    if (!real_scalar(image->datatype) || image->nbyper < 1 || image->nbyper > 8)
        Cleanup("%s: expected a real scalar NIfTI datatype of at most 64 bits", path);
    znzFile stream = znzopen(image->iname, "rb", nifti_is_gzfile(image->iname));
    if (znz_isnull(stream) || znzseek(stream, image->iname_offset, SEEK_SET) < 0)
        Cleanup("%s: can't seek to NIfTI voxels", path);

    double slope = image->scl_slope;
    double intercept = image->scl_inter;
    if (slope == 0 || !isfinite(slope)) {
        slope = 1;
        intercept = 0;
    }
    const size_t block_size = 65536;
    size_t voxels = (size_t)image->nvox;
    size_t bytes_per_voxel = (size_t)image->nbyper;
    void *block = new_array(char, block_size * bytes_per_voxel);
    double *scores = new_array(double, voxels);
    double scale = 0;
    int swap = image->swapsize > 1 && image->byteorder != nifti_short_order();
    // Read through znz to retain NaNs until scaling and validity checks.
    // nifti_image_load replaces nonfinite floats with zero before scaling.
    for (size_t offset = 0; offset < voxels;) {
        size_t count = voxels - offset < block_size ? voxels - offset : block_size;
        if (znzread(block, bytes_per_voxel, count, stream) != count)
            Cleanup("%s: can't read NIfTI voxels", path);
        if (swap)
            nifti_swap_Nbytes((int64_t)count, image->swapsize, block);
        for (size_t n = 0; n < count; n++) {
            double value = sample(image->datatype, block, n) * slope + intercept;
            scores[offset + n] = !isfinite(value) ? 0 : (legacy ? fabs(value) : value);
            scale = fmax(scale, fabs(scores[offset + n]));
        }
        offset += count;
    }
    if (znzclose(stream) != 0)
        Cleanup("%s: can't close NIfTI image", path);
    free(block);

    double sum = 0;
    size_t count = 0;
    if (scale > 0) {
        for (size_t n = 0; n < voxels; n++) {
            if (scores[n] == 0)
                continue;
            double ratio = scores[n] / scale;
            sum += ratio * ratio;
            count++;
        }
    }
    *rms = count == 0 ? 0 : scale * sqrt(sum / (double)count);
    return scores;
}

static double norm3(double x, double y, double z)
{
    return hypot(hypot(x, y), z);
}

static Neighborhood make_neighborhood(const nifti_image *image, nifti_dmat44 affine,
                                      int legacy, double radius)
{
    Neighborhood region = {{image->nx, image->ny, image->nz}, {1, 1, 1}, affine, 0, legacy};
    if (legacy) {
        if (radius == 0)
            radius = 2 * norm3(affine.m[0][2], affine.m[1][2], affine.m[2][2]);
        nifti_dmat44 inverse = nifti_dmat44_inverse(affine);
        for (int axis = 0; axis < 3; axis++) {
            double *row = inverse.m[axis];
            region.limit[axis] = (int64_t)fmin((double)(region.dim[axis] - 1),
                                              ceil(radius * norm3(row[0], row[1], row[2])));
        }
        region.radius_squared = radius * radius * (1 + 1e-12);
    }
    return region;
}

static size_t voxel_index(const Neighborhood *region, int64_t i, int64_t j, int64_t k)
{
    return (size_t)i + (size_t)region->dim[0] * ((size_t)j + (size_t)region->dim[1] * (size_t)k);
}

static int64_t lesser(int64_t a, int64_t b)
{
    return a < b ? a : b;
}

static int within_radius(const Neighborhood *region, int64_t di, int64_t dj, int64_t dk)
{
    double squared = 0;
    for (int row = 0; row < 3; row++) {
        const double *m = region->affine.m[row];
        double distance = m[0] * (double)di + m[1] * (double)dj + m[2] * (double)dk;
        squared += distance * distance;
    }
    return squared <= region->radius_squared;
}

static int is_peak(const double *scores, const Neighborhood *region, int64_t i, int64_t j, int64_t k)
{
    size_t index = voxel_index(region, i, j, k);
    for (int64_t dk = -lesser(k, region->limit[2]); dk <= lesser(region->dim[2] - k - 1, region->limit[2]); dk++) {
        for (int64_t dj = -lesser(j, region->limit[1]); dj <= lesser(region->dim[1] - j - 1, region->limit[1]); dj++) {
            for (int64_t di = -lesser(i, region->limit[0]); di <= lesser(region->dim[0] - i - 1, region->limit[0]); di++) {
                size_t neighbor = voxel_index(region, i + di, j + dj, k + dk);
                if (region->legacy) {
                    if (scores[neighbor] > scores[index] && within_radius(region, di, dj, dk))
                        return 0;
                } else if (scores[neighbor] > scores[index] ||
                           (neighbor < index && scores[neighbor] == scores[index])) {
                    return 0;
                }
            }
        }
    }
    return 1;
}

static int peak_order(const void *left, const void *right)
{
    const Peak *a = left;
    const Peak *b = right;
    if (a->value != b->value)
        return a->value > b->value ? -1 : 1;
    return (a->index > b->index) - (a->index < b->index);
}

static Peak *find_peaks(const double *scores, const Neighborhood *region,
                        double threshold, size_t *count)
{
    size_t capacity = 0;
    Peak *peaks = NULL;
    *count = 0;
    for (int64_t k = 1; k < region->dim[2] - 1; k++) {
        for (int64_t j = 1; j < region->dim[1] - 1; j++) {
            for (int64_t i = 1; i < region->dim[0] - 1; i++) {
                size_t index = voxel_index(region, i, j, k);
                double value = scores[index];
                if (value <= 0 || value < threshold || !is_peak(scores, region, i, j, k))
                    continue;
                if (*count == capacity) {
                    if (capacity > SIZE_MAX / sizeof(Peak) / 2)
                        allocfailed("peak list too large");
                    capacity = capacity == 0 ? 64 : 2 * capacity;
                    peaks = new_block(peaks, Peak, capacity);
                }
                peaks[*count] = (Peak){index, value};
                (*count)++;
            }
        }
    }
    if (*count > 1)
        qsort(peaks, *count, sizeof(*peaks), peak_order);
    return peaks;
}

static void write_targets(const Peak *peaks, size_t count, const Neighborhood *region)
{
    FILE *stream = fileopen(staging_targets, "w");
    size_t ni = (size_t)region->dim[0];
    size_t nj = (size_t)region->dim[1];
    for (size_t p = 0; p < count; p++) {
        size_t index = peaks[p].index;
        double i = (double)(index % ni);
        double j = (double)((index / ni) % nj);
        double k = (double)((index / ni) / nj);
        double ras[3];
        for (int row = 0; row < 3; row++) {
            const double *m = region->affine.m[row];
            ras[row] = m[0] * i + m[1] * j + m[2] * k + m[3];
        }
        if (fprintf(stream, "%.6f\t%.6f\t%.6f\t%.17g\n",
                    0.1 * ras[1], -0.1 * ras[0], 0.1 * ras[2], peaks[p].value) < 0)
            Cleanup("can't write target coordinates");
    }
    if (fclose(stream) != 0)
        Cleanup("can't close target list");
}

static void write_overlay(nifti_image *image, int version, const Peak *peaks, size_t count)
{
    double *overlay = calloc((size_t)image->nvox, sizeof(double));
    if (overlay == NULL)
        allocfailed("peak overlay");
    for (size_t n = 0; n < count; n++)
        overlay[peaks[n].index] = peaks[n].value;

    image->data = overlay;
    image->datatype = DT_FLOAT64;
    image->nbyper = sizeof(double);
    image->swapsize = sizeof(double);
    image->scl_slope = 1;
    image->scl_inter = 0;
    image->cal_min = 0;
    image->cal_max = count == 0 ? 0 : peaks[0].value;
    image->intent_code = NIFTI_INTENT_NONE;
    image->intent_name[0] = '\0';
    image->intent_p1 = image->intent_p2 = image->intent_p3 = 0;
    image->dim[0] = image->ndim = 3;
    for (int axis = 4; axis < 8; axis++)
        image->dim[axis] = 1;
    nifti_free_extensions(image);

    // The high-level writer prefers NIfTI-1 even for an input with a NIfTI-2
    // header. Use the versioned header converter to retain affine precision.
    nifti_1_header header1;
    nifti_2_header header2;
    const void *header;
    size_t header_size;
    if (version == 2) {
        image->nifti_type = NIFTI_FTYPE_NIFTI2_1;
        image->iname_offset = sizeof(header2) + 4;
        if (nifti_convert_nim2n2hdr(image, &header2) != 0)
            Cleanup("can't prepare NIfTI-2 overlay header");
        memcpy(header2.magic, "n+2\0\r\n\032\n", sizeof(header2.magic));
        header = &header2;
        header_size = sizeof(header2);
    } else {
        image->iname_offset = sizeof(header1) + 4;
        if (nifti_convert_nim2n1hdr(image, &header1) != 0)
            Cleanup("can't prepare NIfTI-1 overlay header");
        header = &header1;
        header_size = sizeof(header1);
    }
    znzFile stream = znzopen(staging_overlay, "wb", 1);
    if (znz_isnull(stream))
        Cleanup("can't open NIfTI overlay for writing");
    const unsigned char extender[4] = {0};
    int written = znzwrite(header, 1, header_size, stream) == header_size &&
                  znzwrite(extender, 1, sizeof(extender), stream) == sizeof(extender) &&
                  znzwrite(overlay, sizeof(double), (size_t)image->nvox, stream) == (size_t)image->nvox;
    if (znzclose(stream) != 0 || !written)
        Cleanup("can't write NIfTI overlay");
}

static int move_file(const char *temporary, const char *destination)
{
#ifdef _WIN32
    return MoveFileExA(temporary, destination, MOVEFILE_REPLACE_EXISTING) != 0;
#else
    return rename(temporary, destination) == 0;
#endif
}

static void publish(const char *output_dir, char *targets_path, char *overlay_path)
{
    char *lock_path = concat(output_dir, "/", ".niftipeak.lock");
    FILE *lock = fileopen(lock_path, "a+b");
#ifdef _WIN32
    HANDLE handle = (HANDLE)_get_osfhandle(_fileno(lock));
    OVERLAPPED offset = {0};
    if (!LockFileEx(handle, LOCKFILE_EXCLUSIVE_LOCK, 0, 1, 0, &offset))
        Cleanup("can't lock %s (Windows error %lu)", lock_path, (unsigned long)GetLastError());
#else
    if (flock(fileno(lock), LOCK_EX) < 0)
        Cleanup("can't lock %s: %s", lock_path, strerror(errno));
#endif
    if (direxists(targets_path) || direxists(overlay_path))
        Cleanup("can't replace an output that names a directory");
    int had_overlay = fileexists(overlay_path);
    if (had_overlay && !move_file(overlay_path, previous_overlay))
        Cleanup("can't stage the previous overlay %s", overlay_path);
    if (!move_file(staging_overlay, overlay_path) || !move_file(staging_targets, targets_path)) {
        if (had_overlay) {
            if (!move_file(previous_overlay, overlay_path)) {
                char *backup = previous_overlay;
                previous_overlay = NULL; // Keep the previous overlay for recovery.
                Cleanup("can't restore %s; previous overlay is at %s", overlay_path, backup);
            }
        } else {
            remove(overlay_path);
        }
        Cleanup("can't publish the output pair for %s", targets_path);
    }
    fclose(lock);
    free(lock_path);
}

static void start_staging(const char *output_dir)
{
    char suffix[64];
    for (int attempt = 0; attempt < 1000; attempt++) {
        snprintf(suffix, sizeof(suffix), "/.niftipeak-%ld-%d", (long)getpid(), attempt);
        char *candidate = concat(output_dir, "", suffix);
        if (mkdir(candidate, 0700) == 0) {
            staging_dir = candidate;
            atexit(cleanup_staging);
            staging_targets = concat(staging_dir, "/", "targets.max");
            staging_overlay = concat(staging_dir, "/", "overlay.nii.gz");
            previous_overlay = concat(staging_dir, "/", "previous-overlay.nii.gz");
            return;
        }
        free(candidate);
        if (errno != EEXIST)
            break;
    }
    Cleanup("can't stage outputs in %s: %s", output_dir, strerror(errno));
}

static void translate_aliases(int argc, char **argv)
{
    const char *aliases[][2] = {
        {"--dataset_name", "--DataSet"}, {"--parameter_name", "--param"},
        {"--image_name", "--PeakImage"}, {"--image_threshold", "--Threshold"},
        {"--number_of_maxima", "--NumMaxima"}, {"--search_radius", "--SearchRadius"},
        {"--list_value", "--ShowPower"},
    };
    for (int argument = 1; argument < argc; argument++)
        for (size_t alias = 0; alias < sizeof(aliases) / sizeof(aliases[0]); alias++)
            if (strcmp(argv[argument], aliases[alias][0]) == 0)
                argv[argument] = (char *)aliases[alias][1];
}

int main(int argc, char **argv)
{
    PARMINFO params;
    reg_usage(argv[0], MINOR_REV, __DATE__);
    reg_std_parm();
    reg_parm("PeakImage");
    reg_parm("Threshold");
    reg_parm("SearchRadius");
    reg_parm("NumMaxima");
    reg_parm("ShowPower");
    reg_parm("ImageDirectory");
    reg_parm("OutName");
    set_parm_help("NumMaxima", "maximum peaks to export (default 10 with -i, 50 with -m)");
    set_parm_help("ShowPower", "legacy flag; SAM target rows always include the peak value");
    translate_aliases(argc, argv);
    do_parse_args(argc, argv);
    get_params(&params);

    char *explicit_image = string_parameter("PeakImage");
    int legacy = !get_parm("param")->set;
    if (params.DataSetName == NULL || (legacy && explicit_image == NULL))
        Cleanup("a dataset (-r) and an image (-i) or parameter file (-m) are required; see -h");
    PARM *arg = get_parm("NumMaxima");
    int limit = arg->set ? *(int *)arg->ptr : (legacy ? 10 : 50);
    double threshold = double_parameter("Threshold");
    double radius = double_parameter("SearchRadius") * 10;
    if (limit < 1 || !isfinite(threshold))
        Cleanup("the maximum count must be a positive integer and the threshold must be finite");
    if (get_parm("SearchRadius")->set && (!legacy || !isfinite(radius) || radius <= 0))
        Cleanup("a positive finite search radius is supported in explicit-image mode without -m");

    size_t path_length = strlen(params.DataSetName) + sizeof("/SAM");
    if (params.InputSAMDirectory != NULL && strlen(params.InputSAMDirectory) >= path_length)
        path_length = strlen(params.InputSAMDirectory) + 1;
    if (params.OutputSAMDirectory != NULL && strlen(params.OutputSAMDirectory) >= path_length)
        path_length = strlen(params.OutputSAMDirectory) + 1;
    if (path_length > INT_MAX)
        Cleanup("SAM directory path is too long");
    char *input_sam = new_string(path_length);
    char *output_sam = new_string(path_length);
    GetSAMPath(input_sam, (int)path_length, &params, SAM_INPUT);
    GetSAMPath(output_sam, (int)path_length, &params, SAM_OUTPUT);
    char *path = find_image(&params, explicit_image, string_parameter("OutName"), input_sam);
    int version;
    void *header = nifti_read_header(path, &version, 1);
    if (header == NULL || (version != 1 && version != 2))
        Cleanup("%s: expected a NIfTI image", path);
    free(header);
    nifti_image *image = nifti_image_read(path, 0);
    if (image == NULL || (image->nifti_type != NIFTI_FTYPE_NIFTI1_1 && image->nifti_type != NIFTI_FTYPE_NIFTI2_1))
        Cleanup("%s: expected a NIfTI image", path);
    if (image->ndim < 3 || image->ndim > 7)
        Cleanup("%s: invalid 3D volume dimensions", path);
    size_t voxel_count = 1;
    for (int axis = 1; axis <= 3; axis++) {
        if (image->dim[axis] < 1 || (uint64_t)image->dim[axis] > SIZE_MAX / sizeof(double) / voxel_count)
            Cleanup("%s: invalid or oversized 3D volume", path);
        voxel_count *= (size_t)image->dim[axis];
    }
    for (int axis = 4; axis <= image->ndim; axis++)
        if (image->dim[axis] != 1)
            Cleanup("%s: expected a single 3D volume", path);
    if (image->nvox != (int64_t)voxel_count)
        Cleanup("%s: inconsistent NIfTI voxel count", path);

    nifti_dmat44 affine = affine_mm(image, path);
    Neighborhood region = make_neighborhood(image, affine, legacy, radius);
    double rms;
    double *scores = load_scores(image, path, legacy, &rms);
    if (threshold == 0)
        threshold = rms;
    if (legacy)
        threshold = fabs(threshold);

    size_t count;
    Peak *peaks = find_peaks(scores, &region, threshold, &count);
    free(scores);
    if (count > (size_t)limit)
        count = (size_t)limit;

    char *output_dir = concat(output_sam, "/", "Max");
    if (makedirs(output_dir) != 0)
        Cleanup("can't create %s: %s", output_dir, strerror(errno));
    char *stem = copy_string((char *)basename_of(path));
    stem[strlen(stem) - (ends_with(stem, ".nii.gz") ? 7 : 4)] = '\0';
    char *prefix = concat(output_dir, "/", stem);
    char *targets_path = concat(prefix, "", ".max");
    char *overlay_path = concat(prefix, "", ".peaks.nii.gz");
    start_staging(output_dir);
    write_targets(peaks, count, &region);
    write_overlay(image, version, peaks, count);
    publish(output_dir, targets_path, overlay_path);
    if (get_parm("verbose")->set)
        printf("Saved %zu peaks to %s and %s\n", count, targets_path, overlay_path);

    nifti_image_free(image);
    free(peaks);
    return 0;
}

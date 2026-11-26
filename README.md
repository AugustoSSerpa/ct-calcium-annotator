# ct-calcium-annotator

A small desktop tool for segmenting calcifications on CT by clicking on them. A click grows
the connected region of voxels at or above an attenuation threshold, limited to a sphere
around the click so the region does not run into adjacent bone. It was written to annotate
intracranial carotid artery calcification on non-contrast head CT, where lesions are small,
numerous and sit next to the skull base, but nothing in it is specific to that anatomy.

It is a research annotation tool, not a medical device.

## Install

Python 3.10 or newer.

```
pip install -r requirements.txt
```

## Use

```
python annotator.py --images path/to/nifti --out path/to/masks
```

`--images` is a folder of `.nii` / `.nii.gz` volumes in Hounsfield units. Cases are read in
alphabetical order, or in the order of `--list` (a text file with one case id per line; the
case id is the file name without the extension). Closing and reopening resumes at the first
case not yet marked done.

| Option | Meaning |
|---|---|
| `--list FILE` | reading order, one case id per line |
| `--case ID` | open this case first |
| `--threshold HU` | initial threshold (default 130) |
| `--radius MM` | initial radius (default 2.0) |

## Controls

| Input | Action |
|---|---|
| Left click (CLICK mode) | grow the connected region ≥ threshold inside the radius |
| Left click / drag (BRUSH mode) | paint only voxels ≥ threshold inside the radius, current slice |
| `b` | toggle CLICK / BRUSH |
| Right click / drag | erase inside the radius, on the current slice and its two immediate neighbours |
| Shift + right click | delete the whole 3D connected component |
| Wheel | change slice |
| Ctrl + wheel | zoom at the cursor |
| Drag (CLICK mode) | pan |
| `r` | reset zoom |
| Up / Down | threshold ± 10 HU |
| Left / Right | radius ∓ 0.5 mm |
| `3` | toggle 3D growing / current slice only |
| `z` | undo |
| `m` | show / hide the mask |
| `w` | cycle window (soft tissue, calcium, bone) |
| `s` | save |
| Enter | mark the case done and go to the next |
| `n` / `p` | next / previous case (saves without marking done) |

The window title shows the case, progress, slice, mode, threshold, radius and current mask
volume.

## Output

In `--out`:

- `<case id>.nii.gz`: binary mask on the grid of the input image.
- `log.csv`: one row per case with `status`, cumulative `seconds` the case was open,
  number of add and delete actions, `volume_ml`, and the `threshold_hu` and `radius_mm` in
  effect at the last save.

## How the growing works

From the clicked voxel (or the densest voxel within 2 pixels, if the click landed just below
the threshold), the tool labels the 26-connected voxels at or above the threshold inside a
sphere of the chosen radius, in millimetres, and keeps the component containing the seed.
In slice-only mode the connectivity and the sphere are restricted to the current slice.

The tool never loads an existing segmentation other than the reader's own saved mask, so it
can be used for blinded reader studies.

## License

MIT

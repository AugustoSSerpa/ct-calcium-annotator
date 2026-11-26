"""Seeded region growing by attenuation threshold, bounded by a sphere around the seed."""
import numpy as np
from scipy import ndimage

CONN26 = np.ones((3, 3, 3), bool)
CONN2D = np.zeros((3, 3, 3), bool)
CONN2D[1] = True


def grow(vol, seed_zyx, thr, radius_mm, spacing_zyx, three_d=True, snap=2):
    """Connected region of voxels >= thr that contains the seed, restricted to a sphere of
    radius_mm around it (keeps the region from leaking into adjacent bone).

    If the clicked voxel is below the threshold, the seed snaps to the densest voxel within
    `snap` pixels in the same slice. Returns (crop slices, boolean mask of the crop) or None.
    """
    z, y, x = (int(v) for v in seed_zyx)
    y0, y1 = max(0, y - snap), min(vol.shape[1], y + snap + 1)
    x0, x1 = max(0, x - snap), min(vol.shape[2], x + snap + 1)
    if vol[z, y, x] < thr:
        win = vol[z, y0:y1, x0:x1]
        dy, dx = np.unravel_index(int(np.argmax(win)), win.shape)
        y, x = y0 + dy, x0 + dx
        if vol[z, y, x] < thr:
            return None
    r = [max(1, int(np.ceil(radius_mm / s))) for s in spacing_zyx]
    if not three_d:
        r[0] = 0
    sl = tuple(slice(max(0, c - k), min(n, c + k + 1)) for c, k, n in zip((z, y, x), r, vol.shape))
    sub = vol[sl]
    zz, yy, xx = np.ogrid[sl[0], sl[1], sl[2]]
    ball = (((zz - z) * spacing_zyx[0]) ** 2 + ((yy - y) * spacing_zyx[1]) ** 2
            + ((xx - x) * spacing_zyx[2]) ** 2) <= radius_mm ** 2
    lab, _ = ndimage.label((sub >= thr) & ball, CONN26 if three_d else CONN2D)
    k = lab[z - sl[0].start, y - sl[1].start, x - sl[2].start]
    return (sl, lab == k) if k else None


def component_at(mask, seed_zyx, snap=2, pad=40):
    """3D connected component of the mask under the click (or within `snap` pixels of it).
    Returns (crop slices, boolean mask of the crop) or None."""
    z, y, x = (int(v) for v in seed_zyx)
    if not mask[z, y, x]:
        y0, x0 = max(0, y - snap), max(0, x - snap)
        win = mask[z, y0:y + snap + 1, x0:x + snap + 1]
        if not win.any():
            return None
        dy, dx = np.argwhere(win)[0]
        y, x = y0 + dy, x0 + dx
    sl = tuple(slice(max(0, c - pad), min(n, c + pad + 1)) for c, n in zip((z, y, x), mask.shape))
    lab, _ = ndimage.label(mask[sl], CONN26)
    return sl, lab == lab[z - sl[0].start, y - sl[1].start, x - sl[2].start]

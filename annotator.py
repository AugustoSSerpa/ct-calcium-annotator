"""Click-to-segment annotator for calcifications on CT (pyqtgraph / Qt).

    python annotator.py --images DIR --out DIR [--list cases.csv] [--case ID]
                        [--threshold 130] [--radius 2.0]

Opens every .nii / .nii.gz volume in --images, one at a time. Masks are written to --out as
NIfTI on the image grid, together with log.csv (time and settings per case). Restarting
resumes at the first case that is not marked done. No reference segmentation is ever loaded,
so the reader stays blinded.

  CLICK mode : left click grows the connected region >= threshold inside the radius
  BRUSH mode : click/drag paints only voxels >= threshold inside the radius, current slice
  b                 toggle CLICK / BRUSH         right button      ERASER: click/drag erases inside the radius, on the current slice and its two immediate neighbours
  Shift + right     delete the whole 3D component
  wheel             change slice                 Ctrl + wheel      zoom at the cursor
  drag (CLICK mode) pan                          r                 reset zoom
  Up / Down         threshold +/- 10 HU          Left / Right      radius -/+ 0.5 mm
  3                 toggle 3D / current slice    z                 undo
  m                 show / hide mask             w                 cycle window
  s                 save                         Enter             mark case done and advance
  n / p             next / previous (saves, does not mark done)
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pyqtgraph as pg
import SimpleITK as sitk
from pyqtgraph.Qt import QtCore, QtWidgets

sys.path.insert(0, str(Path(__file__).resolve().parent))
import region

pg.setConfigOptions(imageAxisOrder="row-major")
WINDOWS = [("soft tissue", 40, 400), ("calcium", 300, 1200), ("bone", 500, 2500)]
LOG_COLS = ["case", "status", "seconds", "n_add", "n_del", "volume_ml", "threshold_hu", "radius_mm", "saved_at"]
DONE, OPEN = "done", "in progress"
Qt = QtCore.Qt


def case_id(path: Path) -> str:
    name = path.name
    return name[:-7] if name.endswith(".nii.gz") else path.stem


def find_cases(images: Path, listing: Path | None) -> dict:
    """{case id: path}, in reading order: the order of --list if given, else alphabetical."""
    files = {case_id(f): f for f in sorted(images.iterdir()) if f.name.endswith((".nii", ".nii.gz"))}
    if listing is None:
        return files
    wanted = pd.read_csv(listing, header=None, dtype=str)[0].str.strip().tolist()
    if wanted and wanted[0] not in files and wanted[0].lower() in ("case", "case_id", "id"):
        wanted = wanted[1:]
    missing = [c for c in wanted if c not in files]
    if missing:
        sys.exit(f"{len(missing)} case(s) in {listing} not found in {images}: {missing[:5]}")
    return {c: files[c] for c in wanted}


class View(pg.ViewBox):
    """Wheel = slice (Ctrl + wheel = zoom); clicks and brush drags are forwarded to the app."""

    def __init__(self, app):
        super().__init__(lockAspect=True, invertY=True, enableMenu=False)
        self.app = app

    def wheelEvent(self, ev, axis=None):
        if ev.modifiers() & Qt.KeyboardModifier.ControlModifier:
            super().wheelEvent(ev, axis)
        else:
            self.app.scroll(1 if ev.delta() > 0 else -1)
            ev.accept()

    def _zyx(self, ev):
        p = self.mapSceneToView(ev.scenePos())
        return self.app.z, int(np.floor(p.y())), int(np.floor(p.x()))

    def mouseClickEvent(self, ev):
        left = ev.button() == Qt.MouseButton.LeftButton
        if not left and not (ev.modifiers() & Qt.KeyboardModifier.ShiftModifier):
            self.app.paint(self._zyx(ev), start=True, erase=True)
        else:
            self.app.click(self._zyx(ev), left)
        ev.accept()

    def mouseDragEvent(self, ev, axis=None):
        if ev.button() == Qt.MouseButton.RightButton:
            self.app.paint(self._zyx(ev), start=ev.isStart(), erase=True)
            ev.accept()
        elif self.app.brush and ev.button() == Qt.MouseButton.LeftButton:
            self.app.paint(self._zyx(ev), start=ev.isStart())
            ev.accept()
        else:
            super().mouseDragEvent(ev, axis)


class App(QtWidgets.QMainWindow):
    def __init__(self, cases: dict, out: Path, start_case=None, threshold=130, radius=2.0):
        super().__init__()
        self.cases, self.ids, self.out = cases, list(cases), Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.log_path = self.out / "log.csv"
        self.log = pd.read_csv(self.log_path, dtype={"case": str}) if self.log_path.exists() else pd.DataFrame(columns=LOG_COLS)
        done = set(self.log[self.log.status == DONE].case)
        pending = [c for c in self.ids if c not in done]
        self.i = self.ids.index(start_case or (pending[0] if pending else self.ids[0]))
        self.thr, self.radius = threshold, radius
        self.three_d, self.show_mask, self.win, self.brush = True, True, 1, False
        glw = pg.GraphicsLayoutWidget()
        self.vb = View(self)
        glw.addItem(self.vb)
        self.im, self.ov = pg.ImageItem(), pg.ImageItem()
        self.vb.addItem(self.im)
        self.vb.addItem(self.ov)
        self.setCentralWidget(glw)
        self.resize(1000, 1040)
        self.load()

    # ---- case -------------------------------------------------------------------
    def load(self):
        self.case = self.ids[self.i]
        self.img = sitk.ReadImage(str(self.cases[self.case]))
        self.vol = sitk.GetArrayFromImage(self.img)
        self.sp = self.img.GetSpacing()[::-1]
        f = self.out / f"{self.case}.nii.gz"
        self.mask = sitk.GetArrayFromImage(sitk.ReadImage(str(f))).astype(bool) if f.exists() else np.zeros(self.vol.shape, bool)
        row = self.log[self.log.case == self.case]
        self.base = {k: float(row[k].iloc[0]) if len(row) else 0.0 for k in ("seconds", "n_add", "n_del")}
        self.status = row.status.iloc[0] if len(row) else OPEN
        self.t0, self.n_add, self.n_del, self.undo = time.time(), 0, 0, []
        self.vox = int(self.mask.sum())
        self.z = int(self.vol.shape[0] * 0.35)
        self.draw()
        self.vb.autoRange(padding=0)

    def save(self, status=None):
        self.status = status or self.status
        out = sitk.GetImageFromArray(self.mask.astype(np.uint8))
        out.CopyInformation(self.img)
        sitk.WriteImage(out, str(self.out / f"{self.case}.nii.gz"), useCompression=True)
        rec = dict(case=self.case, status=self.status, seconds=round(self.base["seconds"] + time.time() - self.t0, 1),
                   n_add=int(self.base["n_add"]) + self.n_add, n_del=int(self.base["n_del"]) + self.n_del,
                   volume_ml=round(self.vox * float(np.prod(self.sp)) / 1000, 6), threshold_hu=self.thr,
                   radius_mm=self.radius, saved_at=time.strftime("%Y-%m-%d %H:%M:%S"))
        self.log = pd.DataFrame(self.log[self.log.case != self.case].to_dict("records") + [rec], columns=LOG_COLS)
        self.log.to_csv(self.log_path, index=False)

    def go(self, step, status=None):
        self.save(status)
        self.i = (self.i + step) % len(self.ids)
        self.load()

    def closeEvent(self, ev):
        self.save()
        ev.accept()

    # ---- drawing ------------------------------------------------------------------
    def draw(self):
        name, lvl, wid = WINDOWS[self.win]
        self.im.setImage(self.vol[self.z], levels=(lvl - wid / 2, lvl + wid / 2), autoLevels=False)
        rgba = np.zeros(self.vol.shape[1:] + (4,), np.uint8)
        if self.show_mask:
            rgba[self.mask[self.z]] = (255, 25, 25, 140)
        self.ov.setImage(rgba, levels=(0, 255), autoLevels=False)
        done = int((self.log.status == DONE).sum())
        self.setWindowTitle(
            f"{self.case}  {self.i + 1}/{len(self.ids)} [{self.status}] | done {done} | slice {self.z + 1}/{self.vol.shape[0]} | "
            f"{'BRUSH' if self.brush else 'CLICK'} | threshold {self.thr} HU | radius {self.radius:.1f} mm | "
            f"{'3D' if self.three_d else 'slice only'} | window {name} | volume {self.vox * float(np.prod(self.sp)):.1f} mm³")

    def _changed(self, sl, before):
        self.undo.append((sl, before))
        self.vox = int(self.mask.sum())
        self.draw()

    # ---- actions --------------------------------------------------------------------
    def scroll(self, step):
        self.z = int(np.clip(self.z + step, 0, self.vol.shape[0] - 1))
        self.draw()

    def _inside(self, zyx):
        return 0 <= zyx[1] < self.vol.shape[1] and 0 <= zyx[2] < self.vol.shape[2]

    def click(self, zyx, left):
        if not self._inside(zyx):
            return
        if left and self.brush:
            return self.paint(zyx, start=True)
        res = region.grow(self.vol, zyx, self.thr, self.radius, self.sp, self.three_d) if left else region.component_at(self.mask, zyx)
        if res is None:
            return
        sl, sub = res
        before = self.mask[sl].copy()
        if left:
            self.mask[sl] |= sub
            self.n_add += 1
        else:
            self.mask[sl] &= ~sub
            self.n_del += 1
        self._changed(sl, before)

    def paint(self, zyx, start=False, erase=False):
        if not self._inside(zyx):
            return
        z, y, x = zyx
        if start:
            za, zb = (max(0, z - 1), min(self.vol.shape[0], z + 2)) if erase else (z, z + 1)
            self.undo.append(((slice(za, zb),), self.mask[za:zb].copy()))
            if erase:
                self.n_del += 1
            else:
                self.n_add += 1
        r = self.radius / self.sp[1]
        y0, y1 = max(0, int(y - r)), min(self.vol.shape[1], int(y + r) + 2)
        x0, x1 = max(0, int(x - r)), min(self.vol.shape[2], int(x + r) + 2)
        yy, xx = np.ogrid[y0:y1, x0:x1]
        disk = (yy - y) ** 2 + (xx - x) ** 2 <= max(r, 0.71) ** 2
        if erase:
            self.mask[max(0, z - 1):z + 2, y0:y1, x0:x1] &= ~disk
        else:
            self.mask[z, y0:y1, x0:x1] |= disk & (self.vol[z, y0:y1, x0:x1] >= self.thr)
        self.vox = int(self.mask.sum())
        self.draw()

    def keyPressEvent(self, ev):
        k = ev.key()
        if k == Qt.Key.Key_Up: self.thr += 10
        elif k == Qt.Key.Key_Down: self.thr = max(50, self.thr - 10)
        elif k == Qt.Key.Key_Right: self.radius += 0.5
        elif k == Qt.Key.Key_Left: self.radius = max(0.5, self.radius - 0.5)
        elif k == Qt.Key.Key_B: self.brush = not self.brush
        elif k == Qt.Key.Key_3: self.three_d = not self.three_d
        elif k == Qt.Key.Key_M: self.show_mask = not self.show_mask
        elif k == Qt.Key.Key_W: self.win = (self.win + 1) % len(WINDOWS)
        elif k == Qt.Key.Key_R: self.vb.autoRange(padding=0)
        elif k == Qt.Key.Key_Z and self.undo:
            sl, prev = self.undo.pop()
            self.mask[sl] = prev
            self.vox = int(self.mask.sum())
        elif k == Qt.Key.Key_S: self.save()
        elif k in (Qt.Key.Key_Return, Qt.Key.Key_Enter): return self.go(1, DONE)
        elif k == Qt.Key.Key_N: return self.go(1)
        elif k == Qt.Key.Key_P: return self.go(-1)
        else: return
        self.draw()


def main():
    ap = argparse.ArgumentParser(description="Click-to-segment annotator for calcifications on CT.")
    ap.add_argument("--images", required=True, type=Path, help="folder with .nii / .nii.gz CT volumes (in HU)")
    ap.add_argument("--out", required=True, type=Path, help="folder for the masks and log.csv")
    ap.add_argument("--list", type=Path, default=None, help="text/CSV file with one case id per line, in reading order")
    ap.add_argument("--case", default=None, help="open this case id first")
    ap.add_argument("--threshold", type=int, default=130, help="initial threshold in HU (default 130)")
    ap.add_argument("--radius", type=float, default=2.0, help="initial radius in mm (default 2.0)")
    a = ap.parse_args()
    cases = find_cases(a.images, a.list)
    if not cases:
        sys.exit(f"No .nii / .nii.gz files in {a.images}")
    if a.case and a.case not in cases:
        sys.exit(f"Case {a.case} not found")
    qt = QtWidgets.QApplication(sys.argv)
    w = App(cases, a.out, a.case, a.threshold, a.radius)
    w.show()
    sys.exit(qt.exec())


if __name__ == "__main__":
    main()

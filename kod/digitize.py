"""digitize.py - pixel-calibrated digitising of points/bars in published figure panels.

Workflow (one panel):
    1. Render the page:   pdftoppm -r 300 -f P -l P -png -singlefile paper.pdf page
    2. Crop the panel:    P = Panel('page.png', box=(x0, y0, x1, y1))     # page pixels
                          P.save_crop('crop.png')  -> look at it (Read tool) to read tick labels
    3. Axes + ticks:      ax = P.find_axes()            # x-axis row, y-axis column (longest dark lines)
                          xt = P.ticks('x'); yt = P.ticks('y')   # tick pixel centres along each axis
       Pair tick pixels with the labelled values you read on the crop, then
                          P.calibrate('x', pix=[...], val=[...], log=False)
                          P.calibrate('y', pix=[...], val=[...])  # least-squares fit; P.cal[axis]['rmse'] in value units
    4. Locate data:       big filled markers: P.blobs(mask=P.gray<100, open_iter=6, min_area=300) -> centroids
                            (opening strips fit lines / error bars; or rgb=(255,0,0), tol=60 for colour)
                          small markers on lines at known x: P.marker_at_x(xpix, rgb, tol=110, halfwin=4,
                            min_w=4, min_h=3) -> candidates (largest first); skip if none (overlap)
                          bar charts: P.bar_heights(row=x_row-8, tol=70, dark_ink=150[, outline=True])
                            -> bars left-to-right with 'top' (px); order = legend order per group
                          single bar:  P.bar_top(x_lo, x_hi, rgb=..., tol=...)
       Pilot accuracy (27 checks vs stated values): median 0.2 % of axis range, max 0.8 % (1.5 % incl.
       rounded text values); unfilled bar tops read ~0.5-1 px low.
                          any pixel: P.to_value(x=..., y=...)
    5. Check:             P.overlay('overlay.png', [(x, y, label), ...]) and inspect it.

All pixel coordinates are in CROP coordinates (0,0 = crop top-left). Uncertainty: report
max(half the marker/line thickness, calibration rmse) converted to value units via P.px_size('y').
Never record a value that you cannot locate in pixels.
"""
import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage


class Panel:
    def __init__(self, page_png, box=None):
        im = Image.open(page_png).convert('RGB')
        if box:
            im = im.crop(box)
        self.im = im
        self.a = np.asarray(im).astype(int)
        self.gray = self.a.mean(axis=2)
        self.cal = {}
        self.axes = None

    def save_crop(self, path):
        self.im.save(path)

    # ---------- axes and ticks ----------
    def find_axes(self, dark=190, min_frac=0.3):
        """x-axis = row with the longest continuous dark run; y-axis = column likewise.
        Returns dict(x_row, x_from, x_to, y_col, y_from, y_to)."""
        d = self.gray < dark
        def longest(v):
            best, s, bl, bs = 0, None, 0, 0
            for i, b in enumerate(list(v) + [False]):
                if b and s is None:
                    s = i
                if not b and s is not None:
                    if i - s > bl:
                        bl, bs = i - s, s
                    s = None
            return bl, bs
        rows = [longest(d[r]) for r in range(d.shape[0])]
        cols = [longest(d[:, c]) for c in range(d.shape[1])]
        # framed plots: several near-equal long lines -> take the bottom-most row and left-most column
        rl = np.array([x[0] for x in rows]); cl = np.array([x[0] for x in cols])
        r = int(np.where(rl >= 0.97 * rl.max())[0].max())
        c = int(np.where(cl >= 0.97 * cl.max())[0].min())
        # axis lines are often 2-4 px thick: take the outermost-bottom / leftmost row/col of the thick line
        self.axes = dict(x_row=r, x_from=rows[r][1], x_to=rows[r][1] + rows[r][0],
                         y_col=c, y_from=cols[c][1], y_to=cols[c][1] + cols[c][0])
        return self.axes

    def set_axes(self, **kw):
        self.axes = dict(kw)
        return self.axes

    def ticks(self, axis, offset=(3, 9), dark=200, side='out', min_run=1):
        """Tick-mark centres along an axis. Looks in a band `offset` px away from the axis line
        (outside by default, 'in' for inward ticks, 'both'). Returns sorted pixel centres."""
        a = self.axes
        d = self.gray < dark
        o0, o1 = offset
        if axis == 'x':
            r = a['x_row']
            bands = []
            if side in ('out', 'both'):
                bands.append(d[r + o0:r + o1, :])
            if side in ('in', 'both'):
                bands.append(d[r - o1:r - o0, :])
            prof = np.zeros(d.shape[1], bool)
            for b in bands:
                prof |= b.all(axis=0) if b.shape[0] else False
            lo, hi = a['x_from'] - 3, a['x_to'] + 3
        else:
            c = a['y_col']
            bands = []
            if side in ('out', 'both'):
                bands.append(d[:, c - o1:c - o0])
            if side in ('in', 'both'):
                bands.append(d[:, c + o0:c + o1])
            prof = np.zeros(d.shape[0], bool)
            for b in bands:
                prof |= b.all(axis=1) if b.shape[1] else False
            lo, hi = a['y_from'] - 3, a['y_to'] + 3
        # darkness profile for sub-pixel (intensity-weighted) centres
        if axis == 'x':
            r = a['x_row']; band = self.gray[r + o0:r + o1, :] if side != 'in' else self.gray[r - o1:r - o0, :]
            w = (255 - band).mean(axis=0)
        else:
            c = a['y_col']; band = self.gray[:, c - o1:c - o0] if side != 'in' else self.gray[:, c + o0:c + o1]
            w = (255 - band).mean(axis=1)
        prof = ndimage.binary_dilation(prof)
        lab, n = ndimage.label(prof)
        out = []
        for k in range(1, n + 1):
            idx = np.where(lab == k)[0]
            if len(idx) >= min_run and lo <= idx.mean() <= hi:
                out.append(round(float((idx * w[idx]).sum() / w[idx].sum()), 2))
        return out

    # ---------- calibration ----------
    def calibrate(self, axis, pix, val, log=False):
        pix = np.asarray(pix, float)
        v = np.log10(val) if log else np.asarray(val, float)
        A = np.vstack([pix, np.ones_like(pix)]).T
        (m, b), *_ = np.linalg.lstsq(A, v, rcond=None)
        pred = m * pix + b
        pred_v = 10 ** pred if log else pred
        rmse = float(np.sqrt(np.mean((pred_v - np.asarray(val, float)) ** 2)))
        self.cal[axis] = dict(m=m, b=b, log=log, rmse=rmse, pix=list(pix), val=list(val))
        return self.cal[axis]

    def _conv(self, axis, p):
        c = self.cal[axis]
        v = c['m'] * p + c['b']
        return 10 ** v if c['log'] else v

    def to_value(self, x=None, y=None):
        return (None if x is None else self._conv('x', x), None if y is None else self._conv('y', y))

    def px_size(self, axis):
        """value units per pixel (linear axes)."""
        return abs(self.cal[axis]['m'])

    def to_pix(self, axis, value):
        c = self.cal[axis]
        v = np.log10(value) if c['log'] else value
        return (v - c['b']) / c['m']

    # ---------- data location ----------
    def color_mask(self, rgb, tol=60):
        return np.sqrt(((self.a - np.array(rgb)) ** 2).sum(axis=2)) < tol

    def blobs(self, rgb=None, tol=60, mask=None, min_area=15, max_area=10 ** 6, region=None, open_iter=0):
        """Centroids of connected regions of a colour (or given mask). region=(x0,y0,x1,y1) limits search.
        open_iter>0 applies binary opening to strip thin lines (connecting segments, error bars)."""
        m = self.color_mask(rgb, tol) if mask is None else mask.copy()
        if region:
            x0, y0, x1, y1 = region
            r = np.zeros_like(m)
            r[y0:y1, x0:x1] = True
            m &= r
        if open_iter:
            m = ndimage.binary_opening(m, iterations=open_iter)
        lab, n = ndimage.label(m)
        out = []
        for k in range(1, n + 1):
            ys, xs = np.where(lab == k)
            if min_area <= len(xs) <= max_area:
                out.append(dict(x=float(xs.mean()), y=float(ys.mean()), area=len(xs),
                                w=int(np.ptp(xs) + 1), h=int(np.ptp(ys) + 1)))
        return out

    def marker_at_x(self, xpix, rgb=None, tol=90, mask=None, halfwin=9, min_w=6, min_h=4, y_lo=0, y_hi=None):
        """For line+marker plots with known x positions: in a column window xpix+-halfwin, find rows where
        the colour is at least min_w px wide (marker body, wider than connecting line / error-bar stem),
        group consecutive rows, drop groups shorter than min_h (error-bar caps), return candidates
        sorted by area: list of dict(y, x, h, area). Caller picks/validates (overlay!)."""
        m = self.color_mask(rgb, tol) if mask is None else mask
        y_hi = y_hi or m.shape[0]
        x0, x1 = int(round(xpix - halfwin)), int(round(xpix + halfwin)) + 1
        sub = m[y_lo:y_hi, x0:x1]
        wid = sub.sum(axis=1)
        lab, n = ndimage.label(wid >= min_w)
        out = []
        for k in range(1, n + 1):
            rows = np.where(lab == k)[0]
            if len(rows) < min_h:
                continue
            ys, xs = np.where(sub[rows[0]:rows[-1] + 1])
            out.append(dict(y=float(ys.mean() + rows[0] + y_lo), x=float(xs.mean() + x0),
                            h=len(rows), area=int(len(xs))))
        return sorted(out, key=lambda d: -d['area'])

    def bar_top(self, x_lo, x_hi, rgb=None, tol=50, mask=None, min_frac=0.6, y_lo=0, y_hi=None):
        """Top edge of a filled bar between columns x_lo..x_hi: first row (from the top) where at least
        min_frac of the inner columns are bar-coloured. Returns (row, bar_columns_center)."""
        m = self.color_mask(rgb, tol) if mask is None else mask
        y_hi = y_hi or m.shape[0]
        sub = m[y_lo:y_hi, x_lo:x_hi]
        frac = sub.mean(axis=1)
        rows = np.where(frac >= min_frac)[0]
        if not len(rows):
            return None
        return float(rows[0] + y_lo), (x_lo + x_hi) / 2

    def bars_on_row(self, row, x_lo=0, x_hi=None, white=225, dark=90, jump=45, min_w=8):
        """Segment coloured (non-white, non-black) pixels on one row into bars, splitting where the
        colour jumps by > `jump` (adjacent bars of different colours). Returns list of
        dict(x0, x1, rgb). Use a row a few px above the x-axis."""
        x_hi = x_hi or self.a.shape[1]
        px = self.a[row, x_lo:x_hi]
        ok = (px.min(axis=1) < white) & (px.max(axis=1) > dark)
        d = np.abs(np.diff(px, axis=0)).max(axis=1)
        stable = ok.copy()
        stable[1:] &= d < 10
        stable[:-1] &= d < 10
        lab, n = ndimage.label(stable)
        runs = []
        for k in range(1, n + 1):
            idx = np.where(lab == k)[0]
            col = np.median(px[idx], axis=0)
            if runs and idx[0] - runs[-1][1] <= 4 and np.abs(col - runs[-1][2]).max() <= jump:
                runs[-1][1] = idx[-1]          # same bar interrupted (e.g. error-bar stem)
            else:
                runs.append([idx[0], idx[-1], col])
        out = []
        for a_, b_, col in runs:
            if b_ - a_ + 1 >= min_w:
                out.append(dict(x0=int(a_ + x_lo), x1=int(b_ + x_lo), rgb=tuple(int(v) for v in col)))
        return out

    def bar_heights(self, row, tol=40, min_frac=0.6, dark_ink=110, y_lo=None, outline=False, **kw):
        """bars_on_row + top edge of each bar (inner 60 % of its width, colour within tol of its median).
        Scans down from y_lo (default: top of the y-axis line) for the first run of >= 3 rows covered
        by bar colour or error-bar ink, then skips ink-only rows (cap on the bar top).
        outline=True: bars with a dark border -> top = centre of the border stroke. Returns list of dict(x0,x1,rgb,top,xc)."""
        bars = self.bars_on_row(row, **kw)
        for b in bars:
            w = b['x1'] - b['x0']
            lo, hi = int(b['x0'] + 0.2 * w), int(b['x1'] - 0.2 * w) + 1
            m = self.color_mask(b['rgb'], tol)[:row + 1, lo:hi]
            ink = (self.gray[:row + 1, lo:hi] < dark_ink)
            frac = m.mean(axis=1)
            # rows covered by bar colour OR error-bar ink (caps/stems drawn over the bar body)
            cov = (m | ink).mean(axis=1) >= min_frac
            # topmost run of >= 3 covered rows, scanning from the top; then skip leading rows that
            # are only ink (an error-bar cap sitting on the bar top) -> first row with bar colour
            r = row
            y0 = y_lo if y_lo is not None else (self.axes['y_from'] - 5 if self.axes else 0)
            for y in range(max(y0, 0), row - 2):
                if cov[y] and cov[y + 1] and cov[y + 2] and frac[y:y + 4].max() >= 0.3:
                    r = y
                    while r < row and frac[r] < 0.3:
                        r += 1
                    break
            if outline:
                # bars drawn with a dark border: top = centre of the border stroke above the fill
                inkf = ink.mean(axis=1)
                t = r
                while t > 0 and inkf[t - 1] >= 0.5:
                    t -= 1
                b['top'] = (t + r - 1) / 2.0
                b['xc'] = (b['x0'] + b['x1']) / 2
                continue
            # sub-pixel: partial coverage of the row above (antialiased edge) -- use colour distance
            top = float(r)
            if r > 0:
                d_row = np.sqrt(((self.a[r - 1, lo:hi] - np.array(b['rgb'])) ** 2).sum(axis=1)).mean()
                d_bg = np.sqrt(((self.a[max(r - 4, 0), lo:hi] - np.array(b['rgb'])) ** 2).sum(axis=1)).mean()
                if d_bg > 0:
                    top -= max(0.0, min(1.0, 1 - d_row / d_bg))
            b['top'] = top
            b['xc'] = (b['x0'] + b['x1']) / 2
        return bars

    def column_runs(self, row, rgb=None, tol=50, mask=None, min_w=5):
        """Horizontal runs of a colour on one row -> list of (x_start, x_end). Useful to find bar edges."""
        m = self.color_mask(rgb, tol) if mask is None else mask
        lab, n = ndimage.label(m[row])
        out = []
        for k in range(1, n + 1):
            idx = np.where(lab == k)[0]
            if len(idx) >= min_w:
                out.append((int(idx[0]), int(idx[-1])))
        return out

    # ---------- output ----------
    def overlay(self, path, points, scale=1):
        im = self.im.copy()
        dr = ImageDraw.Draw(im)
        for ax, c in self.cal.items():
            for p in c['pix']:
                if ax == 'x':
                    dr.line([(p, self.axes['x_row'] - 8), (p, self.axes['x_row'] + 8)], fill=(0, 200, 0), width=2)
                else:
                    dr.line([(self.axes['y_col'] - 8, p), (self.axes['y_col'] + 8, p)], fill=(0, 200, 0), width=2)
        for pt in points:
            x, y = pt[0], pt[1]
            lab = pt[2] if len(pt) > 2 else ''
            dr.ellipse([x - 7, y - 7, x + 7, y + 7], outline=(255, 0, 255), width=2)
            dr.line([(x - 10, y), (x + 10, y)], fill=(255, 0, 255), width=1)
            if lab:
                dr.text((x + 9, y - 16), str(lab), fill=(255, 0, 255))
        if scale != 1:
            im = im.resize((int(im.width * scale), int(im.height * scale)))
        im.save(path)

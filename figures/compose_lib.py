# -*- coding: utf-8 -*-
"""compose_lib.py — multi-panel figure layout engine (Cancers/MDPI 180-mm text width).

Rules
  · Canvas width 180 mm; row gap 3 mm; 4.5-mm label band above each panel.
  · Each source PDF is first cropped to its ink bounding box (+1.5 mm padding) and then
    scaled proportionally.
  · Panels within a row can be given a fixed width (width_mm); otherwise they are scaled
    proportionally to the full row width.
  · Panel labels are Arial Bold 8 pt at the top-left of each panel, aligned with the
    content's left edge.
Output: vector PDF + preview PNG.
"""
import os
import fitz
import numpy as np

MM = 72.0 / 25.4
FONT_CANDIDATES = [
    r"C:\Windows\Fonts\arialbd.ttf",
    "/Library/Fonts/Arial Bold.ttf",
    "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    "/usr/share/fonts/truetype/msttcorefonts/Arial_Bold.ttf",
    "/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf",
    "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
]
FONT_PATH = next((p for p in FONT_CANDIDATES if os.path.exists(p)), None)
GAP_MM = 3.0
BAND_MM = 4.5
LABEL_PT = 8.0
PAD_MM = 1.5
PAGE_W_MM = 180.0
MAX_H_MM = 230.0


def ink_bbox(page):
    dpi = 200
    pix = page.get_pixmap(dpi=dpi, colorspace=fitz.csGRAY)
    a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width)
    ys, xs = np.where(a < 252)
    if len(xs) == 0:
        return page.rect
    k = 72.0 / dpi
    bb = fitz.Rect(page.rect.x0 + xs.min() * k, page.rect.y0 + ys.min() * k,
                   page.rect.x0 + (xs.max() + 1) * k, page.rect.y0 + (ys.max() + 1) * k)
    return fitz.Rect(bb.x0 - 0.5, bb.y0 - 0.5, bb.x1 + 0.5, bb.y1 + 0.5)


def crop_box(page):
    pad = PAD_MM * MM
    bb = ink_bbox(page)
    return fitz.Rect(bb.x0 - pad, bb.y0 - pad, bb.x1 + pad, bb.y1 + pad)


def min_text_pt(page):
    s = [sp["size"] for b in page.get_text("dict")["blocks"]
         for l in b.get("lines", []) for sp in l.get("spans", []) if sp["text"].strip()]
    return min(s) if s else 0.0


def compose(rows, out_pdf, width_mm=PAGE_W_MM, gap_mm=GAP_MM, preview_dpi=150):
    """rows: [[(pdf_path, label, width_mm_or_None), ...], ...]"""
    W, G, BAND = width_mm * MM, gap_mm * MM, BAND_MM * MM
    base = os.path.dirname(os.path.abspath(out_pdf))
    fontname = "ArialB" if FONT_PATH else "hebo"

    meta = []
    for row in rows:
        items = []
        for item in row:
            fn, lbl = item[0], item[1]
            want = item[2] if len(item) > 2 else None
            path = fn if os.path.isabs(fn) else os.path.join(base, fn)
            d = fitz.open(path)
            items.append({"d": d, "cb": crop_box(d[0]), "lbl": lbl,
                          "want": want, "min_pt": min_text_pt(d[0])})
        meta.append(items)

    row_w, row_h = [], []
    for items in meta:
        if all(it["want"] is None for it in items):
            nat = sum(it["cb"].width for it in items) + G * (len(items) - 1)
            s = W / nat
            for it in items:
                it["pw"] = it["cb"].width * s
        else:
            for it in items:
                it["pw"] = (it["want"] if it["want"] else it["cb"].width / MM) * MM
        for it in items:
            it["ph"] = it["pw"] * it["cb"].height / it["cb"].width
        row_w.append(sum(it["pw"] for it in items) + G * (len(items) - 1))
        row_h.append(max(it["ph"] for it in items) + BAND)

    total_h = sum(row_h) + G * (len(rows) - 1)
    doc = fitz.open()
    page = doc.new_page(width=W, height=total_h)
    if FONT_PATH:
        page.insert_font(fontname=fontname, fontfile=FONT_PATH)

    report, y = [], 0.0
    for items, rw, rh in zip(meta, row_w, row_h):
        x = (W - rw) / 2
        for it in items:
            ph, pw = it["ph"], it["pw"]
            ty = y + BAND + (rh - BAND - ph) / 2
            page.show_pdf_page(fitz.Rect(x, ty, x + pw, ty + ph), it["d"], 0, clip=it["cb"])
            if it["lbl"]:
                page.insert_text(fitz.Point(x + PAD_MM * MM, y + BAND - 1.3 * MM), it["lbl"],
                                 fontname=fontname, fontsize=LABEL_PT, color=(0, 0, 0))
            eff = it["min_pt"] * pw / it["cb"].width if it["cb"].width else 0
            report.append({"label": it["lbl"], "w_mm": round(pw / MM, 1),
                           "h_mm": round(ph / MM, 1), "eff_pt": round(eff, 2)})
            x += pw + G
            it["d"].close()
        y += rh + G

    doc.save(out_pdf, garbage=4, deflate=True)
    page.get_pixmap(dpi=preview_dpi).save(out_pdf.replace(".pdf", "_preview.png"))
    info = {"w_mm": round(W / MM, 1), "h_mm": round(total_h / MM, 1),
            "fits": total_h / MM <= MAX_H_MM, "panels": report}
    doc.close()
    return info

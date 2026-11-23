"""Layout safeguards for dense ASPIRE plots."""

def fit_labels(ax):
    """Retain a non-overlapping subset of annotations inside the data axes."""
    if not ax.texts:
        return
    ax.figure.canvas.draw()
    renderer = ax.figure.canvas.get_renderer()
    occupied = []
    for text in ax.texts:
        box = text.get_window_extent(renderer).expanded(1.35, 1.45)
        fits = ax.bbox.contains(*box.min) and ax.bbox.contains(*box.max)
        if fits and not any(box.overlaps(other) for other in occupied):
            occupied.append(box)
        else:
            text.set_visible(False)


def raster_dpi(fig, requested, *, tight=True, pad_inches=0.1):
    """Bound tightly cropped raster exports while preserving vector detail."""
    if tight:
        width, height = fig.get_tightbbox(fig.canvas.get_renderer()).size + 2 * pad_inches
    else:
        width, height = fig.get_size_inches()
    # Leave room for backend-specific rounding and text metrics at export DPI.
    return min(requested, 8100 / max(width, height), (23_500_000 / (width * height)) ** 0.5)

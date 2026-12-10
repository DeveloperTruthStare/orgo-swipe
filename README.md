# OrgoSwipe

Offline swipe flashcards for organic chemistry stereochemistry, built as an installable web app (PWA).

* **R / S** – one chirality center per card. Swipe left = S, right = R.
* **Chiral?** – swipe left = achiral, right = chiral (includes meso compounds, cis/trans rings, and "trick" wedges on non-stereogenic carbons).

All structures are line-angle drawings with wedges/dashes. Orientation, layout reflection, which bond carries the wedge/dash, and whether the H is drawn are randomized; the lowest-priority group points toward the viewer about as often as away. Every answer is computed by reading the stereochemistry back *from the drawing* with RDKit and assigning CIP labels with RDKit's new CIP labeler.

## Files

* `app/` – the static site (deploy this folder as-is).
* `tools/generate.py` – regenerates `app/data.js` and `app/mol.css` (`pip install rdkit`, then `python3 tools/generate.py`). Bump `CACHE` in `app/sw.js` after regenerating so installed copies update.

## Put it on your iPhone

The app has to be served over HTTPS once; after that it runs offline.

1. Host the `app/` folder anywhere static (GitHub Pages, Netlify Drop, Cloudflare Pages…).
2. Open the URL in **Safari** on the iPhone.
3. Share → **Add to Home Screen**.
4. Open it once from the home screen while online; from then on it works in airplane mode.

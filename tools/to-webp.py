# Shrinks a figure script's PNGs into the WebP images the docs show.
#   python3 tools/to-webp.py <out dir> [man/figures/<dir>]
import glob, os, sys
from PIL import Image

into = sys.argv[2] if len(sys.argv) > 2 else 'man/figures/gallery'

for f in glob.glob(os.path.join(sys.argv[1], '*.png')):
    im = Image.open(f).convert('RGB')
    im.thumbnail((1100, 1100))
    im.save(os.path.join(into, os.path.basename(f)[:-4] + '.webp'), 'WEBP', quality=88)

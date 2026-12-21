# Shrinks tools/gallery.R's PNGs into the README's WebP gallery images.
#   python3 tools/to-webp.py <gallery.R out dir>
import glob, os, sys
from PIL import Image

for f in glob.glob(os.path.join(sys.argv[1], '*-*.png')):
    im = Image.open(f).convert('RGB')
    im.thumbnail((1100, 1100))
    im.save(os.path.join('man/figures/gallery', os.path.basename(f)[:-4] + '.webp'), 'WEBP', quality=88)
